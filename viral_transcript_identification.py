#!/usr/bin/env python3
"""De novo viral transcript identification from RNA-seq contigs.

This page emits candidates and the genome and RNA layers.  It makes no call
about replication; that is ``viral_sirna_identification``'s job.

Two decisions are built in and both are argued in the design document.

First, the screen is an RdRp profile search, not a homology-free classifier.
geNomad and VirSorter2 are trained on microbial DNA metagenomes, so running them
on insect RNA-seq contigs is off-distribution use, and the false positive rate
that follows is a symptom of that rather than a property of homology-free
methods.  RdRpCATCH's own benchmark puts NeoRdRp last of eight RdRp HMM sets at
F1 0.867 against 0.9997 for Zayed, so the balanced trio of LucaProt, RVMT and
Zayed is the default and NeoRdRp is not used.

Second, ``asm_cov_frac`` measures presence in the assembly file and nothing
more.  An assembly built from infected individuals contains the virus as its own
contig, which looks identical to an endogenous viral element on every other
metric.  Integration is therefore a separate test needing genomic reads, and
until those exist this module reports ``junction_reads`` as not measured rather
than inferring integration from assembly residence.

Every external tool is optional.  This module parses their output when it is
supplied and records a skip otherwise.

See ``docs/superpowers/specs/2026-12-15-viral-transposon-defence-design.md``.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Iterable, Mapping, Sequence

from transposon_identification import read_fasta

# BLAST tabular (outfmt 6) columns, 0-based.
_BLAST_QUERY = 0
_BLAST_SUBJECT = 1
_BLAST_IDENTITY = 2
_BLAST_QSTART = 6
_BLAST_QEND = 7
_BLAST_EVALUE = 10
_BLAST_BITSCORE = 11
_BLAST_MIN_FIELDS = 12

# RdRpCATCH's suggested compromise.  Below 1e-9 when minimising false positives
# matters more than sensitivity.
DEFAULT_MAX_EVALUE = 1e-5

# How much nucleotide identity counts as "the same sequence" as an assembly
# locus.  A choice, not a measurement: it sets how diverged a viral insert can
# be and still be matched to its contig.
DEFAULT_MIN_IDENTITY = 90.0


@dataclass(frozen=True)
class ViralCandidate:
    """One assembled contig with whatever evidence was supplied for it."""

    name: str
    length: int
    rdrp_hit: str = ""
    rdrp_evalue: float | None = None
    palmprint: bool | None = None
    annotation: str = ""
    asm_cov_frac: float | None = None
    asm_copy_n: int | None = None
    flank_both_sides: bool | None = None
    junction_reads: int | None = None


def merge_intervals(intervals: Iterable[tuple[int, int]]) -> list[tuple[int, int]]:
    """Merge overlapping and adjacent closed intervals.

    Overlapping HSPs on the same locus must not be counted twice when measuring
    how much of a candidate the assembly explains.
    """
    ordered = sorted((min(a, b), max(a, b)) for a, b in intervals)
    merged: list[tuple[int, int]] = []
    for start, end in ordered:
        if merged and start <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def assembly_residence(
    blast_tabular: Path,
    candidate_lengths: Mapping[str, int],
    min_identity: float = DEFAULT_MIN_IDENTITY,
) -> dict[str, tuple[float, int]]:
    """Per candidate, the fraction of its length found in the assembly and the locus count.

    This is residence in the assembly file.  It is not integration.  See the
    module docstring.
    """
    spans: dict[str, list[tuple[int, int]]] = {}
    subjects: dict[str, set[str]] = {}
    with Path(blast_tabular).open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < _BLAST_MIN_FIELDS:
                continue
            try:
                identity = float(fields[_BLAST_IDENTITY])
                qstart = int(fields[_BLAST_QSTART])
                qend = int(fields[_BLAST_QEND])
            except (TypeError, ValueError):
                continue
            if identity < min_identity:
                continue
            query = fields[_BLAST_QUERY]
            spans.setdefault(query, []).append((qstart, qend))
            subjects.setdefault(query, set()).add(fields[_BLAST_SUBJECT])

    residence: dict[str, tuple[float, int]] = {}
    for name, length in candidate_lengths.items():
        merged = merge_intervals(spans.get(name, []))
        covered = sum(end - start + 1 for start, end in merged)
        residence[name] = (
            covered / length if length else 0.0,
            len(subjects.get(name, set())),
        )
    return residence


def parse_rdrpcatch_tsv(
    path: Path,
    max_evalue: float = DEFAULT_MAX_EVALUE,
) -> dict[str, tuple[str, float]]:
    """Best RdRp profile hit per contig, at or below ``max_evalue``."""
    best: dict[str, tuple[str, float]] = {}
    with Path(path).open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        lowered = {name.lower(): name for name in (reader.fieldnames or [])}
        contig_field = lowered.get("contig_name") or lowered.get("contig") or lowered.get("query")
        profile_field = lowered.get("rdrp_hmm_profile") or lowered.get("profile")
        evalue_field = lowered.get("e-value") or lowered.get("evalue")
        if not (contig_field and profile_field and evalue_field):
            return {}
        for row in reader:
            name = str(row.get(contig_field, "")).strip()
            if not name:
                continue
            try:
                evalue = float(str(row.get(evalue_field, "")).strip())
            except (TypeError, ValueError):
                continue
            if evalue > max_evalue:
                continue
            profile = str(row.get(profile_field, "")).strip()
            if name not in best or evalue < best[name][1]:
                best[name] = (profile, evalue)
    return best


def parse_palmscan_tsv(path: Path, min_score: float = 0.0) -> set[str]:
    """Contigs whose palmprint A-B-C motifs palmscan2 confirmed.

    Confirmation, not the screen: palmscan validates motifs on candidates the
    HMMs already flagged.
    """
    confirmed: set[str] = set()
    with Path(path).open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        lowered = {name.lower(): name for name in (reader.fieldnames or [])}
        query_field = lowered.get("query") or lowered.get("label")
        score_field = lowered.get("score")
        if not query_field:
            return set()
        for row in reader:
            name = str(row.get(query_field, "")).strip()
            if not name:
                continue
            if score_field:
                try:
                    if float(str(row.get(score_field, "")).strip()) < min_score:
                        continue
                except (TypeError, ValueError):
                    pass
            confirmed.add(name)
    return confirmed


def parse_rna_coverage_tsv(path: Path) -> dict[str, dict[str, Any]]:
    """Read per-contig RNA-seq coverage, keyed on ``candidate``.

    The viral siRNA page requires the RNA layer: without it every candidate
    reaches the ``conflicting`` state, because absence of the layer is a conflict
    rather than a low value.  So this page must be able to carry it.

    Expected columns: ``candidate``, ``rna_breadth``, ``rna_depth_cpm``,
    ``rna_sense_frac``, and optionally ``rna_negative_strand``.  A blank cell is
    read as not measured, never as zero.  ``rna_negative_strand`` is derived from
    ``rna_sense_frac`` when it is not given explicitly, which needs a stranded
    library; for an unstranded one the column stays unmeasured and the open
    question travels with the row.
    """
    layer: dict[str, dict[str, Any]] = {}
    with Path(path).open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name = str(row.get("candidate") or row.get("contig") or "").strip()
            if not name:
                continue
            parsed: dict[str, Any] = {}
            for column in ("rna_breadth", "rna_depth_cpm", "rna_sense_frac"):
                raw = str(row.get(column, "")).strip()
                try:
                    parsed[column] = float(raw) if raw else None
                except ValueError:
                    parsed[column] = None
            raw_negative = str(row.get("rna_negative_strand", "")).strip().lower()
            if raw_negative in {"true", "1", "yes"}:
                parsed["rna_negative_strand"] = True
            elif raw_negative in {"false", "0", "no"}:
                parsed["rna_negative_strand"] = False
            elif parsed.get("rna_sense_frac") is not None:
                # Any appreciable antisense coverage in a stranded library is
                # negative-strand coverage.
                parsed["rna_negative_strand"] = parsed["rna_sense_frac"] < 0.95
            else:
                parsed["rna_negative_strand"] = None
            layer[name] = parsed
    return layer


def parse_diamond_tsv(path: Path) -> dict[str, str]:
    """Best DIAMOND subject per contig, by bitscore.  Annotation, not calling."""
    best: dict[str, tuple[str, float]] = {}
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < _BLAST_MIN_FIELDS:
                continue
            try:
                bitscore = float(fields[_BLAST_BITSCORE])
            except (TypeError, ValueError):
                continue
            query = fields[_BLAST_QUERY]
            if query not in best or bitscore > best[query][1]:
                best[query] = (fields[_BLAST_SUBJECT], bitscore)
    return {query: subject for query, (subject, _) in best.items()}


def _blank_if_none(value: Any) -> str:
    return "" if value is None else str(value)


def run_viral_transcript_identification(
    contigs: Path,
    outdir: Path,
    assembly_hits: Path | None = None,
    rdrp_hits: Path | None = None,
    palmscan_hits: Path | None = None,
    annotations: Path | None = None,
    rna_coverage: Path | None = None,
    genomic_reads: Path | None = None,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity: float = DEFAULT_MIN_IDENTITY,
    job_log: Callable[[str], None] | None = None,
) -> dict[str, Any]:
    """Build the viral candidate table that the viral siRNA page scores."""
    log = job_log or (lambda message: None)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    sequences = read_fasta(contigs)
    if not sequences:
        raise ValueError(f"The contig file {contigs} contains no sequences.")
    lengths = {name: len(sequence) for name, sequence in sequences.items()}
    log(f"Read {len(sequences)} assembled contigs.")

    skipped: list[str] = []
    residence: dict[str, tuple[float, int]] = {}
    if assembly_hits is not None:
        residence = assembly_residence(assembly_hits, lengths, min_identity)
        log(f"Measured assembly residence for {len(residence)} contigs.")
    else:
        skipped.append("assembly_search")

    rdrp: dict[str, tuple[str, float]] = {}
    if rdrp_hits is not None:
        rdrp = parse_rdrpcatch_tsv(rdrp_hits, max_evalue)
        log(f"{len(rdrp)} contigs carry an RdRp profile hit at E <= {max_evalue}.")
    else:
        skipped.append("rdrpcatch")

    palmprints: set[str] | None = None
    if palmscan_hits is not None:
        palmprints = parse_palmscan_tsv(palmscan_hits)
    else:
        skipped.append("palmscan")

    annotated: dict[str, str] = {}
    if annotations is not None:
        annotated = parse_diamond_tsv(annotations)
    else:
        skipped.append("diamond")

    rna_layer: dict[str, dict[str, Any]] = {}
    if rna_coverage is not None:
        rna_layer = parse_rna_coverage_tsv(rna_coverage)
        log(f"Joined RNA-seq coverage for {len(rna_layer)} contigs.")
    else:
        skipped.append("rna_coverage")

    if genomic_reads is None:
        skipped.append("junction_caller")

    candidates = [
        ViralCandidate(
            name=name,
            length=lengths[name],
            rdrp_hit=rdrp.get(name, ("", None))[0],
            rdrp_evalue=rdrp.get(name, ("", None))[1],
            palmprint=(name in palmprints) if palmprints is not None else None,
            annotation=annotated.get(name, ""),
            asm_cov_frac=residence[name][0] if name in residence else None,
            asm_copy_n=residence[name][1] if name in residence else None,
            # Integration needs genomic reads.  Assembly residence is not it.
            flank_both_sides=None,
            junction_reads=None,
        )
        for name in sequences
    ]

    rows = []
    for candidate in candidates:
        open_questions: list[str] = ["no_genomic_reads"]
        if candidate.asm_cov_frac is None:
            open_questions.append("no_assembly_hits")
        if not candidate.rdrp_hit and rdrp_hits is None:
            open_questions.append("no_rdrp_search")
        if candidate.palmprint is None:
            open_questions.append("no_palmprint_confirmation")
        rna = rna_layer.get(candidate.name, {})
        if rna.get("rna_breadth") is None:
            open_questions.append("no_rnaseq_counterpart")
        if rna.get("rna_sense_frac") is None:
            open_questions.append("strandedness_unknown")
        rows.append(
            {
                "candidate": candidate.name,
                "length": candidate.length,
                "rdrp_hit": candidate.rdrp_hit,
                "rdrp_evalue": _blank_if_none(candidate.rdrp_evalue),
                "palmprint": _blank_if_none(candidate.palmprint),
                "annotation": candidate.annotation,
                "asm_cov_frac": _blank_if_none(candidate.asm_cov_frac),
                "asm_copy_n": _blank_if_none(candidate.asm_copy_n),
                "flank_both_sides": _blank_if_none(candidate.flank_both_sides),
                "junction_reads": _blank_if_none(candidate.junction_reads),
                "rna_breadth": _blank_if_none(rna.get("rna_breadth")),
                "rna_depth_cpm": _blank_if_none(rna.get("rna_depth_cpm")),
                "rna_sense_frac": _blank_if_none(rna.get("rna_sense_frac")),
                "rna_negative_strand": _blank_if_none(rna.get("rna_negative_strand")),
                "open_questions": ";".join(open_questions),
            }
        )

    tables = outdir / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    with (tables / "viral_candidates.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    (outdir / "viral_candidates.fasta").write_text(
        "".join(f">{name}\n{sequences[name]}\n" for name in sequences), encoding="utf-8"
    )

    manifest = {
        "module": "viral-transcript-id",
        "contigs": str(contigs),
        "candidate_count": len(candidates),
        "rdrp_hit_count": len(rdrp),
        "rna_quantified_count": len(rna_layer),
        "max_evalue": max_evalue,
        "min_identity": min_identity,
        "rdrp_profile_sets": ["LucaProt_HMM", "RVMT", "Zayed_HMM"],
        "skipped_tools": skipped,
        "notes": [
            "asm_cov_frac measures presence in the assembly file, not integration. "
            "An assembly built from infected individuals contains the virus as its "
            "own contig, which is indistinguishable from an endogenous viral element "
            "on every other metric.",
            "Integration requires genomic reads spanning a junction from unique "
            "single-copy host sequence into the candidate; junction_reads is reported "
            "as not measured until those reads are supplied.",
            "NeoRdRp is deliberately not among the profile sets: it scored last of "
            "eight on the RdRpCATCH benchmark.",
        ],
    }
    (outdir / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True), encoding="utf-8"
    )

    return {
        "candidate_count": len(candidates),
        "rdrp_hit_count": len(rdrp),
        "candidates_table": str(tables / "viral_candidates.tsv"),
        "candidates_fasta": str(outdir / "viral_candidates.fasta"),
        "skipped_tools": skipped,
        "message": (
            f"{len(candidates)} viral candidates, {len(rdrp)} with an RdRp profile hit."
        ),
    }


def _main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("contigs", type=Path, help="assembled contigs FASTA")
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--assembly-hits", type=Path, default=None, help="BLAST outfmt 6")
    parser.add_argument("--rdrp-hits", type=Path, default=None, help="RdRpCATCH TSV")
    parser.add_argument("--palmscan-hits", type=Path, default=None)
    parser.add_argument("--annotations", type=Path, default=None, help="DIAMOND outfmt 6")
    parser.add_argument("--rna-coverage", type=Path, default=None, help="per-contig RNA-seq coverage TSV")
    parser.add_argument("--genomic-reads", type=Path, default=None)
    parser.add_argument("--max-evalue", type=float, default=DEFAULT_MAX_EVALUE)
    parser.add_argument("--min-identity", type=float, default=DEFAULT_MIN_IDENTITY)
    args = parser.parse_args(argv)

    result = run_viral_transcript_identification(
        args.contigs,
        args.outdir,
        assembly_hits=args.assembly_hits,
        rdrp_hits=args.rdrp_hits,
        palmscan_hits=args.palmscan_hits,
        annotations=args.annotations,
        rna_coverage=args.rna_coverage,
        genomic_reads=args.genomic_reads,
        max_evalue=args.max_evalue,
        min_identity=args.min_identity,
        job_log=lambda message: print(message, file=sys.stderr),
    )
    print(result["message"])
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())
