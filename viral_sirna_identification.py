#!/usr/bin/env python3
"""Viral siRNA identification: the state machine over a viral candidate's evidence.

One row per candidate per small RNA group, from a fixed set of named states.
Nothing is dropped for failing a layer, because failing a layer is a result.
Three rules govern how the layers combine:

1. The genome layer can veto a label but never create one.  Absence from an
   assembly can be an assembly failure, so it never promotes a candidate to
   "replicating virus".
2. The small RNA layer names the pathway and nothing else.  It does not
   establish replication, integration, or function.
3. An unmatched combination becomes its own ``conflicting`` row naming the
   layers that disagree, sorted to the top of the output rather than the bottom.

Two states exist because of specific evidence and are the point of the module.

``expressed_with_suppressed_rnai_response`` exists because absence of a 21 nt
siRNA signature is not evidence against replication.  Morrow and Riegler found
that in Bactrocera tryoni, two horizontally transmitted viruses replicated while
their RNAi response was suppressed (doi:10.1111/imb.70081), which produces
exactly the "expressed, no small RNA" pattern a naive rule would call absent.

``assembly_resident_integration_not_established`` exists instead of an
endogenous-viral-element call because integration needs genomic reads.  Version
one does not have them, so it reports the weaker label honestly rather than the
stronger one on assembly residence alone.

A field that is ``None`` means not measured and is never compared as a number.

See ``docs/superpowers/specs/2026-12-15-viral-transposon-defence-design.md``.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

from defence_evidence import (
    DEFAULT_SIZE_WINDOWS,
    SizeWindows,
    cpm_by_length,
    evidence_vector,
    group_alignments,
    read_unique_srna_table,
    replicate_count,
    size_windows_from_lengths,
)
from transposon_identification import read_fasta

VIRUS_STATES: tuple[str, ...] = (
    "replicating_exogenous_rna_virus",
    "assembly_resident_integration_not_established",
    "homology_only_no_expression_support",
    "expressed_replication_not_supported",
    "expressed_with_suppressed_rnai_response",
    "dna_virus_candidate",
    "conflicting",
)


@dataclass(frozen=True)
class VirusThresholds:
    """Documented constants, all choices rather than measurements.

    Every value is recorded in the run manifest so a reviewer can re-threshold
    from the evidence columns without re-running anything.
    """

    rna_breadth_high: float = 0.5
    rna_breadth_low: float = 0.1
    srna_cpm_low: float = 1.0
    size_frac_dominant: float = 0.5
    sense_frac_balanced: tuple[float, float] = (0.3, 0.7)
    srna_breadth_high: float = 0.5
    coverage_gini_high: float = 0.8
    asm_cov_frac_high: float = 0.5
    antisense_frac_biased: float = 0.65
    u1_frac_present: float = 0.4
    pingpong_z_significant: float = 3.0
    rna_sense_only: float = 0.9

    def as_dict(self) -> dict[str, Any]:
        return {
            "rna_breadth_high": self.rna_breadth_high,
            "rna_breadth_low": self.rna_breadth_low,
            "srna_cpm_low": self.srna_cpm_low,
            "size_frac_dominant": self.size_frac_dominant,
            "sense_frac_balanced": list(self.sense_frac_balanced),
            "srna_breadth_high": self.srna_breadth_high,
            "coverage_gini_high": self.coverage_gini_high,
            "asm_cov_frac_high": self.asm_cov_frac_high,
            "antisense_frac_biased": self.antisense_frac_biased,
            "u1_frac_present": self.u1_frac_present,
            "pingpong_z_significant": self.pingpong_z_significant,
            "rna_sense_only": self.rna_sense_only,
        }


@dataclass(frozen=True)
class VirusCall:
    state: str
    basis: tuple[str, ...] = ()
    conflicts: tuple[str, ...] = ()
    open_questions: tuple[str, ...] = ()


def _measured(value: Any) -> bool:
    """A value is measured when it is neither missing nor explicitly not measured."""
    return value is not None


def _open_questions(evidence: Mapping[str, Any]) -> list[str]:
    questions: list[str] = []
    if not _measured(evidence.get("junction_reads")):
        questions.append("no_genomic_reads")
    if not _measured(evidence.get("rna_breadth")):
        questions.append("no_rnaseq_counterpart")
    if not _measured(evidence.get("rna_sense_frac")) or str(
        evidence.get("strandedness", "")
    ).lower() in {"unknown", "unstranded", "none"}:
        questions.append("strandedness_unknown")
    return questions


def call_virus_state(
    evidence: Mapping[str, Any],
    thresholds: VirusThresholds = VirusThresholds(),
) -> VirusCall:
    """Apply the virus state machine to one candidate's evidence vector."""
    questions = _open_questions(evidence)
    basis: list[str] = []

    # A DNA virus candidate never gets the RNA-virus logic: replication is not
    # indicated by negative-strand RNA, and its siRNAs arise largely from
    # convergent transcription, giving patchy rather than even coverage.
    virus_type = str(evidence.get("virus_type", "")).lower()
    if virus_type == "dna":
        return VirusCall(
            state="dna_virus_candidate",
            basis=("DNA virus candidate; the RNA-virus rule set does not apply",),
            open_questions=tuple(questions + ["dna_viruses_out_of_scope_v1"]),
        )

    rna_breadth = evidence.get("rna_breadth")
    srna_cpm = float(evidence.get("srna_cpm") or 0.0)
    asm_cov_frac = evidence.get("asm_cov_frac")
    negative_strand = evidence.get("rna_negative_strand")
    rna_sense_frac = evidence.get("rna_sense_frac")

    assembly_resident = (
        _measured(asm_cov_frac) and float(asm_cov_frac) >= thresholds.asm_cov_frac_high
    )
    sirna_dominant = (
        float(evidence.get("size_frac_sirna") or 0.0) >= thresholds.size_frac_dominant
    )
    pirna_dominant = (
        float(evidence.get("size_frac_pirna") or 0.0) >= thresholds.size_frac_dominant
    )
    low, high = thresholds.sense_frac_balanced
    strand_balanced = low <= float(evidence.get("srna_sense_frac") or 0.0) <= high
    srna_present = srna_cpm > thresholds.srna_cpm_low
    srna_spread = (
        float(evidence.get("srna_breadth") or 0.0) >= thresholds.srna_breadth_high
        and float(evidence.get("coverage_gini") or 0.0) < thresholds.coverage_gini_high
    )
    antisense_biased = (
        float(evidence.get("srna_sense_frac") or 0.0) <= (1.0 - thresholds.antisense_frac_biased)
    )
    u1_present = (
        float(evidence.get("u1_antisense_frac") or 0.0) >= thresholds.u1_frac_present
    )
    # Ping-pong amplification generates the secondary, 10A-biased sense piRNAs,
    # so a strong ping-pong signature means roughly balanced strands rather than
    # an antisense bias.  Primary piRNAs from a unistrand cluster are
    # antisense-biased and need not show ping-pong.  Both are the piRNA pathway,
    # so either suffices; requiring both describes neither.
    pingpong = (
        float(evidence.get("pingpong_z") or 0.0) >= thresholds.pingpong_z_significant
    )

    # Assembly-resident candidates with a piRNA signature.  In version two, with
    # genomic reads, these become the endogenous viral element call; here the
    # weaker label is reported instead.
    if assembly_resident and pirna_dominant and u1_present and (pingpong or antisense_biased):
        basis.append(
            "assembly-resident with a piRNA-size, 1U-biased small RNA population"
        )
        if pingpong:
            basis.append("ping-pong 10 nt overlap enriched above the shuffled null")
        if antisense_biased:
            basis.append("antisense-biased")
        if _measured(rna_breadth) and float(rna_breadth) < thresholds.rna_breadth_high:
            basis.append("RNA-seq coverage confined to the locus")
        return VirusCall(
            state="assembly_resident_integration_not_established",
            basis=tuple(basis),
            open_questions=tuple(questions),
        )

    # The RNA layer is required for every remaining state, so its absence is a
    # conflict rather than a low value.
    if not _measured(rna_breadth):
        return VirusCall(
            state="conflicting",
            basis=("small RNA evidence present with no RNA-seq counterpart",),
            conflicts=("rna_layer_not_measured",),
            open_questions=tuple(questions),
        )

    rna_abundant = float(rna_breadth) >= thresholds.rna_breadth_high
    rna_quiet = float(rna_breadth) <= thresholds.rna_breadth_low

    if (
        not assembly_resident
        and rna_abundant
        and negative_strand is True
        and sirna_dominant
        and strand_balanced
        and srna_spread
        and srna_present
    ):
        basis.extend(
            [
                "not assembly-resident",
                "RNA-seq coverage across the candidate",
                "negative-strand coverage present, consistent with a replication intermediate",
                "siRNA-size small RNA dominant and strand-balanced",
                "small RNA spread across the candidate rather than one hotspot",
            ]
        )
        return VirusCall(
            state="replicating_exogenous_rna_virus",
            basis=tuple(basis),
            open_questions=tuple(questions),
        )

    if rna_abundant and negative_strand is True and not srna_present:
        return VirusCall(
            state="expressed_with_suppressed_rnai_response",
            basis=(
                "RNA-seq coverage across the candidate with negative-strand coverage",
                "no size-structured small RNA population, consistent with a viral "
                "suppressor of RNAi rather than with absence of replication",
            ),
            open_questions=tuple(questions),
        )

    if (
        rna_abundant
        and not srna_present
        and (
            negative_strand is False
            or (
                _measured(rna_sense_frac)
                and float(rna_sense_frac) >= thresholds.rna_sense_only
            )
        )
    ):
        return VirusCall(
            state="expressed_replication_not_supported",
            basis=(
                "RNA-seq coverage is strictly sense-only",
                "no size-structured small RNA population",
            ),
            open_questions=tuple(questions),
        )

    if rna_quiet and not srna_present:
        return VirusCall(
            state="homology_only_no_expression_support",
            basis=(
                "candidate rests on sequence homology alone",
                "no RNA-seq coverage and no small RNA",
            ),
            open_questions=tuple(questions),
        )

    conflicts: list[str] = []
    if assembly_resident and sirna_dominant and strand_balanced:
        conflicts.append("assembly_resident_with_balanced_sirna")
    if srna_present and not (sirna_dominant or pirna_dominant):
        conflicts.append("small_rna_present_without_a_size_class")
    if rna_abundant and srna_present and not strand_balanced and not antisense_biased:
        conflicts.append("expressed_with_unclassified_strand_bias")
    if not conflicts:
        conflicts.append("layer_combination_not_in_the_state_table")
    return VirusCall(
        state="conflicting",
        basis=("no state matched; the evidence columns carry the numbers",),
        conflicts=tuple(conflicts),
        open_questions=tuple(questions),
    )


def _blank_if_none(value: Any) -> str:
    return "" if value is None else str(value)


_EVIDENCE_COLUMNS = (
    "srna_cpm",
    "srna_breadth",
    "coverage_gini",
    "size_peak",
    "size_frac_sirna",
    "size_frac_pirna",
    "srna_sense_frac",
    "u1_antisense_frac",
    "a10_sense_frac",
    "pingpong_z",
    "phasing_score",
    "distinct_sequences",
)

_GENOME_RNA_COLUMNS = (
    "asm_cov_frac",
    "asm_copy_n",
    "flank_both_sides",
    "junction_reads",
    "rna_breadth",
    "rna_depth_cpm",
    "rna_sense_frac",
    "rna_negative_strand",
    "rdrp_hit",
)


def _read_genome_layer(path: Path | None) -> dict[str, dict[str, Any]]:
    """Read the candidate table from the viral transcript page, keeping blanks as None."""
    if path is None:
        return {}
    layer: dict[str, dict[str, Any]] = {}
    with Path(path).open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name = str(row.get("candidate", "")).strip()
            if not name:
                continue
            parsed: dict[str, Any] = {}
            for column in _GENOME_RNA_COLUMNS:
                raw = str(row.get(column, "")).strip()
                if raw == "":
                    parsed[column] = None
                    continue
                if column in {"flank_both_sides", "rna_negative_strand"}:
                    parsed[column] = raw.lower() in {"true", "1", "yes"}
                elif column in {"asm_copy_n", "junction_reads"}:
                    try:
                        parsed[column] = int(raw)
                    except ValueError:
                        parsed[column] = None
                elif column == "rdrp_hit":
                    parsed[column] = raw
                else:
                    try:
                        parsed[column] = float(raw)
                    except ValueError:
                        parsed[column] = None
            layer[name] = parsed
    return layer


def run_viral_sirna_identification(
    candidates: Path,
    unique_srna_table: Path,
    outdir: Path,
    genome_layer: Path | None = None,
    thresholds: VirusThresholds = VirusThresholds(),
    fixed_size_windows: bool = False,
    job_log: Callable[[str], None] | None = None,
) -> dict[str, Any]:
    """Score every viral candidate against every small RNA group and call each one."""
    log = job_log or (lambda message: None)
    outdir = Path(outdir)
    (outdir / "tables").mkdir(parents=True, exist_ok=True)

    sequences = read_fasta(candidates)
    if not sequences:
        raise ValueError(f"The candidate file {candidates} contains no sequences.")

    alignments = read_unique_srna_table(unique_srna_table)
    windows = (
        DEFAULT_SIZE_WINDOWS
        if fixed_size_windows
        else size_windows_from_lengths(cpm_by_length(alignments))
    )
    log(f"Size windows: siRNA {windows.sirna}, piRNA {windows.pirna}.")

    indexed = group_alignments(alignments)
    groups = sorted({group for _, group in indexed} or {""})
    layer = _read_genome_layer(genome_layer)

    rows: list[dict[str, Any]] = []
    for name, sequence in sequences.items():
        for group in groups:
            rows_for_key = indexed.get((name, group), [])
            vector = evidence_vector(rows_for_key, len(sequence), windows)
            evidence: dict[str, Any] = dict(vector)
            evidence.update({column: None for column in _GENOME_RNA_COLUMNS})
            evidence.update(layer.get(name, {}))
            call = call_virus_state(evidence, thresholds)

            row: dict[str, Any] = {
                "candidate": name,
                "group": group,
                "candidate_length": len(sequence),
                "n_replicates": replicate_count(rows_for_key),
                "state": call.state,
                "basis": "; ".join(call.basis),
                "conflicts": ";".join(call.conflicts),
                "open_questions": ";".join(call.open_questions),
            }
            for column in _EVIDENCE_COLUMNS:
                row[column] = vector[column]
            for column in _GENOME_RNA_COLUMNS:
                row[column] = _blank_if_none(evidence.get(column))
            rows.append(row)

    # Conflicting rows are the interesting ones, so they sort to the top.
    rows.sort(key=lambda row: (row["state"] != "conflicting", row["candidate"], row["group"]))

    table_path = outdir / "tables" / "viral_sirna_calls.tsv"
    with table_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    counts = Counter(row["state"] for row in rows)
    manifest = {
        "module": "viral-sirna-id",
        "candidates": str(candidates),
        "unique_srna_table": str(unique_srna_table),
        "genome_layer": str(genome_layer) if genome_layer else "",
        "size_windows": windows.as_dict(),
        "size_windows_source": "fixed" if fixed_size_windows else "derived_from_library",
        "thresholds": thresholds.as_dict(),
        "row_count": len(rows),
        "call_counts": dict(counts),
        "states": list(VIRUS_STATES),
        "notes": [
            "No endogenous viral element state exists in version one. Integration "
            "needs genomic reads spanning a host junction; without them a "
            "genome-resident candidate is reported as assembly-resident.",
            "Absence of a 21 nt siRNA response is not evidence against replication; "
            "see the expressed_with_suppressed_rnai_response state.",
            "Every threshold above is a choice. The evidence columns carry the "
            "numbers so the table can be re-thresholded without a re-run.",
        ],
    }
    (outdir / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True), encoding="utf-8"
    )

    return {
        "row_count": len(rows),
        "call_counts": dict(counts),
        "calls_table": str(table_path),
        "size_windows": windows.as_dict(),
        "message": (
            f"{len(rows)} candidate-group calls across {len(sequences)} candidates and "
            f"{len(groups)} groups."
        ),
    }


def _main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("candidates", type=Path, help="viral candidate FASTA")
    parser.add_argument("srna_table", type=Path, help="unique sRNA table from srna-mapping")
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--genome-layer", type=Path, default=None, help="viral_candidates.tsv")
    parser.add_argument("--fixed-size-windows", action="store_true")
    args = parser.parse_args(argv)

    result = run_viral_sirna_identification(
        args.candidates,
        args.srna_table,
        args.outdir,
        genome_layer=args.genome_layer,
        fixed_size_windows=args.fixed_size_windows,
        job_log=lambda message: print(message, file=sys.stderr),
    )
    print(result["message"])
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())
