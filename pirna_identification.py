#!/usr/bin/env python3
"""piRNA identification: clusters, and what the host is doing to each TE family.

Two products, and they are different claims.

Cluster calling is a genomic annotation: proTRAC coordinates, read as supplied.
It does not depend on the transposon library.

The per-family silencing call is a state machine over the shared evidence
vector.  The discriminator it rests on is not the presence of small RNA on a
family, because a highly expressed family produces both silencing products and
degradation fragments at once.  It is that **degradation fragments scale with
transcript abundance and silencing products do not**.  So the call uses the
residual of log1p(srna_cpm) against log1p(rna_depth_cpm) across all families in
the sample, fitted robustly.  A family sitting on the line is explained by its
own expression; one sitting above it is not.  That is a within-sample null and
it needs no external reference set.

This module never calls a family transpositionally active.  That needs insertion
polymorphism between individuals, long reads spanning novel insertions, or an
intact full-length element plus evidence of a new insertion, none of which a
single assembly with RNA-seq and sRNA-seq provides.  No state name may read as
such a claim, and a test enforces it.

See ``docs/superpowers/specs/2026-12-15-viral-transposon-defence-design.md``.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

from defence_evidence import (
    DEFAULT_SIZE_WINDOWS,
    cpm_by_length,
    evidence_vector,
    expression_residuals,
    group_alignments,
    read_unique_srna_table,
    replicate_count,
    size_windows_from_lengths,
)
from transposon_identification import read_fasta

TE_STATES: tuple[str, ...] = (
    "pirna_silenced",
    "sirna_targeted",
    "expressed_degradation_fragments_only",
    "both_silenced_and_expressed",
    "silent",
    "conflicting",
)

# How small RNA reads are assigned to multicopy families.  Unique-only
# assignment systematically undercounts the youngest families, whose copies are
# most identical, and those are the families of interest.  Recorded in every
# manifest so the choice travels with the numbers.
MULTIMAPPING_ASSIGNMENT = "all_hits_fractional_to_family_consensus"

_CLUSTER_LINE = re.compile(
    r"^Cluster\s+(?P<index>\d+)\s*[\t ]+(?P<contig>\S+)\s+(?P<start>\d+)\s+(?P<end>\d+)"
)


@dataclass(frozen=True)
class TeThresholds:
    """Documented constants, all choices rather than measurements."""

    size_frac_dominant: float = 0.5
    antisense_frac_biased: float = 0.65
    u1_frac_present: float = 0.4
    a10_frac_present: float = 0.4
    pingpong_z_significant: float = 3.0
    sense_frac_balanced: tuple[float, float] = (0.35, 0.65)
    srna_cpm_low: float = 1.0
    rna_depth_cpm_low: float = 1.0
    rna_depth_cpm_high: float = 100.0
    residual_silenced: float = 0.5

    def as_dict(self) -> dict[str, Any]:
        return {
            "size_frac_dominant": self.size_frac_dominant,
            "antisense_frac_biased": self.antisense_frac_biased,
            "u1_frac_present": self.u1_frac_present,
            "a10_frac_present": self.a10_frac_present,
            "pingpong_z_significant": self.pingpong_z_significant,
            "sense_frac_balanced": list(self.sense_frac_balanced),
            "srna_cpm_low": self.srna_cpm_low,
            "rna_depth_cpm_low": self.rna_depth_cpm_low,
            "rna_depth_cpm_high": self.rna_depth_cpm_high,
            "residual_silenced": self.residual_silenced,
        }


@dataclass(frozen=True)
class TeCall:
    state: str
    basis: tuple[str, ...] = ()
    conflicts: tuple[str, ...] = ()
    open_questions: tuple[str, ...] = ()


def parse_protrac_clusters(path: Path) -> list[dict[str, Any]]:
    """Read proTRAC cluster coordinates.  Genomic annotation, not a family call."""
    clusters: list[dict[str, Any]] = []
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            match = _CLUSTER_LINE.match(line.strip())
            if not match:
                continue
            start = int(match.group("start"))
            end = int(match.group("end"))
            clusters.append(
                {
                    "cluster": int(match.group("index")),
                    "contig": match.group("contig"),
                    "start": start,
                    "end": end,
                    "length": end - start + 1,
                }
            )
    return clusters


def call_te_state(
    evidence: Mapping[str, Any],
    residual: float | None,
    thresholds: TeThresholds = TeThresholds(),
) -> TeCall:
    """Apply the transposon silencing state machine to one family's evidence."""
    questions: list[str] = []
    rna_depth = evidence.get("rna_depth_cpm")
    if rna_depth is None:
        questions.append("no_rnaseq_counterpart")
    if residual is None:
        questions.append("insufficient_candidates_for_residual")

    srna_cpm = float(evidence.get("srna_cpm") or 0.0)
    srna_present = srna_cpm > thresholds.srna_cpm_low
    rna_present = rna_depth is not None and float(rna_depth) > thresholds.rna_depth_cpm_low
    rna_high = rna_depth is not None and float(rna_depth) >= thresholds.rna_depth_cpm_high

    pirna_dominant = (
        float(evidence.get("size_frac_pirna") or 0.0) >= thresholds.size_frac_dominant
    )
    sirna_dominant = (
        float(evidence.get("size_frac_sirna") or 0.0) >= thresholds.size_frac_dominant
    )
    sense_frac = float(evidence.get("srna_sense_frac") or 0.0)
    antisense_biased = sense_frac <= (1.0 - thresholds.antisense_frac_biased)
    sense_biased = sense_frac >= thresholds.antisense_frac_biased
    low, high = thresholds.sense_frac_balanced
    strand_balanced = low <= sense_frac <= high
    u1_present = float(evidence.get("u1_antisense_frac") or 0.0) >= thresholds.u1_frac_present
    a10_present = float(evidence.get("a10_sense_frac") or 0.0) >= thresholds.a10_frac_present
    pingpong = float(evidence.get("pingpong_z") or 0.0) >= thresholds.pingpong_z_significant

    # The small RNA is explained by the family's own expression. Residual is the
    # discriminator, so an explicitly low residual blocks a silencing call even
    # when the size and bias signatures look right.
    explained_by_expression = residual is not None and residual < thresholds.residual_silenced

    if not srna_present and not rna_present:
        return TeCall(
            state="silent",
            basis=(
                "no small RNA and no detectable transcript",
                "this says nothing about whether the family is intact or complete",
            ),
            open_questions=tuple(questions),
        )

    # Ping-pong amplification and a unistrand primary cluster are both piRNA
    # silencing, and they look different.  Ping-pong generates the secondary,
    # 10A-biased sense piRNAs, so a strong ping-pong signature means roughly
    # balanced strands.  Primary piRNAs from a unistrand cluster are
    # antisense-biased with 5' U and need not show ping-pong at all.  Requiring
    # both signatures at once describes neither, so either suffices.
    if pirna_dominant and u1_present and (pingpong or antisense_biased):
        basis = ["piRNA-size small RNA dominant", "5' U bias on the antisense reads"]
        if pingpong:
            basis.append("ping-pong 10 nt overlap enriched above the shuffled null")
        if antisense_biased:
            basis.append("antisense-biased")
        if a10_present:
            basis.append("position 10 A bias on the sense strand")

        # A ping-pong signature is mechanistic evidence of piRNA amplification
        # and passive degradation cannot produce a 10 nt overlap bias, so it
        # stands on its own.  The residual gate applies only to the signatures
        # that degradation could mimic.
        if not pingpong and explained_by_expression:
            return TeCall(
                state="expressed_degradation_fragments_only",
                basis=(
                    "piRNA-size, antisense-biased signature present",
                    "but the small RNA abundance is explained by the family's own "
                    "expression level, and without a ping-pong signature that is "
                    "not evidence of silencing",
                ),
                conflicts=("pirna_signature_without_an_excess_over_expression",),
                open_questions=tuple(questions),
            )
        if rna_high:
            return TeCall(
                state="both_silenced_and_expressed",
                basis=tuple(basis + ["transcript abundant at the same time"]),
                open_questions=tuple(questions),
            )
        return TeCall(state="pirna_silenced", basis=tuple(basis), open_questions=tuple(questions))

    if sirna_dominant and strand_balanced and not u1_present and not a10_present:
        if explained_by_expression:
            return TeCall(
                state="expressed_degradation_fragments_only",
                basis=(
                    "siRNA-size signature present",
                    "but the small RNA abundance is explained by the family's own "
                    "expression level",
                ),
                conflicts=("sirna_signature_without_an_excess_over_expression",),
                open_questions=tuple(questions),
            )
        basis = (
            "siRNA-size small RNA dominant and strand-balanced",
            "no 1U or 10A bias, consistent with dsRNA from sense/antisense pairs "
            "or read-through transcription rather than with the piRNA pathway",
        )
        if rna_high:
            return TeCall(
                state="both_silenced_and_expressed",
                basis=basis + ("transcript abundant at the same time",),
                open_questions=tuple(questions),
            )
        return TeCall(state="sirna_targeted", basis=basis, open_questions=tuple(questions))

    if srna_present and not (pirna_dominant or sirna_dominant) and sense_biased:
        return TeCall(
            state="expressed_degradation_fragments_only",
            basis=(
                "no size-class peak, sense-biased, no 1U or 10A, no ping-pong",
                "small RNA abundance tracks the family's own expression",
            ),
            open_questions=tuple(questions),
        )

    if not srna_present and rna_present:
        return TeCall(
            state="expressed_degradation_fragments_only",
            basis=("transcript present with no small RNA population above threshold",),
            open_questions=tuple(questions),
        )

    conflicts: list[str] = []
    if pirna_dominant and not pingpong:
        conflicts.append("pirna_size_without_pingpong")
    if sirna_dominant and (u1_present or a10_present):
        conflicts.append("sirna_size_with_pirna_nucleotide_biases")
    if srna_present and not (pirna_dominant or sirna_dominant) and not sense_biased:
        conflicts.append("small_rna_present_without_a_size_class_or_strand_bias")
    if not conflicts:
        conflicts.append("layer_combination_not_in_the_state_table")
    return TeCall(
        state="conflicting",
        basis=("no state matched; the evidence columns carry the numbers",),
        conflicts=tuple(conflicts),
        open_questions=tuple(questions),
    )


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


def _read_rna_table(path: Path | None) -> dict[str, dict[str, Any]]:
    """Read per-family RNA-seq quantification, keyed on ``family``.

    Quantified against the consensus library with the same fractional
    multimapping weighting as the small RNA layer, so that both axes of the
    residual regression are in the same units.
    """
    if path is None:
        return {}
    layer: dict[str, dict[str, Any]] = {}
    with Path(path).open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name = str(row.get("family") or row.get("candidate") or "").strip()
            if not name:
                continue
            parsed: dict[str, Any] = {}
            for column in ("rna_depth_cpm", "rna_breadth", "rna_sense_frac"):
                raw = str(row.get(column, "")).strip()
                try:
                    parsed[column] = float(raw) if raw else None
                except ValueError:
                    parsed[column] = None
            layer[name] = parsed
    return layer


def _blank_if_none(value: Any) -> str:
    return "" if value is None else str(value)


def run_pirna_identification(
    consensus: Path,
    unique_srna_table: Path,
    outdir: Path,
    rna_table: Path | None = None,
    clusters: Path | None = None,
    thresholds: TeThresholds = TeThresholds(),
    fixed_size_windows: bool = False,
    job_log: Callable[[str], None] | None = None,
) -> dict[str, Any]:
    """Call piRNA clusters and the silencing state of every transposon family."""
    log = job_log or (lambda message: None)
    outdir = Path(outdir)
    (outdir / "tables").mkdir(parents=True, exist_ok=True)

    sequences = read_fasta(consensus)
    if not sequences:
        raise ValueError(f"The consensus file {consensus} contains no sequences.")

    alignments = read_unique_srna_table(unique_srna_table)
    windows = (
        DEFAULT_SIZE_WINDOWS
        if fixed_size_windows
        else size_windows_from_lengths(cpm_by_length(alignments))
    )
    log(f"Size windows: siRNA {windows.sirna}, piRNA {windows.pirna}.")

    indexed = group_alignments(alignments)
    groups = sorted({group for _, group in indexed} or {""})
    rna_layer = _read_rna_table(rna_table)

    cluster_rows = parse_protrac_clusters(clusters) if clusters is not None else []
    if cluster_rows:
        with (outdir / "tables" / "pirna_clusters.tsv").open(
            "w", newline="", encoding="utf-8"
        ) as handle:
            writer = csv.DictWriter(
                handle, fieldnames=list(cluster_rows[0].keys()), delimiter="\t"
            )
            writer.writeheader()
            writer.writerows(cluster_rows)
        log(f"Read {len(cluster_rows)} piRNA clusters.")

    # The residual is fitted per group, because the siRNA to piRNA balance is
    # tissue-dependent and a whole-body library must not set the null for an
    # ovary library.
    vectors: dict[tuple[str, str], dict[str, float]] = {}
    for name, sequence in sequences.items():
        for group in groups:
            vectors[(name, group)] = evidence_vector(
                indexed.get((name, group), []), len(sequence), windows
            )

    residuals: dict[tuple[str, str], float | None] = {}
    for group in groups:
        srna_for_group = {
            name: vectors[(name, group)]["srna_cpm"] for name in sequences
        }
        rna_for_group = {
            name: rna_layer[name]["rna_depth_cpm"]
            for name in sequences
            if name in rna_layer and rna_layer[name].get("rna_depth_cpm") is not None
        }
        fitted = expression_residuals(srna_for_group, rna_for_group)
        for name in sequences:
            residuals[(name, group)] = fitted.get(name)

    rows: list[dict[str, Any]] = []
    for name in sequences:
        for group in groups:
            vector = vectors[(name, group)]
            evidence: dict[str, Any] = dict(vector)
            evidence["rna_depth_cpm"] = rna_layer.get(name, {}).get("rna_depth_cpm")
            evidence["rna_breadth"] = rna_layer.get(name, {}).get("rna_breadth")
            residual = residuals[(name, group)]
            call = call_te_state(evidence, residual, thresholds)

            row: dict[str, Any] = {
                "family": name,
                "group": group,
                "consensus_length": len(sequences[name]),
                "n_replicates": replicate_count(indexed.get((name, group), [])),
                "state": call.state,
                "basis": "; ".join(call.basis),
                "conflicts": ";".join(call.conflicts),
                "open_questions": ";".join(call.open_questions),
                "residual": _blank_if_none(residual),
                "rna_depth_cpm": _blank_if_none(evidence["rna_depth_cpm"]),
                "rna_breadth": _blank_if_none(evidence["rna_breadth"]),
            }
            for column in _EVIDENCE_COLUMNS:
                row[column] = vector[column]
            rows.append(row)

    rows.sort(key=lambda row: (row["state"] != "conflicting", row["family"], row["group"]))

    table_path = outdir / "tables" / "te_silencing_calls.tsv"
    with table_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    counts = Counter(row["state"] for row in rows)
    manifest = {
        "module": "pirna-id",
        "consensus": str(consensus),
        "unique_srna_table": str(unique_srna_table),
        "rna_table": str(rna_table) if rna_table else "",
        "clusters": str(clusters) if clusters else "",
        "cluster_count": len(cluster_rows),
        "size_windows": windows.as_dict(),
        "size_windows_source": "fixed" if fixed_size_windows else "derived_from_library",
        "thresholds": thresholds.as_dict(),
        "multimapping_assignment": MULTIMAPPING_ASSIGNMENT,
        "residual_fit": "theil_sen_on_log1p_axes_per_group",
        "row_count": len(rows),
        "call_counts": dict(counts),
        "states": list(TE_STATES),
        "notes": [
            "No state asserts transpositional activity. That needs insertion "
            "polymorphism, long reads spanning novel insertions, or an intact "
            "full-length element plus a new insertion, none of which these three "
            "inputs provide.",
            "The silencing call rests on the residual of small RNA abundance "
            "against the family's own expression, fitted per group. Degradation "
            "fragments scale with transcript abundance and silencing products do "
            "not.",
            "The silent state says nothing about whether a family is intact.",
            f"Small RNA is assigned to families by {MULTIMAPPING_ASSIGNMENT}; "
            "unique-only assignment undercounts the youngest families, whose "
            "copies are most identical.",
        ],
    }
    (outdir / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True), encoding="utf-8"
    )

    return {
        "row_count": len(rows),
        "cluster_count": len(cluster_rows),
        "call_counts": dict(counts),
        "calls_table": str(table_path),
        "size_windows": windows.as_dict(),
        "message": (
            f"{len(rows)} family-group calls across {len(sequences)} families and "
            f"{len(groups)} groups; {len(cluster_rows)} piRNA clusters."
        ),
    }


def _main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("consensus", type=Path, help="TE family consensus FASTA")
    parser.add_argument("srna_table", type=Path, help="unique sRNA table from srna-mapping")
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--rna-table", type=Path, default=None)
    parser.add_argument("--clusters", type=Path, default=None, help="proTRAC output")
    parser.add_argument("--fixed-size-windows", action="store_true")
    args = parser.parse_args(argv)

    result = run_pirna_identification(
        args.consensus,
        args.srna_table,
        args.outdir,
        rna_table=args.rna_table,
        clusters=args.clusters,
        fixed_size_windows=args.fixed_size_windows,
        job_log=lambda message: print(message, file=sys.stderr),
    )
    print(result["message"])
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())
