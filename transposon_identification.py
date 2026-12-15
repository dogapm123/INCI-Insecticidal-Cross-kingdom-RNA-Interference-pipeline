#!/usr/bin/env python3
"""Transposon identification: import a TE consensus library and describe it.

Version one imports a library rather than building one.  The reason is the host
app's job system: ``PIPELINE_JOBS`` holds jobs in memory on daemon threads
inside the local HTTP process, with no persistence and no resume, so a multi-day
Earl Grey or RepeatModeler2 run does not survive an app restart and leaves no
recoverable state.  Making it survive is a larger change than the science in
this class.  So this page accepts a consensus FASTA, joins whatever
classification and copy annotation the user supplies, and records in the
manifest that no library was built.

TEsorter and RepeatMasker are optional.  When their outputs are not supplied the
run records a skip reason and keeps going, and the fields they would have filled
stay empty rather than becoming zero, so that "not measured" and "measured as
zero" stay distinct in every downstream table.

See ``docs/superpowers/specs/2026-12-15-viral-transposon-defence-design.md``.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

# Fields TEsorter leaves as a placeholder rather than a classification.
_TESORTER_PLACEHOLDERS = {"none", "unknown", "na", "n/a", "", "-", "mixture"}

# RepeatMasker .out columns, 0-based, after whitespace splitting.
_RM_QUERY_BEGIN = 5
_RM_QUERY_END = 6
_RM_REPEAT_NAME = 9
_RM_MIN_FIELDS = 11


@dataclass(frozen=True)
class TeFamily:
    """One transposon family from the imported consensus library."""

    name: str
    consensus: str
    classification: str = ""
    copy_count: int | None = None
    genome_bp: int | None = None

    @property
    def consensus_length(self) -> int:
        return len(self.consensus)


def read_fasta(path: Path) -> dict[str, str]:
    """Read a FASTA file into name to sequence, keyed on the first whitespace token."""
    sequences: dict[str, str] = {}
    name = ""
    chunks: list[str] = []
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    sequences[name] = "".join(chunks)
                name = line[1:].split()[0] if len(line) > 1 else ""
                chunks = []
            elif name:
                chunks.append(line)
    if name:
        sequences[name] = "".join(chunks)
    return sequences


def parse_tesorter_classification(path: Path) -> dict[str, str]:
    """Read a TEsorter ``.cls.tsv`` into family name to a slash-joined label.

    TEsorter's primary database REXdb is built for plant LTR retrotransposons, so
    outside LTR elements these labels are provisional for an insect and are
    reported as such rather than as the family assignment.
    """
    labels: dict[str, str] = {}
    with Path(path).open(newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header: list[str] = []
        for row in reader:
            if not row:
                continue
            if row[0].startswith("#"):
                header = [cell.strip().lstrip("#").lower() for cell in row]
                continue
            if not header:
                continue
            record = dict(zip(header, [cell.strip() for cell in row]))
            name = record.get("te", "")
            if not name:
                continue
            parts = [
                record.get(field, "")
                for field in ("order", "superfamily", "clade")
            ]
            kept = [part for part in parts if part.lower() not in _TESORTER_PLACEHOLDERS]
            if kept:
                labels[name] = "/".join(kept)
    return labels


def parse_repeatmasker_out(path: Path) -> dict[str, tuple[int, int]]:
    """Read a RepeatMasker ``.out`` into family name to (copy count, total bp)."""
    counts: dict[str, int] = {}
    bases: dict[str, int] = {}
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.split()
            if len(fields) < _RM_MIN_FIELDS:
                continue
            try:
                begin = int(fields[_RM_QUERY_BEGIN])
                end = int(fields[_RM_QUERY_END])
                float(fields[0])
            except (TypeError, ValueError):
                continue
            name = fields[_RM_REPEAT_NAME]
            counts[name] = counts.get(name, 0) + 1
            bases[name] = bases.get(name, 0) + (end - begin + 1)
    return {name: (counts[name], bases[name]) for name in sorted(counts)}


def _write_tsv(path: Path, fieldnames: Sequence[str], rows: Sequence[Mapping[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(fieldnames), delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _blank_if_none(value: Any) -> str:
    """Absent evidence is the empty string, never 0."""
    return "" if value is None else str(value)


def run_transposon_identification(
    consensus_fasta: Path,
    outdir: Path,
    genome: Path | None = None,
    classification: Path | None = None,
    copy_annotation: Path | None = None,
    job_log: Callable[[str], None] | None = None,
) -> dict[str, Any]:
    """Import a TE consensus library and write the family table the later pages read."""
    log = job_log or (lambda message: None)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    sequences = read_fasta(consensus_fasta)
    if not sequences:
        raise ValueError(
            f"The consensus library {consensus_fasta} contains no sequences."
        )
    log(f"Imported {len(sequences)} transposon family consensi.")

    skipped: list[str] = []
    labels: dict[str, str] = {}
    if classification is not None:
        labels = parse_tesorter_classification(classification)
        log(f"Joined {len(labels)} TEsorter classifications.")
    else:
        skipped.append("tesorter")

    copies: dict[str, tuple[int, int]] = {}
    if copy_annotation is not None:
        copies = parse_repeatmasker_out(copy_annotation)
        log(f"Joined copy annotation for {len(copies)} families.")
    else:
        skipped.append("repeatmasker")

    families = [
        TeFamily(
            name=name,
            consensus=sequence,
            classification=labels.get(name, ""),
            copy_count=copies.get(name, (None, None))[0],
            genome_bp=copies.get(name, (None, None))[1],
        )
        for name, sequence in sequences.items()
    ]

    consensus_out = outdir / "te_consensus.fasta"
    consensus_out.write_text(
        "".join(f">{family.name}\n{family.consensus}\n" for family in families),
        encoding="utf-8",
    )

    _write_tsv(
        outdir / "tables" / "te_families.tsv",
        ("family", "classification", "consensus_length", "copy_count", "genome_bp"),
        [
            {
                "family": family.name,
                "classification": family.classification,
                "consensus_length": family.consensus_length,
                "copy_count": _blank_if_none(family.copy_count),
                "genome_bp": _blank_if_none(family.genome_bp),
            }
            for family in families
        ],
    )

    open_questions = ["de_novo_library_construction"]
    if genome is None:
        open_questions.append("no_genome_supplied")
    if classification is None:
        open_questions.append("classification_not_supplied")
    if copy_annotation is None:
        open_questions.append("copy_annotation_not_supplied")

    manifest = {
        "module": "transposon-id",
        "library_source": "imported",
        "consensus_fasta": str(consensus_fasta),
        "genome": str(genome) if genome else "",
        "family_count": len(families),
        "classified_count": sum(1 for family in families if family.classification),
        "copy_annotated_count": sum(1 for family in families if family.copy_count is not None),
        "skipped_tools": skipped,
        "open_questions": open_questions,
        "notes": [
            "Version one imports a consensus library and does not build one; the app's "
            "job system cannot survive a multi-day RepeatModeler2 or Earl Grey run.",
            "TEsorter labels outside LTR elements are provisional for an insect, since "
            "its primary database is built for plant LTR retrotransposons.",
        ],
    }
    (outdir / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True), encoding="utf-8"
    )

    return {
        "family_count": len(families),
        "consensus_fasta": str(consensus_out),
        "families_table": str(outdir / "tables" / "te_families.tsv"),
        "skipped_tools": skipped,
        "open_questions": open_questions,
        "message": (
            f"Imported {len(families)} transposon families. "
            f"{manifest['classified_count']} classified, "
            f"{manifest['copy_annotated_count']} copy-annotated."
        ),
    }


def _main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("consensus", type=Path, help="TE family consensus FASTA")
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--genome", type=Path, default=None)
    parser.add_argument("--classification", type=Path, default=None, help="TEsorter .cls.tsv")
    parser.add_argument("--copy-annotation", type=Path, default=None, help="RepeatMasker .out")
    args = parser.parse_args(argv)

    result = run_transposon_identification(
        args.consensus,
        args.outdir,
        genome=args.genome,
        classification=args.classification,
        copy_annotation=args.copy_annotation,
        job_log=lambda message: print(message, file=sys.stderr),
    )
    print(result["message"])
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())
