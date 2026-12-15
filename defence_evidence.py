#!/usr/bin/env python3
"""Shared small RNA evidence scoring for the viral and transposon defence tools.

One candidate, whether a transposon family consensus or a viral contig, gets one
evidence vector.  The vector is computed from the unique sRNA table that
``srna-mapping`` already writes, so nothing here re-handles reads.

The vector says which small RNA population sits on a candidate.  It does not say
what the candidate is; that is the job of the two state machines in
``viral_sirna_identification`` and ``pirna_identification``, which read this
vector and apply their own thresholds.

Every threshold is the caller's.  This module measures and never calls.

See ``docs/superpowers/specs/2026-12-15-viral-transposon-defence-design.md``.
"""

from __future__ import annotations

import argparse
import csv
import json
import random
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import numpy as np

# The nucleotide-bias fields are reported as plain fractions, so an unbiased
# library sits near this value rather than near zero.
UNBIASED_NUCLEOTIDE_FRACTION = 0.25

# The ping-pong signature is a 10 nt overlap between the 5' ends of a sense and
# an antisense read.
PINGPONG_OVERLAP = 10

# Phasing is measured in the 21 nt register, and needs at least two registers of
# candidate to mean anything.
PHASE_REGISTER = 21
MIN_LENGTH_FOR_PHASING = 2 * PHASE_REGISTER


@dataclass(frozen=True)
class SrnaAlignment:
    """One small RNA alignment to one candidate, as the unique sRNA table has it."""

    candidate: str
    group: str
    sample_id: str
    sequence: str
    length: int
    strand: str
    start: int
    cpm: float


@dataclass(frozen=True)
class SizeWindows:
    """Inclusive length windows for the two small RNA classes."""

    sirna: tuple[int, int]
    pirna: tuple[int, int]

    def as_dict(self) -> dict[str, list[int]]:
        return {"sirna": list(self.sirna), "pirna": list(self.pirna)}


# Drosophila and Aedes conventions.  A run overrides these from its own library
# unless the caller asks for fixed windows.
DEFAULT_SIZE_WINDOWS = SizeWindows(sirna=(20, 22), pirna=(24, 29))

# Bands searched for each class's modal length when deriving windows from data.
SIRNA_SEARCH_BAND = (18, 23)
PIRNA_SEARCH_BAND = (24, 30)


def gini(values: Sequence[float]) -> float:
    """Gini coefficient of a coverage profile.

    0.0 means coverage is spread evenly, and values near 1.0 mean it sits in one
    hotspot.  An empty or all-zero profile is 0.0 rather than undefined, so that
    a candidate with no coverage does not have to be special-cased by callers.
    """
    array = np.asarray(list(values), dtype=float)
    if array.size == 0:
        return 0.0
    total = float(array.sum())
    if total <= 0.0:
        return 0.0
    # Mean absolute difference form, so a single hotspot among n gives
    # (n - 1) / n rather than a sorting-dependent value.
    absolute_differences = float(np.abs(array[:, None] - array[None, :]).sum())
    return absolute_differences / (2.0 * array.size * total)


def _modal_length(cpm_by_length: Mapping[int, float], band: tuple[int, int]) -> int | None:
    low, high = band
    in_band = {
        int(length): float(cpm)
        for length, cpm in cpm_by_length.items()
        if low <= int(length) <= high and float(cpm) > 0.0
    }
    if not in_band:
        return None
    return max(sorted(in_band), key=lambda length: in_band[length])


def size_windows_from_lengths(cpm_by_length: Mapping[int, float]) -> SizeWindows:
    """Derive the two size windows from a library's own length distribution.

    The 21 nt siRNA and 24 to 29 nt piRNA conventions come from Drosophila and
    Aedes and may be wrong for another insect, so each window is centred on the
    modal length its band actually shows.  A band with no signal keeps its
    default, which is recorded in the manifest as such.
    """
    sirna_centre = _modal_length(cpm_by_length, SIRNA_SEARCH_BAND)
    pirna_centre = _modal_length(cpm_by_length, PIRNA_SEARCH_BAND)
    sirna = (
        (sirna_centre - 1, sirna_centre + 1)
        if sirna_centre is not None
        else DEFAULT_SIZE_WINDOWS.sirna
    )
    pirna = (
        (pirna_centre - 1, pirna_centre + 1)
        if pirna_centre is not None
        else DEFAULT_SIZE_WINDOWS.pirna
    )
    return SizeWindows(sirna=sirna, pirna=pirna)


def nucleotide_fraction(
    alignments: Sequence[SrnaAlignment],
    position: int,
    base: str,
    strand: str,
) -> float:
    """Fraction of one strand's reads carrying ``base`` at a 1-based ``position``.

    Reported as a plain fraction rather than an enrichment, so an unbiased
    library sits near 0.25 and the threshold for calling a bias stays the
    caller's choice.
    """
    on_strand = [aln for aln in alignments if aln.strand == strand and len(aln.sequence) >= position]
    if not on_strand:
        return 0.0
    base = base.upper()
    matching = sum(1 for aln in on_strand if aln.sequence[position - 1].upper() == base)
    return matching / len(on_strand)


def _five_prime_positions(alignments: Iterable[SrnaAlignment], strand: str) -> list[int]:
    """1-based reference position of each read's 5' end on the given strand."""
    positions: list[int] = []
    for aln in alignments:
        if aln.strand != strand:
            continue
        if strand == "+":
            positions.append(aln.start)
        else:
            # On the minus strand the 5' end is the right-hand end of the
            # reference interval the read occupies.
            positions.append(aln.start + aln.length - 1)
    return positions


def _overlap_pairs(sense: Sequence[int], antisense: Sequence[int], overlap: int) -> int:
    """Count sense/antisense 5' end pairs whose reads overlap by exactly ``overlap``."""
    antisense_counts = Counter(antisense)
    # A sense read starting at s and an antisense read whose 5' end is at a
    # overlap by exactly `overlap` nt when a - s + 1 == overlap.
    return sum(antisense_counts.get(start + overlap - 1, 0) for start in sense)


def pingpong_z(
    alignments: Sequence[SrnaAlignment],
    iterations: int = 200,
    seed: int = 0,
) -> float:
    """Z-score of 10 nt 5'-overlap enrichment against a position-shuffled null.

    The z-score is a measurement.  The cutoff for calling it significant is the
    caller's choice.  Returns 0.0 when either strand is empty or the null has no
    spread, rather than an undefined value.
    """
    sense = _five_prime_positions(alignments, "+")
    antisense = _five_prime_positions(alignments, "-")
    if not sense or not antisense:
        return 0.0

    observed = _overlap_pairs(sense, antisense, PINGPONG_OVERLAP)

    low = min(min(sense), min(antisense))
    high = max(max(sense), max(antisense))
    if high <= low:
        return 0.0

    rng = random.Random(seed)
    null = []
    for _ in range(iterations):
        shuffled_sense = [rng.randint(low, high) for _ in sense]
        shuffled_antisense = [rng.randint(low, high) for _ in antisense]
        null.append(_overlap_pairs(shuffled_sense, shuffled_antisense, PINGPONG_OVERLAP))

    null_array = np.asarray(null, dtype=float)
    spread = float(null_array.std(ddof=0))
    if spread <= 0.0:
        return 0.0
    return (float(observed) - float(null_array.mean())) / spread


def _coverage_profile(alignments: Sequence[SrnaAlignment], candidate_length: int) -> np.ndarray:
    profile = np.zeros(max(int(candidate_length), 1), dtype=float)
    for aln in alignments:
        start = max(int(aln.start) - 1, 0)
        end = min(start + int(aln.length), profile.size)
        if end > start:
            profile[start:end] += float(aln.cpm)
    return profile


def _phasing_score(alignments: Sequence[SrnaAlignment], candidate_length: int) -> float:
    """Fraction of 5' ends sharing the modal residue class in the 21 nt register.

    A candidate too short to hold two registers scores 0.0, because a register
    cannot be distinguished from a single position there.
    """
    if candidate_length < MIN_LENGTH_FOR_PHASING:
        return 0.0
    starts = [int(aln.start) for aln in alignments]
    if not starts:
        return 0.0
    registers = Counter(start % PHASE_REGISTER for start in starts)
    return max(registers.values()) / len(starts)


def _cpm_fraction_in_window(
    cpm_by_length: Mapping[int, float],
    window: tuple[int, int],
    total_cpm: float,
) -> float:
    if total_cpm <= 0.0:
        return 0.0
    low, high = window
    inside = sum(cpm for length, cpm in cpm_by_length.items() if low <= length <= high)
    return inside / total_cpm


def evidence_vector(
    alignments: Sequence[SrnaAlignment],
    candidate_length: int,
    windows: SizeWindows = DEFAULT_SIZE_WINDOWS,
) -> dict[str, float]:
    """The small RNA half of a candidate's evidence.

    Every field is a measurement.  A candidate with no alignments gets zeros
    throughout rather than an error, so that "no small RNA" is a reportable
    result and not a crash.
    """
    total_cpm = float(sum(aln.cpm for aln in alignments))
    cpm_by_length: dict[int, float] = defaultdict(float)
    for aln in alignments:
        cpm_by_length[int(aln.length)] += float(aln.cpm)

    sense_cpm = float(sum(aln.cpm for aln in alignments if aln.strand == "+"))
    profile = _coverage_profile(alignments, candidate_length)
    covered = int((profile > 0.0).sum())

    return {
        "srna_cpm": total_cpm,
        "srna_breadth": covered / max(int(candidate_length), 1),
        "coverage_gini": gini(profile),
        "size_peak": max(cpm_by_length, key=lambda k: cpm_by_length[k]) if cpm_by_length else 0,
        "size_frac_sirna": _cpm_fraction_in_window(cpm_by_length, windows.sirna, total_cpm),
        "size_frac_pirna": _cpm_fraction_in_window(cpm_by_length, windows.pirna, total_cpm),
        "srna_sense_frac": (sense_cpm / total_cpm) if total_cpm > 0.0 else 0.0,
        "u1_antisense_frac": nucleotide_fraction(alignments, 1, "T", "-"),
        "a10_sense_frac": nucleotide_fraction(alignments, 10, "A", "+"),
        "pingpong_z": pingpong_z(alignments),
        "phasing_score": _phasing_score(alignments, candidate_length),
        "distinct_sequences": len({aln.sequence for aln in alignments}),
    }


# Fewer than this many candidates with both axes leaves the regression in 8.3
# with no usable null, so every residual is reported as not measured.
#
# Ten rather than three: the robust fit tolerates about 29 percent outliers, and
# the outliers here are exactly the silenced families the fit is meant to find.
# On six families with two silenced, the two drag the line far enough that
# neither clears the cutoff. A real run has hundreds of families with a minority
# silenced, where this is not a problem; on a small set, reporting "not measured"
# is more honest than reporting a number fitted through too few points.
MIN_CANDIDATES_FOR_RESIDUAL = 10


def expression_residuals(
    srna_cpm: Mapping[str, float],
    rna_depth_cpm: Mapping[str, float],
) -> dict[str, float | None]:
    """Residual of log1p(srna_cpm) against log1p(rna_depth_cpm), per candidate.

    Degradation fragments scale with transcript abundance and silencing products
    do not, so a candidate sitting on the line is explained by its own
    expression and one sitting above it is not.  This is the within-sample null
    that replaces an absolute small RNA threshold.

    A candidate missing an RNA value, or a set too small to fit a line, gets
    ``None`` rather than 0.0, so that "not measured" stays distinct from
    "measured as average".
    """
    paired = [
        name
        for name in srna_cpm
        if name in rna_depth_cpm and rna_depth_cpm[name] is not None
    ]
    residuals: dict[str, float | None] = {name: None for name in srna_cpm}
    if len(paired) < MIN_CANDIDATES_FOR_RESIDUAL:
        return residuals

    x = np.log1p(np.asarray([float(rna_depth_cpm[name]) for name in paired], dtype=float))
    y = np.log1p(np.asarray([float(srna_cpm[name]) for name in paired], dtype=float))
    if float(np.ptp(x)) == 0.0:
        return residuals

    slope, intercept = theil_sen_fit(x, y)
    for name, predicted, observed in zip(paired, slope * x + intercept, y):
        residuals[name] = float(observed - predicted)
    return residuals


def theil_sen_fit(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """Robust line fit: median of pairwise slopes, median intercept.

    Ordinary least squares is the wrong fit here.  The point of the regression
    is to find the candidates that sit far above the line, and those same
    candidates tilt a least-squares line enough to push every on-line candidate
    negative.  On a set of six with one strongly silenced family, least squares
    put the five on-line families between -2.2 and +0.56, which is not a usable
    null.  Theil-Sen tolerates up to about 29 percent outliers and needs no
    tuning constant, so the line stays where the bulk of the candidates are.
    """
    n = x.size
    slopes = [
        (y[j] - y[i]) / (x[j] - x[i])
        for i in range(n)
        for j in range(i + 1, n)
        if x[j] != x[i]
    ]
    if not slopes:
        return 0.0, float(np.median(y))
    slope = float(np.median(np.asarray(slopes, dtype=float)))
    intercept = float(np.median(y - slope * x))
    return slope, intercept


# --- reading the existing table --------------------------------------------


def read_unique_srna_table(path: Path) -> list[SrnaAlignment]:
    """Read the unique sRNA table written by ``srna-mapping``.

    The candidate comes from the ``contig`` column and never from parsing
    ``siRNA_name``: that name is built by joining on underscores, colons,
    parentheses and hyphens, all of which occur inside real contig and
    transposon family names, so parsing it back splits them.
    """
    alignments: list[SrnaAlignment] = []
    with Path(path).open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            try:
                start = int(str(row.get("start_1based", "")).strip())
                length = int(str(row.get("length", "")).strip())
                cpm = float(str(row.get("CPM", "")).strip())
            except (TypeError, ValueError):
                continue
            candidate = str(row.get("contig", "")).strip()
            if not candidate:
                continue
            alignments.append(
                SrnaAlignment(
                    candidate=candidate,
                    group=str(row.get("group", "")).strip(),
                    sample_id=str(row.get("sample_id", "")).strip(),
                    sequence=str(row.get("sequence", "")).strip().upper().replace("U", "T"),
                    length=length,
                    strand=str(row.get("strand", "+")).strip() or "+",
                    start=start,
                    cpm=cpm,
                )
            )
    return alignments


def group_alignments(
    alignments: Sequence[SrnaAlignment],
) -> dict[tuple[str, str], list[SrnaAlignment]]:
    """Index alignments by ``(candidate, group)``, the key of every call table."""
    indexed: dict[tuple[str, str], list[SrnaAlignment]] = defaultdict(list)
    for aln in alignments:
        indexed[(aln.candidate, aln.group)].append(aln)
    return dict(indexed)


def cpm_by_length(alignments: Sequence[SrnaAlignment]) -> dict[int, float]:
    """Library-wide CPM per read length, for deriving size windows."""
    totals: dict[int, float] = defaultdict(float)
    for aln in alignments:
        totals[int(aln.length)] += float(aln.cpm)
    return dict(totals)


def replicate_count(alignments: Sequence[SrnaAlignment]) -> int:
    """Number of distinct samples contributing to a ``(candidate, group)`` row."""
    return len({aln.sample_id for aln in alignments if aln.sample_id})


def mean_and_sem(values: Sequence[float]) -> tuple[float, float]:
    """Mean and standard error, matching the project's reporting convention."""
    if not values:
        return 0.0, 0.0
    array = np.asarray(list(values), dtype=float)
    if array.size < 2:
        return float(array.mean()), 0.0
    return float(array.mean()), float(array.std(ddof=1) / np.sqrt(array.size))


def _main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("table", type=Path, help="unique sRNA table from srna-mapping")
    parser.add_argument(
        "--candidate-length",
        type=int,
        default=1000,
        help="candidate length used for breadth and coverage fields",
    )
    parser.add_argument(
        "--fixed-size-windows",
        action="store_true",
        help="keep the default size windows instead of deriving them from the library",
    )
    args = parser.parse_args(argv)

    alignments = read_unique_srna_table(args.table)
    windows = (
        DEFAULT_SIZE_WINDOWS
        if args.fixed_size_windows
        else size_windows_from_lengths(cpm_by_length(alignments))
    )
    report = {
        "size_windows": windows.as_dict(),
        "candidates": {
            f"{candidate}|{group}": evidence_vector(rows, args.candidate_length, windows)
            for (candidate, group), rows in sorted(group_alignments(alignments).items())
        },
    }
    json.dump(report, sys.stdout, indent=2, sort_keys=True)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())
