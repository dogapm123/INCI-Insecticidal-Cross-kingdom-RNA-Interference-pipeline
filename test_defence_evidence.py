"""Tests for the shared evidence scoring behind the defence tools.

See docs/superpowers/specs/2026-12-15-viral-transposon-defence-design.md.
"""

from __future__ import annotations

import csv

import pytest

from defence_evidence import (
    DEFAULT_SIZE_WINDOWS,
    SrnaAlignment,
    evidence_vector,
    expression_residuals,
    gini,
    nucleotide_fraction,
    pingpong_z,
    read_unique_srna_table,
    size_windows_from_lengths,
)


def _aln(
    *,
    candidate: str = "cand",
    group: str = "g1",
    sample_id: str = "s1",
    sequence: str = "",
    length: int = 21,
    strand: str = "+",
    start: int = 1,
    cpm: float = 1.0,
) -> SrnaAlignment:
    if not sequence:
        sequence = "ACGT" * 10
        sequence = sequence[:length]
    return SrnaAlignment(
        candidate=candidate,
        group=group,
        sample_id=sample_id,
        sequence=sequence,
        length=length,
        strand=strand,
        start=start,
        cpm=cpm,
    )


# --- statistics -------------------------------------------------------------


def test_gini_is_zero_for_equal_coverage():
    assert gini([5.0, 5.0, 5.0, 5.0]) == pytest.approx(0.0)


def test_gini_approaches_one_for_single_hotspot():
    assert gini([0.0, 0.0, 0.0, 100.0]) == pytest.approx(0.75)


def test_gini_of_empty_and_all_zero_is_zero():
    assert gini([]) == 0.0
    assert gini([0.0, 0.0]) == 0.0


def test_size_windows_from_lengths_tracks_the_library_peaks():
    cpm = {20: 1.0, 21: 2.0, 22: 40.0, 23: 3.0, 26: 10.0, 27: 30.0, 28: 8.0}
    windows = size_windows_from_lengths(cpm)
    assert windows.sirna == (21, 23)
    assert windows.pirna == (26, 28)


def test_size_windows_fall_back_to_the_defaults_when_a_band_is_empty():
    windows = size_windows_from_lengths({21: 5.0})
    assert windows.sirna == (20, 22)
    assert windows.pirna == DEFAULT_SIZE_WINDOWS.pirna


def test_nucleotide_fraction_counts_only_the_named_strand():
    alns = [
        _aln(sequence="TACGTACGTACGTACGTACGT", strand="-", length=21),
        _aln(sequence="AACGTACGTACGTACGTACGT", strand="-", length=21),
        _aln(sequence="TACGTACGTACGTACGTACGT", strand="+", length=21),
    ]
    assert nucleotide_fraction(alns, 1, "T", "-") == pytest.approx(0.5)


def test_nucleotide_fraction_is_zero_when_the_strand_is_absent():
    alns = [_aln(sequence="TACGTACGTACGTACGTACGT", strand="+", length=21)]
    assert nucleotide_fraction(alns, 1, "T", "-") == 0.0


def test_pingpong_z_is_high_for_exact_ten_nt_overlaps():
    # A sense read at s and an antisense read whose 5' end sits at s + 9 overlap
    # by exactly 10 nt.  For 21 nt reads that puts the antisense start at s - 11.
    sense_starts = (21, 41, 61, 81)
    alns = [_aln(start=s, strand="+", length=21) for s in sense_starts]
    alns += [_aln(start=s - 11, strand="-", length=21) for s in sense_starts]
    assert pingpong_z(alns) > 3.0


def test_pingpong_z_is_zero_without_opposite_strand_reads():
    alns = [_aln(start=s, strand="+", length=21) for s in (1, 21, 41)]
    assert pingpong_z(alns) == 0.0


def test_pingpong_z_is_reproducible_for_a_given_seed():
    alns = [_aln(start=s, strand="+", length=21) for s in range(1, 60, 3)]
    alns += [_aln(start=s, strand="-", length=21) for s in range(7, 66, 3)]
    assert pingpong_z(alns, seed=7) == pingpong_z(alns, seed=7)


# --- the vector -------------------------------------------------------------


def test_evidence_vector_on_a_balanced_sirna_population():
    alns = [_aln(start=s, strand="+", length=21, cpm=1.0) for s in range(1, 100, 7)]
    alns += [_aln(start=s, strand="-", length=21, cpm=1.0) for s in range(1, 100, 7)]
    v = evidence_vector(alns, candidate_length=120)
    assert v["srna_sense_frac"] == pytest.approx(0.5)
    assert v["size_frac_sirna"] == pytest.approx(1.0)
    assert v["size_frac_pirna"] == pytest.approx(0.0)
    assert v["size_peak"] == 21
    assert v["coverage_gini"] < 0.5


def test_evidence_vector_with_no_alignments_is_all_zero_not_an_error():
    v = evidence_vector([], candidate_length=500)
    assert v["srna_cpm"] == 0.0
    assert v["srna_sense_frac"] == 0.0
    assert v["size_frac_sirna"] == 0.0
    assert v["size_frac_pirna"] == 0.0
    assert v["size_peak"] == 0
    assert v["coverage_gini"] == 0.0
    assert v["phasing_score"] == 0.0
    assert v["srna_breadth"] == 0.0
    assert v["distinct_sequences"] == 0


def test_evidence_vector_on_a_candidate_shorter_than_the_register():
    v = evidence_vector([_aln(start=1, strand="+", length=15)], candidate_length=15)
    assert v["srna_breadth"] == pytest.approx(1.0)
    assert v["phasing_score"] == 0.0


def test_evidence_vector_splits_the_size_classes_on_the_supplied_windows():
    alns = [_aln(start=1, strand="+", length=21, cpm=3.0)]
    alns += [_aln(start=30, strand="-", length=27, cpm=1.0)]
    v = evidence_vector(alns, candidate_length=200)
    assert v["size_frac_sirna"] == pytest.approx(0.75)
    assert v["size_frac_pirna"] == pytest.approx(0.25)


def test_read_unique_srna_table_recovers_names_with_separators(tmp_path):
    path = tmp_path / "unique_sRNAs.tsv"
    path.write_text(
        "sample_id\tgroup\tsiRNA_name\tsequence\tlength\tmismatches\tcontig\tstrand\t"
        "start_1based\tend_1based\tCPM\n"
        "s1\tg1\tGypsy-1_i:300-320(+)_mm0_g1\tACGT\t21\t0\tGypsy-1_i:300-320(+)\t+\t1\t21\t2.5\n"
    )
    alns = read_unique_srna_table(path)
    assert alns[0].candidate == "Gypsy-1_i:300-320(+)"
    assert alns[0].cpm == pytest.approx(2.5)
    assert alns[0].group == "g1"


def test_read_unique_srna_table_skips_rows_with_an_unparsable_position(tmp_path):
    path = tmp_path / "unique_sRNAs.tsv"
    path.write_text(
        "sample_id\tgroup\tsequence\tlength\tcontig\tstrand\tstart_1based\tCPM\n"
        "s1\tg1\tACGT\t21\tc1\t+\t1\t2.5\n"
        "s1\tg1\tACGT\t21\tc1\t+\t\t2.5\n"
    )
    assert len(read_unique_srna_table(path)) == 1


# --- the residual regression ------------------------------------------------


def test_expression_residuals_separates_silenced_from_degraded():
    # Twenty families on a line and two far above it: the realistic shape, where
    # the silenced minority does not drag the robust fit.
    rna = {f"fam{i}": float(10 * i) for i in range(1, 21)}
    srna = {f"fam{i}": float(2 * i) for i in range(1, 21)}
    rna["silenced_a"] = 10.0
    srna["silenced_a"] = 500.0
    rna["silenced_b"] = 20.0
    srna["silenced_b"] = 800.0

    res = expression_residuals(srna, rna)

    assert res["silenced_a"] > 0.5
    assert res["silenced_b"] > 0.5
    assert all(abs(res[f"fam{i}"]) < 0.5 for i in range(1, 21))


def test_expression_residuals_returns_none_below_the_minimum_candidate_count():
    # Six families is too few for the within-sample null to mean anything.
    rna = {f"fam{i}": float(10 * i) for i in range(1, 7)}
    srna = {f"fam{i}": float(2 * i) for i in range(1, 7)}
    res = expression_residuals(srna, rna)
    assert all(value is None for value in res.values())


def test_expression_residuals_returns_none_for_a_single_candidate():
    res = expression_residuals({"only": 5.0}, {"only": 1.0})
    assert res["only"] is None


def test_expression_residuals_returns_none_for_candidates_missing_rna():
    srna = {f"fam{i}": float(i) for i in range(1, 13)}
    rna = {f"fam{i}": float(10 * i) for i in range(1, 12)}
    res = expression_residuals(srna, rna)
    assert res["fam12"] is None
    assert res["fam1"] is not None
