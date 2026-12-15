"""Tests for de novo viral transcript identification.

See docs/superpowers/specs/2026-12-15-viral-transposon-defence-design.md section 5.
"""

from __future__ import annotations

import csv
import json

import pytest

from viral_transcript_identification import (
    assembly_residence,
    merge_intervals,
    parse_diamond_tsv,
    parse_palmscan_tsv,
    parse_rdrpcatch_tsv,
    run_viral_transcript_identification,
)


def _rows(path):
    return list(csv.DictReader(path.read_text().splitlines(), delimiter="\t"))


def test_merge_intervals_collapses_overlaps_and_touching_ranges():
    assert merge_intervals([(1, 300), (200, 400), (500, 600)]) == [(1, 400), (500, 600)]
    assert merge_intervals([(10, 20), (21, 30)]) == [(10, 30)]
    assert merge_intervals([]) == []


def test_assembly_residence_merges_overlapping_hsps_before_measuring_coverage(tmp_path):
    path = tmp_path / "hits.tsv"
    path.write_text(
        "v1\tchr1\t99.0\t300\t0\t0\t1\t300\t1000\t1300\t0.0\t500\n"
        "v1\tchr1\t98.0\t200\t0\t0\t200\t400\t1200\t1400\t0.0\t400\n"
        "v1\tchr2\t95.0\t100\t0\t0\t501\t600\t50\t150\t0.0\t200\n"
        "v2\tchr1\t80.0\t400\t0\t0\t1\t400\t5000\t5400\t0.0\t300\n"
    )
    res = assembly_residence(path, {"v1": 1000, "v2": 1000})
    assert res["v1"][0] == pytest.approx(0.5)
    assert res["v1"][1] == 2
    assert res["v2"] == (0.0, 0)


def test_assembly_residence_handles_reversed_query_coordinates(tmp_path):
    path = tmp_path / "hits.tsv"
    path.write_text("v1\tchr1\t99.0\t100\t0\t0\t300\t201\t1\t100\t0.0\t100\n")
    res = assembly_residence(path, {"v1": 1000})
    assert res["v1"][0] == pytest.approx(0.1)


def test_parse_rdrpcatch_keeps_the_best_hit_per_contig(tmp_path):
    path = tmp_path / "r.tsv"
    path.write_text(
        "Contig_name\tRdRp_HMM_profile\tE-value\n"
        "v1\tRVMT_1234\t1e-30\n"
        "v1\tZayed_55\t1e-40\n"
        "v2\tLucaProt_9\t1e-6\n"
    )
    assert parse_rdrpcatch_tsv(path) == {"v1": ("Zayed_55", 1e-40), "v2": ("LucaProt_9", 1e-6)}


def test_parse_rdrpcatch_applies_the_evalue_cutoff(tmp_path):
    path = tmp_path / "r.tsv"
    path.write_text(
        "Contig_name\tRdRp_HMM_profile\tE-value\n"
        "weak\tNeoRdRp_1\t1e-3\n"
        "strong\tZayed_55\t1e-40\n"
    )
    hits = parse_rdrpcatch_tsv(path, max_evalue=1e-5)
    assert "weak" not in hits
    assert "strong" in hits


def test_parse_palmscan_reports_confirmed_motifs(tmp_path):
    path = tmp_path / "p.tsv"
    path.write_text("Query\tOrder\tScore\nv1\tRdRp\t40\nv3\tRdRp\t31\n")
    assert parse_palmscan_tsv(path) == {"v1", "v3"}


def test_parse_diamond_keeps_the_best_annotation_per_contig(tmp_path):
    path = tmp_path / "d.tsv"
    path.write_text(
        "v1\tacc|iflavirus polyprotein\t70.0\t300\t0\t0\t1\t300\t1\t300\t1e-80\t300\n"
        "v1\tacc|unclassified virus\t40.0\t300\t0\t0\t1\t300\t1\t300\t1e-10\t100\n"
    )
    assert parse_diamond_tsv(path)["v1"] == "acc|iflavirus polyprotein"


def test_run_writes_a_candidate_table_and_records_missing_evidence(tmp_path):
    contigs = tmp_path / "c.fasta"
    contigs.write_text(">v1\n" + "ACGT" * 50 + "\n")

    result = run_viral_transcript_identification(contigs, tmp_path / "out")

    rows = _rows(tmp_path / "out" / "tables" / "viral_candidates.tsv")
    assert rows[0]["candidate"] == "v1"
    assert rows[0]["length"] == "200"
    assert rows[0]["asm_cov_frac"] == ""
    assert "no_assembly_hits" in rows[0]["open_questions"]
    assert "no_genomic_reads" in rows[0]["open_questions"]
    assert result["candidate_count"] == 1


def test_run_never_reports_junction_reads_without_genomic_reads(tmp_path):
    contigs = tmp_path / "c.fasta"
    contigs.write_text(">v1\nACGTACGTACGT\n")
    run_viral_transcript_identification(contigs, tmp_path / "out")
    rows = _rows(tmp_path / "out" / "tables" / "viral_candidates.tsv")
    assert rows[0]["junction_reads"] == ""
    assert rows[0]["flank_both_sides"] == ""


def test_run_joins_assembly_hits_and_rdrp_evidence(tmp_path):
    contigs = tmp_path / "c.fasta"
    contigs.write_text(">v1\n" + "ACGT" * 250 + "\n>v2\n" + "TTTT" * 250 + "\n")
    hits = tmp_path / "hits.tsv"
    hits.write_text("v1\tchr1\t99.0\t900\t0\t0\t1\t900\t1\t900\t0.0\t900\n")
    rdrp = tmp_path / "r.tsv"
    rdrp.write_text("Contig_name\tRdRp_HMM_profile\tE-value\nv2\tZayed_55\t1e-40\n")

    run_viral_transcript_identification(
        contigs, tmp_path / "out", assembly_hits=hits, rdrp_hits=rdrp
    )

    rows = {r["candidate"]: r for r in _rows(tmp_path / "out" / "tables" / "viral_candidates.tsv")}
    assert float(rows["v1"]["asm_cov_frac"]) == pytest.approx(0.9)
    assert rows["v1"]["rdrp_hit"] == ""
    assert rows["v2"]["asm_cov_frac"] == "0.0"
    assert rows["v2"]["rdrp_hit"] == "Zayed_55"


def test_manifest_records_the_evalue_and_the_integration_caveat(tmp_path):
    contigs = tmp_path / "c.fasta"
    contigs.write_text(">v1\nACGT\n")
    run_viral_transcript_identification(contigs, tmp_path / "out", max_evalue=1e-9)
    manifest = json.loads((tmp_path / "out" / "run_manifest.json").read_text())
    assert manifest["max_evalue"] == 1e-9
    assert manifest["min_identity"] == 90.0
    assert any("assembly" in note.lower() for note in manifest["notes"])


# --- the RNA layer, which the viral siRNA page requires ----------------------


def test_parse_rna_coverage_reads_blanks_as_not_measured(tmp_path):
    from viral_transcript_identification import parse_rna_coverage_tsv

    path = tmp_path / "rna.tsv"
    path.write_text(
        "candidate\trna_breadth\trna_depth_cpm\trna_sense_frac\n"
        "v1\t0.9\t120.0\t0.55\n"
        "v2\t\t\t\n"
    )
    layer = parse_rna_coverage_tsv(path)
    assert layer["v1"]["rna_breadth"] == pytest.approx(0.9)
    assert layer["v1"]["rna_negative_strand"] is True
    assert layer["v2"]["rna_breadth"] is None
    assert layer["v2"]["rna_negative_strand"] is None


def test_parse_rna_coverage_calls_sense_only_coverage_negative_strand_false(tmp_path):
    from viral_transcript_identification import parse_rna_coverage_tsv

    path = tmp_path / "rna.tsv"
    path.write_text(
        "candidate\trna_breadth\trna_depth_cpm\trna_sense_frac\nv1\t0.9\t120.0\t0.99\n"
    )
    assert parse_rna_coverage_tsv(path)["v1"]["rna_negative_strand"] is False


def test_parse_rna_coverage_prefers_an_explicit_negative_strand_column(tmp_path):
    from viral_transcript_identification import parse_rna_coverage_tsv

    path = tmp_path / "rna.tsv"
    path.write_text(
        "candidate\trna_breadth\trna_depth_cpm\trna_sense_frac\trna_negative_strand\n"
        "v1\t0.9\t120.0\t0.99\ttrue\n"
    )
    assert parse_rna_coverage_tsv(path)["v1"]["rna_negative_strand"] is True


def test_run_carries_the_rna_layer_into_the_candidate_table(tmp_path):
    contigs = tmp_path / "c.fasta"
    contigs.write_text(">v1\n" + "ACGT" * 50 + "\n")
    rna = tmp_path / "rna.tsv"
    rna.write_text(
        "candidate\trna_breadth\trna_depth_cpm\trna_sense_frac\nv1\t0.9\t120.0\t0.55\n"
    )

    run_viral_transcript_identification(contigs, tmp_path / "out", rna_coverage=rna)

    row = _rows(tmp_path / "out" / "tables" / "viral_candidates.tsv")[0]
    assert float(row["rna_breadth"]) == pytest.approx(0.9)
    assert row["rna_negative_strand"] == "True"
    assert "no_rnaseq_counterpart" not in row["open_questions"]


def test_run_without_rna_coverage_flags_every_row(tmp_path):
    contigs = tmp_path / "c.fasta"
    contigs.write_text(">v1\nACGTACGT\n")
    run_viral_transcript_identification(contigs, tmp_path / "out")
    row = _rows(tmp_path / "out" / "tables" / "viral_candidates.tsv")[0]
    assert "no_rnaseq_counterpart" in row["open_questions"]
    assert row["rna_breadth"] == ""
