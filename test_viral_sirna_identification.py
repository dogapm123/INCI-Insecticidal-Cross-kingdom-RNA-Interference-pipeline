"""Tests for the viral siRNA state machine.

See docs/superpowers/specs/2026-12-15-viral-transposon-defence-design.md section 7.
"""

from __future__ import annotations

import csv

import pytest

from viral_sirna_identification import (
    VIRUS_STATES,
    VirusThresholds,
    call_virus_state,
    run_viral_sirna_identification,
)


def _evidence(**overrides):
    base = {
        "asm_cov_frac": 0.0,
        "asm_copy_n": 0,
        "flank_both_sides": False,
        "junction_reads": None,
        "rna_breadth": 0.9,
        "rna_depth_cpm": 100.0,
        "rna_sense_frac": 0.55,
        "rna_negative_strand": True,
        "srna_cpm": 500.0,
        "srna_breadth": 0.8,
        "coverage_gini": 0.3,
        "size_frac_sirna": 0.8,
        "size_frac_pirna": 0.05,
        "srna_sense_frac": 0.48,
        "u1_antisense_frac": 0.26,
        "rdrp_hit": "Zayed_55",
    }
    base.update(overrides)
    return base


def test_balanced_21nt_sirna_on_an_unintegrated_contig_is_a_replicating_virus():
    call = call_virus_state(_evidence())
    assert call.state == "replicating_exogenous_rna_virus"
    assert "no_genomic_reads" in call.open_questions


def test_genome_resident_pirna_candidate_is_not_called_an_eve_without_reads():
    call = call_virus_state(
        _evidence(
            asm_cov_frac=0.95,
            asm_copy_n=1,
            flank_both_sides=True,
            rna_breadth=0.05,
            rna_sense_frac=None,
            rna_negative_strand=False,
            srna_cpm=80.0,
            srna_breadth=0.4,
            coverage_gini=0.7,
            size_frac_sirna=0.05,
            size_frac_pirna=0.75,
            srna_sense_frac=0.2,
            u1_antisense_frac=0.7,
        )
    )
    assert call.state == "assembly_resident_integration_not_established"
    assert "no_genomic_reads" in call.open_questions
    assert "endogenous_viral_element" not in VIRUS_STATES


def test_expressed_with_negative_strand_but_no_srna_is_suppressed_not_absent():
    call = call_virus_state(
        _evidence(
            rna_breadth=0.95,
            rna_sense_frac=0.6,
            rna_negative_strand=True,
            srna_cpm=0.0,
            srna_breadth=0.0,
            coverage_gini=0.0,
            size_frac_sirna=0.0,
            size_frac_pirna=0.0,
            srna_sense_frac=0.0,
            u1_antisense_frac=0.0,
        )
    )
    assert call.state == "expressed_with_suppressed_rnai_response"
    assert any("suppressor" in reason or "suppressed" in reason for reason in call.basis)


def test_sense_only_coverage_without_structured_srna_is_replication_not_supported():
    call = call_virus_state(
        _evidence(
            rna_breadth=0.9,
            rna_sense_frac=0.99,
            rna_negative_strand=False,
            srna_cpm=0.0,
            srna_breadth=0.0,
            coverage_gini=0.0,
            size_frac_sirna=0.0,
            size_frac_pirna=0.0,
            srna_sense_frac=0.0,
            u1_antisense_frac=0.0,
        )
    )
    assert call.state == "expressed_replication_not_supported"


def test_homology_only_candidate_with_no_expression_and_no_srna():
    call = call_virus_state(
        _evidence(
            rna_breadth=0.02,
            rna_depth_cpm=0.0,
            rna_sense_frac=None,
            rna_negative_strand=False,
            srna_cpm=0.0,
            srna_breadth=0.0,
            coverage_gini=0.0,
            size_frac_sirna=0.0,
            size_frac_pirna=0.0,
            srna_sense_frac=0.0,
            u1_antisense_frac=0.0,
        )
    )
    assert call.state == "homology_only_no_expression_support"


def test_missing_rna_layer_is_not_read_as_low():
    call = call_virus_state(
        _evidence(rna_breadth=None, rna_depth_cpm=None, rna_sense_frac=None, rna_negative_strand=None)
    )
    assert call.state == "conflicting"
    assert "no_rnaseq_counterpart" in call.open_questions
    assert call.state != "expressed_replication_not_supported"
    assert call.conflicts


def test_unstranded_rnaseq_adds_an_open_question_not_a_state():
    call = call_virus_state(_evidence(rna_sense_frac=None, strandedness="unknown"))
    assert "strandedness_unknown" in call.open_questions


def test_a_dna_virus_candidate_does_not_get_the_rna_virus_logic():
    call = call_virus_state(
        _evidence(rdrp_hit="", annotation="major capsid protein", virus_type="dna")
    )
    assert call.state == "dna_virus_candidate"
    assert "dna_viruses_out_of_scope_v1" in call.open_questions


def test_junction_reads_present_still_does_not_reach_an_eve_state_in_v1():
    call = call_virus_state(
        _evidence(
            asm_cov_frac=0.95,
            flank_both_sides=True,
            junction_reads=12,
            rna_breadth=0.05,
            size_frac_sirna=0.05,
            size_frac_pirna=0.75,
            srna_sense_frac=0.2,
            u1_antisense_frac=0.7,
        )
    )
    assert call.state in VIRUS_STATES
    assert call.state != "replicating_exogenous_rna_virus"
    assert "no_genomic_reads" not in call.open_questions


def test_thresholds_are_overridable_and_change_the_call():
    evidence = _evidence(srna_sense_frac=0.75)
    assert call_virus_state(evidence).state != "replicating_exogenous_rna_virus"
    loose = VirusThresholds(sense_frac_balanced=(0.2, 0.8))
    assert call_virus_state(evidence, loose).state == "replicating_exogenous_rna_virus"


def test_every_state_name_is_declared():
    for evidence in (
        _evidence(),
        _evidence(rna_breadth=None),
        _evidence(rdrp_hit="", virus_type="dna"),
        _evidence(srna_cpm=0.0, rna_breadth=0.01, rna_depth_cpm=0.0, rna_negative_strand=False),
    ):
        assert call_virus_state(evidence).state in VIRUS_STATES


# --- the run ----------------------------------------------------------------


def _write_srna_table(path, rows):
    header = [
        "sample_id", "group", "sequence", "length", "mismatches",
        "contig", "strand", "start_1based", "end_1based", "CPM",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def test_run_writes_one_row_per_candidate_and_group(tmp_path):
    candidates = tmp_path / "c.fasta"
    candidates.write_text(">v1\n" + "ACGT" * 50 + "\n")
    table = tmp_path / "unique_sRNAs.tsv"
    _write_srna_table(
        table,
        [
            ["s1", "treated", "A" * 21, 21, 0, "v1", "+", 1, 21, 10.0],
            ["s2", "treated", "C" * 21, 21, 0, "v1", "-", 30, 50, 10.0],
            ["s3", "control", "G" * 21, 21, 0, "v1", "+", 60, 80, 1.0],
        ],
    )

    result = run_viral_sirna_identification(candidates, table, tmp_path / "out")

    rows = list(
        csv.DictReader(
            (tmp_path / "out" / "tables" / "viral_sirna_calls.tsv").read_text().splitlines(),
            delimiter="\t",
        )
    )
    assert {(r["candidate"], r["group"]) for r in rows} == {("v1", "treated"), ("v1", "control")}
    assert all(r["n_replicates"] != "" for r in rows)
    assert all(r["state"] in VIRUS_STATES for r in rows)
    assert result["call_counts"]


def test_run_marks_every_row_with_the_missing_rna_layer(tmp_path):
    candidates = tmp_path / "c.fasta"
    candidates.write_text(">v1\nACGTACGTACGTACGTACGTACGT\n")
    table = tmp_path / "unique_sRNAs.tsv"
    _write_srna_table(table, [["s1", "g1", "A" * 21, 21, 0, "v1", "+", 1, 21, 10.0]])

    run_viral_sirna_identification(candidates, table, tmp_path / "out")

    rows = list(
        csv.DictReader(
            (tmp_path / "out" / "tables" / "viral_sirna_calls.tsv").read_text().splitlines(),
            delimiter="\t",
        )
    )
    assert "no_rnaseq_counterpart" in rows[0]["open_questions"]
    assert rows[0]["rna_breadth"] == ""


def test_run_reports_a_candidate_with_no_small_rna_at_all(tmp_path):
    candidates = tmp_path / "c.fasta"
    candidates.write_text(">v1\nACGT\n>v2\nTTTT\n")
    table = tmp_path / "unique_sRNAs.tsv"
    _write_srna_table(table, [["s1", "g1", "A" * 21, 21, 0, "v1", "+", 1, 21, 10.0]])

    run_viral_sirna_identification(candidates, table, tmp_path / "out")

    rows = {
        r["candidate"]: r
        for r in csv.DictReader(
            (tmp_path / "out" / "tables" / "viral_sirna_calls.tsv").read_text().splitlines(),
            delimiter="\t",
        )
    }
    assert "v2" in rows
    assert float(rows["v2"]["srna_cpm"]) == 0.0


def test_a_pingpong_signature_with_balanced_strands_still_reaches_the_resident_state():
    # Ping-pong amplification makes sense piRNAs too, so a real ping-pong
    # signature is strand-balanced rather than antisense-biased. Requiring both
    # at once would leave this candidate unclassified.
    call = call_virus_state(
        _evidence(
            asm_cov_frac=0.95,
            asm_copy_n=1,
            flank_both_sides=True,
            rna_breadth=0.04,
            rna_negative_strand=False,
            rna_sense_frac=0.99,
            srna_cpm=90.0,
            size_frac_sirna=0.0,
            size_frac_pirna=1.0,
            srna_sense_frac=0.5,
            u1_antisense_frac=1.0,
            pingpong_z=69.0,
        )
    )
    assert call.state == "assembly_resident_integration_not_established"
    assert any("ping-pong" in reason for reason in call.basis)
