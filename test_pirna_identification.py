"""Tests for piRNA identification and transposon silencing calls.

See docs/superpowers/specs/2026-12-15-viral-transposon-defence-design.md section 8.
"""

from __future__ import annotations

import csv
import json

import pytest

from pirna_identification import (
    TE_STATES,
    TeThresholds,
    call_te_state,
    parse_protrac_clusters,
    run_pirna_identification,
)


def _evidence(**overrides):
    base = {
        "srna_cpm": 300.0,
        "size_frac_sirna": 0.05,
        "size_frac_pirna": 0.8,
        "srna_sense_frac": 0.2,
        "u1_antisense_frac": 0.75,
        "a10_sense_frac": 0.5,
        "pingpong_z": 6.0,
        "rna_depth_cpm": 5.0,
    }
    base.update(overrides)
    return base


def _rows(path):
    return list(csv.DictReader(path.read_text().splitlines(), delimiter="\t"))


def test_pirna_signature_with_pingpong_is_silenced():
    call = call_te_state(_evidence(), residual=1.2)
    assert call.state == "pirna_silenced"
    assert any("ping-pong" in reason for reason in call.basis)


def test_sharp_21nt_balanced_without_biases_is_sirna_targeted():
    call = call_te_state(
        _evidence(
            srna_cpm=200.0,
            size_frac_sirna=0.85,
            size_frac_pirna=0.03,
            srna_sense_frac=0.5,
            u1_antisense_frac=0.24,
            a10_sense_frac=0.26,
            pingpong_z=0.4,
        ),
        residual=1.0,
    )
    assert call.state == "sirna_targeted"


def test_broad_sense_biased_srna_tracking_expression_is_degradation():
    call = call_te_state(
        _evidence(
            srna_cpm=50.0,
            size_frac_sirna=0.2,
            size_frac_pirna=0.2,
            srna_sense_frac=0.85,
            u1_antisense_frac=0.22,
            a10_sense_frac=0.25,
            pingpong_z=0.1,
            rna_depth_cpm=400.0,
        ),
        residual=0.0,
    )
    assert call.state == "expressed_degradation_fragments_only"
    assert any("expression" in reason for reason in call.basis)


def test_quiet_family_is_silent_and_says_nothing_about_being_intact():
    call = call_te_state(
        _evidence(
            srna_cpm=0.2,
            size_frac_sirna=0.0,
            size_frac_pirna=0.0,
            srna_sense_frac=0.0,
            u1_antisense_frac=0.0,
            a10_sense_frac=0.0,
            pingpong_z=0.0,
            rna_depth_cpm=0.1,
        ),
        residual=None,
    )
    assert call.state == "silent"
    assert any("intact" in reason for reason in call.basis)


def test_a_silenced_and_highly_expressed_family_is_called_as_both():
    call = call_te_state(_evidence(rna_depth_cpm=800.0), residual=1.5)
    assert call.state == "both_silenced_and_expressed"


def test_missing_residual_is_reported_not_treated_as_zero():
    call = call_te_state(_evidence(rna_depth_cpm=None), residual=None)
    assert call.state == "pirna_silenced"
    assert "insufficient_candidates_for_residual" in call.open_questions


def test_missing_rna_layer_adds_its_own_open_question():
    call = call_te_state(_evidence(rna_depth_cpm=None), residual=None)
    assert "no_rnaseq_counterpart" in call.open_questions


def test_a_residual_below_the_cutoff_blocks_the_silenced_call():
    # The piRNA signature is present but the small RNA is fully explained by the
    # family's own expression, so this is not evidence of silencing.
    call = call_te_state(_evidence(rna_depth_cpm=400.0), residual=-0.2)
    assert call.state != "pirna_silenced"


def test_no_state_name_claims_transposition():
    for state in TE_STATES:
        assert "transposition" not in state
        assert "active" not in state
        assert "mobile" not in state


def test_every_state_name_is_declared():
    for residual in (None, -1.0, 0.0, 3.0):
        assert call_te_state(_evidence(), residual=residual).state in TE_STATES


def test_thresholds_are_overridable():
    # Neither a ping-pong signature nor an antisense bias, so the piRNA branch is
    # out of reach until the strand threshold is loosened.
    evidence = _evidence(pingpong_z=1.5, srna_sense_frac=0.45)
    assert call_te_state(evidence, residual=1.2).state != "pirna_silenced"
    loose = TeThresholds(antisense_frac_biased=0.5)
    assert call_te_state(evidence, residual=1.2, thresholds=loose).state == "pirna_silenced"


def test_either_pingpong_or_an_antisense_bias_reaches_the_silenced_call():
    # Ping-pong amplification makes sense piRNAs too, so a real ping-pong
    # signature is strand-balanced. Primary piRNAs from a unistrand cluster are
    # antisense-biased without ping-pong. Both are the piRNA pathway.
    balanced_pingpong = _evidence(srna_sense_frac=0.5, pingpong_z=40.0)
    assert call_te_state(balanced_pingpong, residual=None).state == "pirna_silenced"

    antisense_no_pingpong = _evidence(srna_sense_frac=0.1, pingpong_z=0.2)
    assert call_te_state(antisense_no_pingpong, residual=1.2).state == "pirna_silenced"


def test_a_pingpong_signature_is_not_blocked_by_a_low_residual():
    # Passive degradation cannot produce a 10 nt overlap bias, so ping-pong
    # stands on its own even where the small RNA tracks expression.
    call = call_te_state(
        _evidence(srna_sense_frac=0.5, pingpong_z=40.0, rna_depth_cpm=50.0), residual=-0.2
    )
    assert call.state == "pirna_silenced"


def test_parse_protrac_clusters_reads_coordinates_and_architecture(tmp_path):
    path = tmp_path / "clusters.txt"
    path.write_text(
        "Cluster 1\tchr2L\t1000\t12000\n"
        "Coordinates: chr2L 1000-12000\n"
        "Cluster 2\tchr3R\t50000\t58000\n"
    )
    clusters = parse_protrac_clusters(path)
    assert clusters[0]["contig"] == "chr2L"
    assert clusters[0]["start"] == 1000
    assert clusters[0]["end"] == 12000
    assert clusters[0]["length"] == 11001
    assert len(clusters) == 2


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


def test_run_without_rna_table_reports_open_questions_on_every_row(tmp_path):
    consensus = tmp_path / "te.fasta"
    consensus.write_text(">fam1\n" + "ACGT" * 50 + "\n>fam2\n" + "TTGA" * 50 + "\n")
    table = tmp_path / "unique_sRNAs.tsv"
    _write_srna_table(
        table,
        [
            ["s1", "g1", "T" + "A" * 26, 27, 0, "fam1", "-", 1, 27, 100.0],
            ["s1", "g1", "A" * 21, 21, 0, "fam2", "+", 1, 21, 5.0],
        ],
    )

    run_pirna_identification(consensus, table, tmp_path / "out")

    rows = _rows(tmp_path / "out" / "tables" / "te_silencing_calls.tsv")
    assert rows
    assert all("no_rnaseq_counterpart" in r["open_questions"] for r in rows)
    assert all(r["residual"] == "" for r in rows)
    assert all(r["state"] in TE_STATES for r in rows)


def test_run_keys_every_row_on_family_and_group(tmp_path):
    consensus = tmp_path / "te.fasta"
    consensus.write_text(">fam1\n" + "ACGT" * 50 + "\n")
    table = tmp_path / "unique_sRNAs.tsv"
    _write_srna_table(
        table,
        [
            ["s1", "ovary", "T" + "A" * 26, 27, 0, "fam1", "-", 1, 27, 100.0],
            ["s2", "carcass", "A" * 21, 21, 0, "fam1", "+", 1, 21, 50.0],
        ],
    )

    run_pirna_identification(consensus, table, tmp_path / "out")

    rows = _rows(tmp_path / "out" / "tables" / "te_silencing_calls.tsv")
    assert {(r["family"], r["group"]) for r in rows} == {("fam1", "ovary"), ("fam1", "carcass")}


def test_run_writes_clusters_when_protrac_output_is_supplied(tmp_path):
    consensus = tmp_path / "te.fasta"
    consensus.write_text(">fam1\nACGTACGTACGT\n")
    table = tmp_path / "unique_sRNAs.tsv"
    _write_srna_table(table, [["s1", "g1", "A" * 21, 21, 0, "fam1", "+", 1, 21, 5.0]])
    clusters = tmp_path / "clusters.txt"
    clusters.write_text("Cluster 1\tchr2L\t1000\t12000\n")

    result = run_pirna_identification(consensus, table, tmp_path / "out", clusters=clusters)

    assert result["cluster_count"] == 1
    assert _rows(tmp_path / "out" / "tables" / "pirna_clusters.tsv")[0]["contig"] == "chr2L"


def test_run_manifest_records_the_thresholds_and_the_transposition_caveat(tmp_path):
    consensus = tmp_path / "te.fasta"
    consensus.write_text(">fam1\nACGT\n")
    table = tmp_path / "unique_sRNAs.tsv"
    _write_srna_table(table, [["s1", "g1", "A" * 21, 21, 0, "fam1", "+", 1, 21, 5.0]])

    run_pirna_identification(consensus, table, tmp_path / "out")

    manifest = json.loads((tmp_path / "out" / "run_manifest.json").read_text())
    assert manifest["thresholds"]["pingpong_z_significant"] == 3.0
    assert any("transpos" in note.lower() for note in manifest["notes"])
    assert manifest["multimapping_assignment"]


def test_run_joins_an_rna_table_and_computes_residuals(tmp_path):
    # At least MIN_CANDIDATES_FOR_RESIDUAL families, or the within-sample null is
    # reported as not measured.
    families = range(1, 15)
    consensus = tmp_path / "te.fasta"
    consensus.write_text("".join(f">fam{i}\n{'ACGT' * 50}\n" for i in families))
    table = tmp_path / "unique_sRNAs.tsv"
    _write_srna_table(
        table,
        [["s1", "g1", "A" * 21, 21, 0, f"fam{i}", "+", 1, 21, float(2 * i)] for i in families],
    )
    rna = tmp_path / "rna.tsv"
    rna.write_text(
        "family\trna_depth_cpm\trna_breadth\n"
        + "".join(f"fam{i}\t{10 * i}\t0.8\n" for i in families)
    )

    run_pirna_identification(consensus, table, tmp_path / "out", rna_table=rna)

    rows = _rows(tmp_path / "out" / "tables" / "te_silencing_calls.tsv")
    assert all(r["residual"] != "" for r in rows)
    assert all("no_rnaseq_counterpart" not in r["open_questions"] for r in rows)
