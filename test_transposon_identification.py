"""Tests for transposon identification by library import.

See docs/superpowers/specs/2026-12-15-viral-transposon-defence-design.md section 6.
"""

from __future__ import annotations

import csv
import json

import pytest

from transposon_identification import (
    parse_repeatmasker_out,
    parse_tesorter_classification,
    run_transposon_identification,
)


def _rows(path):
    return list(csv.DictReader(path.read_text().splitlines(), delimiter="\t"))


def test_parse_tesorter_classification_reads_the_cls_tsv(tmp_path):
    path = tmp_path / "x.cls.tsv"
    path.write_text(
        "#TE\tOrder\tSuperfamily\tClade\tComplete\tDomains\n"
        "Gypsy-1_i\tLTR\tGypsy\tAthila\tyes\tGAG|PROT|RT|RH|INT\n"
        "hAT-3_dm\tTIR\thAT\tnone\tno\tTransposase\n"
    )
    assert parse_tesorter_classification(path) == {
        "Gypsy-1_i": "LTR/Gypsy/Athila",
        "hAT-3_dm": "TIR/hAT",
    }


def test_parse_tesorter_drops_unknown_fields_case_insensitively(tmp_path):
    path = tmp_path / "x.cls.tsv"
    path.write_text(
        "#TE\tOrder\tSuperfamily\tClade\n"
        "a\tLINE\tUnknown\tNONE\n"
    )
    assert parse_tesorter_classification(path) == {"a": "LINE"}


def test_parse_repeatmasker_out_counts_copies_and_bases(tmp_path):
    path = tmp_path / "g.fa.out"
    path.write_text(
        "   SW   perc perc perc  query   position in query    matching repeat\n"
        "score   div. del. ins.  sequence  begin  end  (left)  repeat  class/family\n"
        "\n"
        " 1200   5.0  0.0  0.0  chr1     100   600 (900)  + Gypsy-1_i LTR/Gypsy  1 501 (0) 1\n"
        " 1100   6.0  0.0  0.0  chr1    2000  2400 (100) C Gypsy-1_i LTR/Gypsy  (0) 401 1 2\n"
        "  300   9.0  0.0  0.0  chr2      10    60 (40)  + hAT-3_dm TIR/hAT  1 51 (0) 3\n"
    )
    assert parse_repeatmasker_out(path) == {"Gypsy-1_i": (2, 902), "hAT-3_dm": (1, 51)}


def test_parse_repeatmasker_out_ignores_malformed_lines(tmp_path):
    path = tmp_path / "g.fa.out"
    path.write_text(
        "   SW   perc\n"
        "score   div.\n"
        "\n"
        " 1200   5.0  0.0  0.0  chr1     100   600 (900)  + Gypsy-1_i LTR/Gypsy  1 501 (0) 1\n"
        " not a data line at all\n"
    )
    assert parse_repeatmasker_out(path) == {"Gypsy-1_i": (1, 501)}


def test_run_imports_a_library_and_records_skipped_tools(tmp_path):
    consensus = tmp_path / "lib.fasta"
    consensus.write_text(">Gypsy-1_i\nACGTACGTAC\n>hAT-3_dm\nTTTTGGGGCC\n")

    result = run_transposon_identification(consensus, tmp_path / "out")

    manifest = json.loads((tmp_path / "out" / "run_manifest.json").read_text())
    assert result["family_count"] == 2
    assert "tesorter" in manifest["skipped_tools"]

    rows = _rows(tmp_path / "out" / "tables" / "te_families.tsv")
    assert [r["family"] for r in rows] == ["Gypsy-1_i", "hAT-3_dm"]
    assert rows[0]["classification"] == ""
    assert rows[0]["copy_count"] == ""
    assert rows[0]["consensus_length"] == "10"


def test_run_copies_the_consensus_so_later_pages_have_one_input(tmp_path):
    consensus = tmp_path / "lib.fasta"
    consensus.write_text(">a\nACGT\n")
    run_transposon_identification(consensus, tmp_path / "out")
    assert (tmp_path / "out" / "te_consensus.fasta").read_text().startswith(">a")


def test_run_joins_supplied_classification_and_copy_tables(tmp_path):
    consensus = tmp_path / "lib.fasta"
    consensus.write_text(">Gypsy-1_i\nACGTACGTAC\n>hAT-3_dm\nTTTTGGGGCC\n")
    cls = tmp_path / "x.cls.tsv"
    cls.write_text("#TE\tOrder\tSuperfamily\nGypsy-1_i\tLTR\tGypsy\n")
    rmout = tmp_path / "g.fa.out"
    rmout.write_text(
        "   SW\nscore\n\n"
        " 1200   5.0  0.0  0.0  chr1     100   600 (900)  + Gypsy-1_i LTR/Gypsy  1 501 (0) 1\n"
    )

    run_transposon_identification(
        consensus, tmp_path / "out", classification=cls, copy_annotation=rmout
    )

    rows = {r["family"]: r for r in _rows(tmp_path / "out" / "tables" / "te_families.tsv")}
    assert rows["Gypsy-1_i"]["classification"] == "LTR/Gypsy"
    assert rows["Gypsy-1_i"]["copy_count"] == "1"
    assert rows["Gypsy-1_i"]["genome_bp"] == "501"
    # A family absent from both tables keeps empty strings, not zeros.
    assert rows["hAT-3_dm"]["classification"] == ""
    assert rows["hAT-3_dm"]["copy_count"] == ""


def test_run_rejects_an_empty_library_with_a_clear_message(tmp_path):
    consensus = tmp_path / "lib.fasta"
    consensus.write_text("")
    with pytest.raises(ValueError, match="no sequences"):
        run_transposon_identification(consensus, tmp_path / "out")


def test_run_manifest_records_that_no_library_was_built(tmp_path):
    consensus = tmp_path / "lib.fasta"
    consensus.write_text(">a\nACGT\n")
    run_transposon_identification(consensus, tmp_path / "out")
    manifest = json.loads((tmp_path / "out" / "run_manifest.json").read_text())
    assert manifest["library_source"] == "imported"
    assert "de_novo_library_construction" in manifest["open_questions"]
