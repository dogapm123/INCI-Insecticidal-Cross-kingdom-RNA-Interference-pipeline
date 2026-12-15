"""Tests for the Viral and Transposon Defence class inside the app registry.

See docs/superpowers/specs/2026-12-15-viral-transposon-defence-design.md section 14.
"""

from __future__ import annotations

import pytest

import inci_main

DEFENCE_KEYS = ("viral-transcript-id", "transposon-id", "viral-sirna-id", "pirna-id")


def test_the_four_defence_modules_are_registered():
    keys = {module.key for module in inci_main.MODULES}
    assert set(DEFENCE_KEYS) <= keys


def test_the_defence_group_exists_and_holds_the_four_pages():
    groups = {group.title: group for group in inci_main.MODULE_GROUPS}
    assert "Viral and Transposon Defence" in groups
    assert groups["Viral and Transposon Defence"].keys == DEFENCE_KEYS


def test_every_module_group_key_resolves_to_a_module():
    keys = {module.key for module in inci_main.MODULES}
    for group in inci_main.MODULE_GROUPS:
        assert set(group.keys) <= keys, group.title


def test_every_module_input_resolves_to_an_input_spec():
    input_keys = {spec.key for spec in inci_main.INPUTS}
    for module in inci_main.MODULES:
        assert set(module.inputs) <= input_keys, module.key


def test_the_genome_input_is_registered():
    assert "genome" in {spec.key for spec in inci_main.INPUTS}


def test_every_defence_module_declares_outputs():
    by_key = {module.key: module for module in inci_main.MODULES}
    for key in DEFENCE_KEYS:
        assert by_key[key].outputs, key


def test_run_module_dispatches_every_defence_key():
    for key in DEFENCE_KEYS:
        with pytest.raises(Exception) as excinfo:
            inci_main.run_module(key, inci_main.default_state(), {})
        assert "does not have a runnable action" not in str(excinfo.value)


def test_tool_purposes_cover_the_defence_pages():
    for key in DEFENCE_KEYS:
        assert key in inci_main.TOOL_PURPOSES


def test_reference_data_specs_declare_a_version_and_consumer():
    assert inci_main.REFERENCE_DATA
    for spec in inci_main.REFERENCE_DATA:
        assert spec.version
        assert spec.used_by
        assert spec.key


def test_reference_data_status_reports_absence_without_raising(tmp_path, monkeypatch):
    monkeypatch.setenv("INCI_REFERENCE_DATA_DIR", str(tmp_path))
    spec = inci_main.REFERENCE_DATA[0]
    status = inci_main.reference_data_status(spec)
    assert status["installed"] is False
    assert status["path"]


def test_defence_external_tools_are_registered():
    keys = {tool.key for tool in inci_main.EXTERNAL_TOOLS}
    assert {"tesorter", "rdrpcatch", "palmscan", "diamond", "protrac", "spades"} <= keys


def test_tools_without_an_apple_silicon_build_are_flagged():
    by_key = {tool.key: tool for tool in inci_main.EXTERNAL_TOOLS}
    for key in ("repeatmasker", "palmscan"):
        assert "osx-arm64" in by_key[key].description or "Apple Silicon" in by_key[key].description


def test_each_defence_page_renders_without_the_not_available_notice():
    state = inci_main.default_state()
    for key in DEFENCE_KEYS:
        html = inci_main.render_module_content(inci_main.module_for_key(key), state)
        assert "not available yet" not in html.lower(), key
        assert "Run" in html, key


def test_the_run_endpoint_accepts_every_defence_key():
    # A page with a Run button whose key the server refuses is a dead button.
    assert set(DEFENCE_KEYS) <= inci_main.RUNNABLE_MODULE_KEYS


def test_every_runnable_key_is_dispatched_by_run_module():
    for key in inci_main.RUNNABLE_MODULE_KEYS:
        with pytest.raises(Exception) as excinfo:
            inci_main.run_module(key, inci_main.default_state(), {})
        assert "does not have a runnable action" not in str(excinfo.value), key


def test_the_defence_run_button_calls_a_function_that_exists():
    scripts = inci_main.render_scripts()
    assert "function runDefenceModule" in scripts
    state = inci_main.default_state()
    for key in DEFENCE_KEYS:
        html = inci_main.render_module_content(inci_main.module_for_key(key), state)
        assert "runDefenceModule(" in html, key


def test_each_defence_page_names_its_open_questions_in_the_page():
    state = inci_main.default_state()
    html = inci_main.render_module_content(inci_main.module_for_key("viral-sirna-id"), state)
    assert "genomic reads" in html.lower()


def test_the_runnable_set_still_holds_the_mirna_pages():
    # This set replaced an inline allow-list that the miRNA class had extended.
    # Dropping their keys would leave their Run buttons refused by the server.
    assert {"mirna-identification", "mirna-target-prediction", "mirna-expression"} <= (
        inci_main.RUNNABLE_MODULE_KEYS
    )
