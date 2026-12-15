#!/usr/bin/env python3
"""Apply the Viral and Transposon Defence registry patch to inci_main.py.

Four threads edit inci_main.py in this working copy, so this patch is applied by
anchored insertion rather than by overwriting the file. It is idempotent: run it
twice and the second run reports that the patch is already present and changes
nothing. If any anchor is missing, nothing is written and the script says which
one, so a conflicting edit upstream fails loudly instead of silently.

The one non-additive change is the /run-module allow-list, which becomes the
module-level frozenset RUNNABLE_MODULE_KEYS. Every key from the inline literal
it replaces is carried across, the miRNA class's three included. A page whose
Run button the server refuses is a dead button, and the inline literal is where
that happens.

Usage:  python3 defence_registry_patch.py [path/to/inci_main.py]
"""

from __future__ import annotations

import ast
import re
import shutil
import sys
from pathlib import Path

BLOCKS = {'modules': '    ModuleSpec(\n        "viral-transcript-id",\n        "De Novo Viral Transcript Identification",\n        "Screen assembled contigs for RdRp profiles and measure how much of each sits in the assembly.",\n        ("rnaseq", "genome"),\n        (\n            OutputSpec("Viral candidate table", "tables/viral_candidates.tsv"),\n            OutputSpec("Viral candidate FASTA", "viral_candidates.fasta"),\n            OutputSpec("Run manifest", "run_manifest.json"),\n        ),\n    ),\n    ModuleSpec(\n        "transposon-id",\n        "Transposon Identification",\n        "Import a transposon consensus library and join its classification and genomic copy annotation.",\n        ("genome",),\n        (\n            OutputSpec("Transposon family table", "tables/te_families.tsv"),\n            OutputSpec("Consensus FASTA", "te_consensus.fasta"),\n            OutputSpec("Run manifest", "run_manifest.json"),\n        ),\n    ),\n    ModuleSpec(\n        "viral-sirna-id",\n        "Viral siRNA Identification",\n        "Call each viral candidate from its genome, RNA and small RNA evidence, one row per candidate per group.",\n        ("srnaseq", "transcriptome"),\n        (\n            OutputSpec("Viral siRNA calls", "tables/viral_sirna_calls.tsv"),\n            OutputSpec("Run manifest", "run_manifest.json"),\n        ),\n    ),\n    ModuleSpec(\n        "pirna-id",\n        "piRNA Identification",\n        "Call piRNA clusters and the silencing state of every transposon family against its own expression.",\n        ("srnaseq", "transcriptome"),\n        (\n            OutputSpec("Transposon silencing calls", "tables/te_silencing_calls.tsv"),\n            OutputSpec("piRNA clusters", "tables/pirna_clusters.tsv"),\n            OutputSpec("Run manifest", "run_manifest.json"),\n        ),\n    ),', 'group': '    ModuleGroup(\n        "Viral and Transposon Defence",\n        ("viral-transcript-id", "transposon-id", "viral-sirna-id", "pirna-id"),\n    ),\n', 'purposes': '    "viral-transcript-id": "Find viral transcripts in assembled contigs by RdRp profile search.",\n    "transposon-id": "Import and describe a transposon consensus library.",\n    "viral-sirna-id": "Call what the host is doing to each viral candidate.",\n    "pirna-id": "Call piRNA clusters and transposon silencing.",\n', 'tools_and_refs': '    # Viral and Transposon Defence. Every one of these is optional: a run records\n    # a skip reason in its manifest and continues when the executable is absent.\n    ExternalToolSpec("spades", "SPAdes (rnaviral)", ("spades.py", "rnaviralspades.py"), "spades", "spades", "Viral and Transposon Defence", "Assemble host-depleted reads into viral contigs with rnaviralSPAdes. Needs 32 to 64 GB of RAM on an insect library."),\n    ExternalToolSpec("rdrpcatch", "RdRpCATCH", ("rdrpcatch",), "rdrpcatch", "rdrpcatch", "Viral and Transposon Defence", "RNA-dependent RNA polymerase profile search over eight HMM sets. The balanced trio LucaProt, RVMT and Zayed is the default; NeoRdRp is excluded because it scored last of the eight on the tool\'s own benchmark. Needs its HMM database and MMseqs2."),\n    ExternalToolSpec("palmscan", "palmscan2", ("palmscan2", "palmscan"), "palmscan", "palmscan", "Viral and Transposon Defence", "Palmprint A-B-C motif confirmation for RdRp candidates the profile search already flagged. No osx-arm64 build exists, so Apple Silicon needs Rosetta with an osx-64 environment, a Linux host, or a container."),\n    ExternalToolSpec("diamond", "DIAMOND", ("diamond",), "diamond", "diamond", "Viral and Transposon Defence", "Protein-level annotation of flagged contigs against RVDB-prot. Annotation, not calling."),\n    ExternalToolSpec("tesorter", "TEsorter", ("TEsorter",), "tesorter", "tesorter", "Viral and Transposon Defence", "Transposon family classification by conserved protein domain. Use the rexdb-metazoa database; its primary database is built for plant LTR retrotransposons, so labels outside LTR elements are provisional for an insect."),\n    ExternalToolSpec("repeatmasker", "RepeatMasker", ("RepeatMasker",), "repeatmasker", "repeatmasker", "Viral and Transposon Defence", "Genomic copy annotation against a consensus library. Use Dfam, which is open; RepBase needs a paid subscription and forbids redistribution. No osx-arm64 build exists, so Apple Silicon needs Rosetta with an osx-64 environment, a Linux host, or a container."),\n    ExternalToolSpec("protrac", "proTRAC", ("proTRAC_2.4.2.pl", "proTRAC"), "protrac", "protrac", "Viral and Transposon Defence", "De novo piRNA cluster prediction from genome-mapped small RNA. Perl, so it runs on any platform."),\n)\n\n\n@dataclass(frozen=True)\nclass ReferenceDataSpec:\n    """A downloadable reference database a module needs but conda does not carry.\n\n    ``ExternalToolSpec`` covers executables only. The defence class also needs\n    roughly 10 to 20 GB of reference data, which has to be versioned, verified\n    and placed somewhere outside the project directory, and which may have to be\n    imported by hand on a compute host with no outbound network.\n    """\n\n    key: str\n    title: str\n    version: str\n    url: str\n    sha256: str\n    used_by: str\n    description: str\n    # The file or directory whose presence under the reference root means the\n    # database is installed.\n    marker: str = ""\n\n\nREFERENCE_DATA: tuple[ReferenceDataSpec, ...] = (\n    ReferenceDataSpec(\n        "dfam",\n        "Dfam curated repeat library",\n        "3.9",\n        "https://www.dfam.org/releases/Dfam_3.9/families/FamDB/",\n        "",  # Dfam publishes per-partition checksums rather than one for the set.\n        "Transposon Identification",\n        "Open repeat library for RepeatMasker. Use this rather than RepBase, which needs a paid subscription and forbids redistribution.",\n        "famdb",\n    ),\n    ReferenceDataSpec(\n        "rdrp-hmm",\n        "RdRpCATCH HMM database",\n        "1.0",\n        "https://zenodo.org/records/rdrpcatch",\n        "",  # Fetched and verified by the tool\'s own download step.\n        "De Novo Viral Transcript Identification",\n        "The eight integrated RdRp profile HMM sets plus RefSeq Riboviria for provisional taxonomy. Several GB.",\n        "rdrpcatch_db",\n    ),\n    ReferenceDataSpec(\n        "rvdb-prot",\n        "RVDB protein database",\n        "29.0",\n        "https://rvdb-prot.pasteur.fr/",\n        "",  # Upstream publishes no checksum for the protein release.\n        "De Novo Viral Transcript Identification",\n        "Reference Viral DataBase, protein version, for DIAMOND annotation. The licence permits use, derivatives and redistribution with attribution and flow-down of the disclaimers, but the providers may stop updating or hosting it, so keep the downloaded version.",\n        "rvdb-prot.dmnd",\n    ),\n)\n\n\n# Module keys the /run-module endpoint will start. A key missing here renders a\n# page with a Run button that the server then refuses, so the defence tests\n# assert that every key this app dispatches is also listed.\nRUNNABLE_MODULE_KEYS: frozenset[str] = frozenset(\n    {\n        "dsrna-identification",\n        "dsrna-plotter",\n        "dsrna-enhancement",\n        "fasta-deduplication",\n        "dsrna-orthology",\n        "dsrna-phylogeny",\n        "targeting-cophylogeny",\n        "dsrip-dsrna-optimization",\n        "dsrip-off-target",\n        "dsrip-primer-designer",\n        # Owned by the miRNA class; listed here because this set is now the one\n        # the /run-module endpoint checks.\n        "mirna-identification",\n        "mirna-target-prediction",\n        "mirna-expression",\n        "viral-transcript-id",\n        "transposon-id",\n        "viral-sirna-id",\n        "pirna-id",\n    }\n)\n\n\ndef reference_data_root() -> Path:\n    """Where reference databases live. Outside the project directory by default."""\n    configured = os.environ.get("INCI_REFERENCE_DATA_DIR", "").strip()\n    if configured:\n        return Path(configured).expanduser()\n    return Path.home() / ".inci" / "reference_data"\n\n\ndef reference_data_status(spec: ReferenceDataSpec) -> dict[str, Any]:\n    """Whether a reference database is present, without raising if it is not."""\n    path = reference_data_root() / spec.key\n    marker = path / spec.marker if spec.marker else path\n    return {\n        "key": spec.key,\n        "title": spec.title,\n        "version": spec.version,\n        "path": str(path),\n        "installed": marker.exists(),\n        "used_by": spec.used_by,\n    }', 'dispatch': '    if module_key == "viral-transcript-id":\n        return run_viral_transcript_id(state, params, job_id)\n    if module_key == "transposon-id":\n        return run_transposon_id(state, params, job_id)\n    if module_key == "viral-sirna-id":\n        return run_viral_sirna_id(state, params, job_id)\n    if module_key == "pirna-id":\n        return run_pirna_id(state, params, job_id)\n', 'wrappers': '# --- Viral and Transposon Defence -------------------------------------------\n#\n# Each wrapper imports its standalone module locally, the way\n# run_dsrna_enhancement imports dsrna_sirna_enhancement, so that a missing\n# optional dependency costs only its own page.\n\n\ndef defence_param_path(params: dict[str, Any] | None, key: str) -> Path | None:\n    value = str((params or {}).get(key, "")).strip()\n    return Path(value).expanduser() if value else None\n\n\ndef defence_required_path(params: dict[str, Any] | None, key: str, label: str) -> Path:\n    path = defence_param_path(params, key)\n    if path is None:\n        raise ValueError(f"{label} is required. Choose a file before running.")\n    if not path.exists():\n        raise ValueError(f"{label} was not found at {path}.")\n    return path\n\n\ndef run_viral_transcript_id(\n    state: dict[str, Any],\n    params: dict[str, Any] | None = None,\n    job_id: str | None = None,\n) -> dict[str, Any]:\n    import viral_transcript_identification as viral\n\n    outdir = prepare_tool_output_dir("viral-transcript-id", state)\n    return viral.run_viral_transcript_identification(\n        defence_required_path(params, "contigs", "The assembled contig FASTA"),\n        outdir,\n        assembly_hits=defence_param_path(params, "assembly_hits"),\n        rdrp_hits=defence_param_path(params, "rdrp_hits"),\n        palmscan_hits=defence_param_path(params, "palmscan_hits"),\n        annotations=defence_param_path(params, "annotations"),\n        rna_coverage=defence_param_path(params, "rna_coverage"),\n        genomic_reads=defence_param_path(params, "genomic_reads"),\n        max_evalue=float((params or {}).get("max_evalue") or viral.DEFAULT_MAX_EVALUE),\n        min_identity=float((params or {}).get("min_identity") or viral.DEFAULT_MIN_IDENTITY),\n        job_log=lambda message: append_job_log(job_id, message),\n    )\n\n\ndef run_transposon_id(\n    state: dict[str, Any],\n    params: dict[str, Any] | None = None,\n    job_id: str | None = None,\n) -> dict[str, Any]:\n    import transposon_identification as transposon\n\n    outdir = prepare_tool_output_dir("transposon-id", state)\n    return transposon.run_transposon_identification(\n        defence_required_path(params, "consensus", "The transposon consensus FASTA"),\n        outdir,\n        genome=defence_param_path(params, "genome"),\n        classification=defence_param_path(params, "classification"),\n        copy_annotation=defence_param_path(params, "copy_annotation"),\n        job_log=lambda message: append_job_log(job_id, message),\n    )\n\n\ndef run_viral_sirna_id(\n    state: dict[str, Any],\n    params: dict[str, Any] | None = None,\n    job_id: str | None = None,\n) -> dict[str, Any]:\n    import viral_sirna_identification as viral_sirna\n\n    outdir = prepare_tool_output_dir("viral-sirna-id", state)\n    return viral_sirna.run_viral_sirna_identification(\n        defence_required_path(params, "candidates", "The viral candidate FASTA"),\n        defence_required_path(params, "srna_table", "The unique sRNA table"),\n        outdir,\n        genome_layer=defence_param_path(params, "genome_layer"),\n        fixed_size_windows=bool((params or {}).get("fixed_size_windows")),\n        job_log=lambda message: append_job_log(job_id, message),\n    )\n\n\ndef run_pirna_id(\n    state: dict[str, Any],\n    params: dict[str, Any] | None = None,\n    job_id: str | None = None,\n) -> dict[str, Any]:\n    import pirna_identification as pirna\n\n    outdir = prepare_tool_output_dir("pirna-id", state)\n    return pirna.run_pirna_identification(\n        defence_required_path(params, "consensus", "The transposon consensus FASTA"),\n        defence_required_path(params, "srna_table", "The unique sRNA table"),\n        outdir,\n        rna_table=defence_param_path(params, "rna_table"),\n        clusters=defence_param_path(params, "clusters"),\n        fixed_size_windows=bool((params or {}).get("fixed_size_windows")),\n        job_log=lambda message: append_job_log(job_id, message),\n    )\n\n\n# Per page: the file inputs it takes, and the caveats the page states on itself.\nDEFENCE_PAGE_FIELDS: dict[str, tuple[tuple[str, str, bool], ...]] = {\n    "viral-transcript-id": (\n        ("contigs", "Assembled contigs FASTA", True),\n        ("assembly_hits", "Assembly search hits (BLAST outfmt 6)", False),\n        ("rdrp_hits", "RdRpCATCH hits (TSV)", False),\n        ("palmscan_hits", "palmscan2 hits (TSV)", False),\n        ("annotations", "DIAMOND annotations (outfmt 6)", False),\n        ("rna_coverage", "Per-contig RNA-seq coverage (TSV)", False),\n        ("genomic_reads", "Genomic reads, for the integration test", False),\n    ),\n    "transposon-id": (\n        ("consensus", "Transposon consensus FASTA", True),\n        ("genome", "Genome assembly", False),\n        ("classification", "TEsorter classification (.cls.tsv)", False),\n        ("copy_annotation", "RepeatMasker annotation (.out)", False),\n    ),\n    "viral-sirna-id": (\n        ("candidates", "Viral candidate FASTA", True),\n        ("srna_table", "Unique sRNA table (unique_sRNAs.tsv)", True),\n        ("genome_layer", "Viral candidate table (viral_candidates.tsv)", False),\n    ),\n    "pirna-id": (\n        ("consensus", "Transposon consensus FASTA", True),\n        ("srna_table", "Unique sRNA table (unique_sRNAs.tsv)", True),\n        ("rna_table", "Per-family RNA-seq quantification (TSV)", False),\n        ("clusters", "proTRAC cluster output", False),\n    ),\n}\n\nDEFENCE_PAGE_CAVEATS: dict[str, tuple[str, ...]] = {\n    "viral-transcript-id": (\n        "Assembly coverage measures presence in the assembly file, not integration. "\n        "An assembly built from infected individuals contains the virus as its own contig.",\n        "Integration needs genomic reads spanning a junction into unique host sequence. "\n        "Without them the integration fields are reported as not measured.",\n        "Supply the per-contig RNA-seq coverage table. The viral siRNA page needs the RNA "\n        "layer, and without it every candidate is reported as conflicting rather than called.",\n    ),\n    "transposon-id": (\n        "This page imports a consensus library and does not build one. A RepeatModeler2 "\n        "or Earl Grey run takes days and would not survive an app restart.",\n        "TEsorter labels outside LTR elements are provisional for an insect.",\n    ),\n    "viral-sirna-id": (\n        "There is no endogenous viral element call. Without genomic reads a genome-resident "\n        "candidate is reported as assembly-resident, integration not established.",\n        "Absence of a 21 nt siRNA response is not evidence against replication: a viral "\n        "suppressor of RNAi produces the same pattern, which gets its own state.",\n        "Libraries from different tissues must not be pooled; every row is one candidate "\n        "in one group.",\n    ),\n    "pirna-id": (\n        "The silencing call rests on each family\'s small RNA abundance exceeding what its own "\n        "expression predicts. Degradation fragments scale with transcript abundance and "\n        "silencing products do not.",\n        "No output asserts transpositional activity. These three inputs cannot establish it.",\n        "The silent state says nothing about whether a family is intact.",\n    ),\n}\n\n\ndef render_defence_controls(\n    module: ModuleSpec,\n    state: dict[str, Any],\n    output_dir: Path,\n) -> str:\n    """One renderer for all four defence pages: file inputs, caveats, run button."""\n    fields = DEFENCE_PAGE_FIELDS.get(module.key, ())\n    rows = "".join(\n        f"""\n        <label class="field">\n            <span>{esc(label)}{\'\' if required else \' <span class="muted">(optional)</span>\'}</span>\n            <input type="text" id="defence-{esc(module.key)}-{esc(key)}"\n                   data-defence-field="{esc(key)}" placeholder="Path to file" />\n        </label>\n        """\n        for key, label, required in fields\n    )\n    caveats = "".join(\n        f"<li>{esc(caveat)}</li>" for caveat in DEFENCE_PAGE_CAVEATS.get(module.key, ())\n    )\n    databases = "".join(\n        f"<li>{esc(status[\'title\'])} {esc(status[\'version\'])}: "\n        f"{\'installed\' if status[\'installed\'] else \'not installed\'} at "\n        f"<code>{esc(status[\'path\'])}</code></li>"\n        for status in (\n            reference_data_status(spec)\n            for spec in REFERENCE_DATA\n            if spec.used_by == module.title\n        )\n    )\n    return f"""\n        <section class="panel">\n            <div class="panel-heading">\n                <div>\n                    <h3>{esc(module.title)}</h3>\n                    <p class="muted">{esc(module.subtitle)}</p>\n                </div>\n            </div>\n            <div class="field-grid">{rows}</div>\n            {render_analysis_action(module.key, f"runDefenceModule(\'{module.key}\')", f\'Run {esc(module.title)}\')}\n        </section>\n        <section class="panel">\n            <h3>What this page does and does not establish</h3>\n            <ul class="muted">{caveats}</ul>\n            {f\'<h3>Reference data</h3><ul class="muted">{databases}</ul>\' if databases else \'\'}\n        </section>\n    """', 'render_hook': '\n    if module.key in DEFENCE_PAGE_FIELDS:\n        return f"""\n        <section class="hero">\n            <div>\n                <h2>{esc(module.title)}</h2>\n                <p class="muted">{esc(module.subtitle)}</p>\n            </div>\n            <div class="button-row top-actions">\n                <a class="button-link" href="/reveal?path={url_for(output_dir)}">Open Output Folder</a>\n            </div>\n        </section>\n        <div class="notice" id="status">Ready. Review the inputs before starting.</div>\n        {render_module_dataset_selectors(state, module.key)}\n        {render_defence_controls(module, state, output_dir)}\n    """\n', 'js': '        async function runDefenceModule(moduleKey) {\n            const params = {};\n            document\n                .querySelectorAll(\'[id^="defence-\' + moduleKey + \'-"]\')\n                .forEach((input) => {\n                    const field = input.getAttribute(\'data-defence-field\');\n                    const value = (input.value || \'\').trim();\n                    if (field && value) params[field] = value;\n                });\n            setStatus(\'Running \' + moduleKey + \'...\');\n            const data = await requestToolRun(\'/run-module\', {module_key: moduleKey, params: params}, \'Run failed.\');\n            if (!data) return;\n            setStatus(data.message || \'Run finished.\', \'success\');\n            if (data.job_id) {\n                pollPipelineJob(data.job_id, true);\n                return;\n            }\n            if (data.warnings && data.warnings.length) {\n                data.warnings.forEach((warning) => writeTerminal(warning, \'warn\'));\n            }\n            window.setTimeout(refreshCompletedRun, 250);\n        }\n\n'}


def fail(message: str) -> None:
    print(f"ABORTED, nothing written: {message}", file=sys.stderr)
    raise SystemExit(1)


def main(argv: list[str]) -> int:
    path = Path(argv[1] if len(argv) > 1 else "inci_main.py")
    if not path.exists():
        fail(f"{path} does not exist")
    original = path.read_text(encoding="utf-8")
    text = original

    if "viral-transcript-id" in text and "RUNNABLE_MODULE_KEYS" in text:
        print("Patch already present. Nothing to do.")
        return 0

    # 1. The four ModuleSpec entries, appended to MODULES.
    anchor = "\n)\n\n\nMODULE_GROUPS: tuple[ModuleGroup, ...] = ("
    if anchor not in text:
        fail("could not find the end of MODULES before MODULE_GROUPS")
    text = text.replace(anchor, "\n" + BLOCKS["modules"] + anchor, 1)

    # 2. The module group, appended to MODULE_GROUPS.
    anchor = "\n)\n\n\nTOOL_PURPOSES: dict[str, str] = {"
    if anchor not in text:
        fail("could not find the end of MODULE_GROUPS before TOOL_PURPOSES")
    text = text.replace(anchor, "\n" + BLOCKS["group"].rstrip("\n") + anchor, 1)

    # 3. The tool purposes.
    match = re.search(r"\nTOOL_PURPOSES: dict\[str, str\] = \{.*?\n\}\n", text, re.S)
    if not match:
        fail("could not find the TOOL_PURPOSES mapping")
    purposes = match.group(0)
    text = text.replace(
        purposes, purposes[: purposes.rindex("}")] + BLOCKS["purposes"] + "}\n", 1
    )

    # 4. External tools, ReferenceDataSpec, RUNNABLE_MODULE_KEYS and the helpers,
    #    inserted at the end of EXTERNAL_TOOLS.
    match = re.search(r"\nEXTERNAL_TOOLS: tuple\[ExternalToolSpec, \.\.\.\] = \(.*?\n\)\n", text, re.S)
    if not match:
        fail("could not find the EXTERNAL_TOOLS tuple")
    tools = match.group(0)
    text = text.replace(tools, tools[: tools.rindex("\n)\n")] + "\n" + BLOCKS["tools_and_refs"], 1)

    # 5. The run_module dispatch branches and the four wrappers.
    anchor = '    raise ValueError("This pipeline section does not have a runnable action yet.")'
    if text.count(anchor) != 1:
        fail(f"expected exactly one run_module fallback, found {text.count(anchor)}")
    text = text.replace(
        anchor,
        BLOCKS["dispatch"] + anchor + "\n\n\n" + BLOCKS["wrappers"],
        1,
    )

    # 6. The page renderer, hooked into render_module_content.
    start = text.find("def render_module_content(")
    if start < 0:
        fail("could not find render_module_content")
    anchor = "    output_dir = tool_output_root(module.key, state)"
    at = text.find(anchor, start)
    if at < 0:
        fail("could not find the output_dir line inside render_module_content")
    text = text[: at + len(anchor)] + BLOCKS["render_hook"] + text[at + len(anchor) :]

    # 7. The browser-side run function.
    anchor = "        function syncTrimMode() {"
    if anchor not in text:
        fail("could not find the syncTrimMode script anchor")
    text = text.replace(anchor, BLOCKS["js"] + anchor, 1)

    # 8. The /run-module allow-list becomes the frozenset, carrying every key over.
    match = re.search(r"if module_key not in \{('[^}]*')\}:", text)
    if not match:
        fail("could not find the /run-module allow-list")
    existing = set(re.findall(r"'([^']+)'", match.group(1)))
    mine = {"viral-transcript-id", "transposon-id", "viral-sirna-id", "pirna-id"}
    missing = existing - mine
    frozen = re.search(r"RUNNABLE_MODULE_KEYS: frozenset\[str\] = frozenset\(\s*\{(.*?)\}\s*\)", text, re.S)
    if not frozen:
        fail("RUNNABLE_MODULE_KEYS was not inserted")
    carried = set(re.findall(r'"([^"]+)"', frozen.group(1)))
    dropped = missing - carried
    if dropped:
        # Carry across any key the inline literal had that the frozenset lacks,
        # so another thread's pages cannot be silently disabled by this patch.
        addition = "".join(f'        "{key}",\n' for key in sorted(dropped))
        text = text.replace(frozen.group(0), frozen.group(0).replace("    }\n)", addition + "    }\n)"), 1)
        print(f"carried {len(dropped)} key(s) across from the inline allow-list: {sorted(dropped)}")
    # Replace by value, not by the offsets of `match`: inserting the carried keys
    # above shifted every offset after it, and slicing on the stale ones split a
    # string literal. The ast.parse guard below caught that; keep both.
    text = text.replace(match.group(0), "if module_key not in RUNNABLE_MODULE_KEYS:", 1)

    try:
        ast.parse(text)
    except SyntaxError as exc:
        fail(f"the patched file does not parse: {exc}")

    backup = path.with_suffix(path.suffix + ".pre-defence.bak")
    shutil.copy2(path, backup)
    path.write_text(text, encoding="utf-8")
    print(f"Patched {path} ({len(original)} -> {len(text)} bytes). Backup at {backup}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
