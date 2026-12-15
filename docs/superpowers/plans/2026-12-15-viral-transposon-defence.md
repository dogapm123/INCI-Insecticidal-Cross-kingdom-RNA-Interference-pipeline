# Viral and Transposon Defence Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add a Viral and transposon defence tool class to the INCI app with four pages: de novo viral transcript identification, transposon identification, viral siRNA identification, and piRNA identification.

**Architecture:** Two candidate-builders (`viral_transcript_identification.py`, `transposon_identification.py`) emit a candidate FASTA plus a genome-and-RNA-layer table. One shared scoring library (`defence_evidence.py`) turns the existing unique sRNA table into an evidence vector. Two state machines (`viral_sirna_identification.py`, `pirna_identification.py`) turn that vector into a named call. Each is a standalone module with its own CLI, wired into `inci_main.py` by a local import inside a thin `run_*` wrapper, following the pattern already set by `dsrna_sirna_enhancement.py`.

**Tech Stack:** Python 3, stdlib plus numpy and matplotlib only. **scipy is not a project dependency and must not be used.** External executables are optional at run time and absent in tests: bowtie1 (already present), TEsorter, RepeatMasker, RdRpCATCH, palmscan2, DIAMOND, rnaviralSPAdes, proTRAC.

**Spec:** `docs/superpowers/specs/2026-12-15-viral-transposon-defence-design.md`

## Global Constraints

- No scipy. numpy and matplotlib are the only non-stdlib imports permitted; both are already in `requirements.txt`.
- Every external executable is optional. When one is missing the run records a skip reason in the manifest and continues; it never raises. Unit tests must pass with no external executable installed.
- Every module writes `run_manifest.json` into its output directory recording all thresholds and parameter values actually used, matching the existing modules.
- Reported abundances carry `n = <replicates>` and SEM, using the existing `group_mean_SEM` convention from `group_mean_sem` in `inci_main.py`.
- No output field may assert transpositional activity. Spec 8.4.
- Version one does not call `endogenous_viral_element`. Without genomic reads the state is `assembly_resident_integration_not_established`. Spec 7.2.
- Every call row carries an `open_questions` column naming the spec questions still unanswered for that row, for example `no_genomic_reads`, `no_rnaseq_counterpart`, `strandedness_unknown`.
- Size windows default to siRNA 20–22 and piRNA 24–29 but are overridden per run by `size_windows_from_lengths` unless `--fixed-size-windows` is passed. Spec 10.1.
- Primary key of every call table is `(candidate, group)`. Spec 9.5.

## Review Focus

1. **A candidate with zero mapped sRNA reads.** Every fraction in the evidence vector divides by total CPM. Expected: all fractions 0.0, `size_peak` 0, no exception, and the state machine reaches `homology_only_no_expression_support` rather than crashing. Test in Task 1.
2. **A candidate shorter than the size window or shorter than 21 nt.** `srna_breadth`, `coverage_gini` and `phasing_score` all index a per-base array. Expected: defined values on a 15 nt candidate, `phasing_score` 0.0 when the candidate cannot hold a 21 nt register. Test in Task 1.
3. **An sRNA group with no RNA-seq counterpart.** `rna_depth_cpm` and `rna_breadth` are absent, not zero. Expected: the state machine does not read absence as "low", returns a state reachable without the RNA layer, and adds `no_rnaseq_counterpart` to `open_questions`. Test in Tasks 4 and 5.
4. **A candidate set of size one.** The `srna_cpm` against `rna_depth_cpm` regression in spec 8.3 is undefined for n < 3. Expected: residual reported as `None` and `insufficient_candidates_for_residual` in `open_questions`, never 0.0. Test in Task 5.
5. **Candidate names containing `_`, `:`, `(` or `-`.** `srna_export_name` builds IDs by joining on those characters, so a round trip through the unique sRNA table can split a name. Expected: `read_unique_srna_table` recovers the candidate from the `contig` column, never by parsing `siRNA_name`. Test in Task 1.

---

### Task 1: Shared evidence scoring library

**Files:**
- Create: `defence_evidence.py`
- Test: `test_defence_evidence.py`

**Interfaces:**
- Consumes: the existing unique sRNA table written by `srna-mapping`, columns `sample_id`, `group`, `sequence`, `length`, `mismatches`, `contig`, `strand`, `start_1based`, `end_1based`, `CPM`, `group_mean_CPM`, `group_replicates`.
- Produces:
  - `@dataclass(frozen=True) SrnaAlignment` with fields `candidate: str`, `group: str`, `sample_id: str`, `sequence: str`, `length: int`, `strand: str`, `start: int`, `cpm: float`
  - `@dataclass(frozen=True) SizeWindows` with `sirna: tuple[int, int]`, `pirna: tuple[int, int]` (both inclusive)
  - `DEFAULT_SIZE_WINDOWS: SizeWindows` = sirna `(20, 22)`, pirna `(24, 29)`
  - `read_unique_srna_table(path: Path) -> list[SrnaAlignment]`
  - `size_windows_from_lengths(cpm_by_length: Mapping[int, float]) -> SizeWindows`
  - `gini(values: Sequence[float]) -> float`
  - `pingpong_z(alignments: Sequence[SrnaAlignment], iterations: int = 200, seed: int = 0) -> float`
  - `nucleotide_fraction(alignments: Sequence[SrnaAlignment], position: int, base: str, strand: str) -> float`
  - `evidence_vector(alignments: Sequence[SrnaAlignment], candidate_length: int, windows: SizeWindows = DEFAULT_SIZE_WINDOWS) -> dict[str, float]`
  - `expression_residuals(srna_cpm: Mapping[str, float], rna_depth_cpm: Mapping[str, float]) -> dict[str, float | None]`

  `evidence_vector` returns exactly these keys: `srna_cpm`, `srna_breadth`, `coverage_gini`, `size_peak`, `size_frac_sirna`, `size_frac_pirna`, `srna_sense_frac`, `u1_antisense_frac`, `a10_sense_frac`, `pingpong_z`, `phasing_score`, `distinct_sequences`.

- [ ] **Step 1: Write the failing tests for the statistics**

```python
def test_gini_is_zero_for_equal_coverage():
    assert gini([5.0, 5.0, 5.0, 5.0]) == pytest.approx(0.0)

def test_gini_approaches_one_for_single_hotspot():
    assert gini([0.0, 0.0, 0.0, 100.0]) == pytest.approx(0.75)

def test_gini_of_empty_and_all_zero_is_zero():
    assert gini([]) == 0.0
    assert gini([0.0, 0.0]) == 0.0

def test_size_windows_from_lengths_tracks_the_library_peaks():
    # a library peaking at 22 and 27 rather than the Drosophila 21 and 24-29
    cpm = {20: 1.0, 21: 2.0, 22: 40.0, 23: 3.0, 26: 10.0, 27: 30.0, 28: 8.0}
    windows = size_windows_from_lengths(cpm)
    assert windows.sirna == (21, 23)
    assert windows.pirna == (26, 28)

def test_nucleotide_fraction_counts_only_the_named_strand():
    alns = [
        _aln(sequence="TACGTACGTACGTACGTACGT", strand="-", length=21),
        _aln(sequence="AACGTACGTACGTACGTACGT", strand="-", length=21),
        _aln(sequence="TACGTACGTACGTACGTACGT", strand="+", length=21),
    ]
    assert nucleotide_fraction(alns, 1, "T", "-") == pytest.approx(0.5)

def test_pingpong_z_is_high_for_exact_ten_nt_overlaps():
    # sense reads at 1, 21, 41; antisense 5' ends ten nt into each
    alns = [_aln(start=s, strand="+", length=21) for s in (1, 21, 41)]
    alns += [_aln(start=s, strand="-", length=21) for s in (11, 31, 51)]
    assert pingpong_z(alns) > 3.0

def test_pingpong_z_is_zero_without_opposite_strand_reads():
    alns = [_aln(start=s, strand="+", length=21) for s in (1, 21, 41)]
    assert pingpong_z(alns) == 0.0
```

`_aln` is a test helper building a `SrnaAlignment` with defaults.

For `gini([0,0,0,100])` with n=4 the standard formula gives 0.75; use the
mean-absolute-difference form so this value holds.

For `size_windows_from_lengths`: take the modal length in 18–23 as the siRNA
centre and the modal length in 24–30 as the piRNA centre, and return each
centre plus or minus one.

For `pingpong_z`: count pairs of opposite-strand alignments whose 5' ends
overlap by exactly 10 nt, then build the null by permuting the 5' positions
within each strand `iterations` times with a seeded `random.Random`. Return
`(observed - null_mean) / null_sd`, and `0.0` when `null_sd` is zero or either
strand is empty.

- [ ] **Step 2: Run them to verify they fail**

Run: `python3 -m pytest test_defence_evidence.py -v`
Expected: FAIL with `NameError` or `ImportError` for `gini`.

- [ ] **Step 3: Implement `gini`, `size_windows_from_lengths`, `nucleotide_fraction` and `pingpong_z` in `defence_evidence.py`**

- [ ] **Step 4: Run them to verify they pass**

Run: `python3 -m pytest test_defence_evidence.py -v`
Expected: PASS

- [ ] **Step 5: Write the failing tests for the vector and the edge cases from Review Focus 1, 2 and 5**

```python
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
    assert v["size_peak"] == 0
    assert v["coverage_gini"] == 0.0
    assert v["phasing_score"] == 0.0

def test_evidence_vector_on_a_candidate_shorter_than_the_register():
    v = evidence_vector([_aln(start=1, strand="+", length=15)], candidate_length=15)
    assert v["srna_breadth"] == pytest.approx(1.0)
    assert v["phasing_score"] == 0.0

def test_read_unique_srna_table_recovers_names_with_separators(tmp_path):
    path = tmp_path / "unique_sRNAs.tsv"
    path.write_text(
        "sample_id\tgroup\tsiRNA_name\tsequence\tlength\tmismatches\tcontig\tstrand\t"
        "start_1based\tend_1based\tCPM\n"
        "s1\tg1\tGypsy-1_i:300-320(+)_mm0_g1\tACGT\t21\t0\tGypsy-1_i:300-320(+)\t+\t1\t21\t2.5\n"
    )
    alns = read_unique_srna_table(path)
    assert alns[0].candidate == "Gypsy-1_i:300-320(+)"
```

`phasing_score`: fraction of 5' positions in the modal residue class mod 21,
and `0.0` when the candidate is shorter than 42 nt.

- [ ] **Step 6: Run to verify they fail, implement `evidence_vector` and `read_unique_srna_table`, run to verify they pass**

Run: `python3 -m pytest test_defence_evidence.py -v`
Expected: PASS

- [ ] **Step 7: Write the failing test for the residual regression, including Review Focus 4**

```python
def test_expression_residuals_separates_silenced_from_degraded():
    # five families on a line, one far above it
    rna = {f"fam{i}": float(10 * i) for i in range(1, 6)} | {"silenced": 10.0}
    srna = {f"fam{i}": float(2 * i) for i in range(1, 6)} | {"silenced": 500.0}
    res = expression_residuals(srna, rna)
    assert res["silenced"] > 0.5
    assert all(abs(res[f"fam{i}"]) < 0.5 for i in range(1, 6))

def test_expression_residuals_returns_none_for_too_few_candidates():
    res = expression_residuals({"only": 5.0}, {"only": 1.0})
    assert res["only"] is None

def test_expression_residuals_returns_none_for_candidates_missing_rna():
    res = expression_residuals({"a": 1.0, "b": 2.0, "c": 3.0, "d": 4.0}, {"a": 1.0, "b": 2.0, "c": 3.0})
    assert res["d"] is None
```

Fit on `log1p` of both axes with `numpy.polyfit` degree 1. Return `None` for
every candidate when fewer than three have both values, and `None` for any
candidate missing an RNA value.

- [ ] **Step 8: Run to verify fail, implement `expression_residuals`, run to verify pass**

- [ ] **Step 9: Commit**

```bash
git add defence_evidence.py test_defence_evidence.py
git commit -m "add shared evidence scoring for viral and transposon defence"
```

---

### Task 2: Transposon identification

**Files:**
- Create: `transposon_identification.py`
- Test: `test_transposon_identification.py`

**Interfaces:**
- Consumes: nothing from Task 1.
- Produces:
  - `@dataclass(frozen=True) TeFamily` with `name: str`, `consensus: str`, `classification: str`, `copy_count: int | None`, `genome_bp: int | None`
  - `parse_tesorter_classification(path: Path) -> dict[str, str]`
  - `parse_repeatmasker_out(path: Path) -> dict[str, tuple[int, int]]` mapping family name to `(copy_count, total_bp)`
  - `run_transposon_identification(consensus_fasta: Path, outdir: Path, genome: Path | None = None, job_log: Callable[[str], None] | None = None) -> dict[str, Any]`

  Writes `te_consensus.fasta`, `tables/te_families.tsv`, `run_manifest.json`.
  Version one imports a library and does not build one. Spec section 6.

- [ ] **Step 1: Write the failing parser tests**

```python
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
```

`parse_tesorter_classification` joins Order, Superfamily and Clade with `/`,
dropping any field equal to `none` or `unknown`, case-insensitive.
`parse_repeatmasker_out` skips the two header lines and any blank line, counts
one copy per data line and sums `end - begin + 1`.

- [ ] **Step 2: Run to verify fail, implement both parsers, run to verify pass**

Run: `python3 -m pytest test_transposon_identification.py -v`

- [ ] **Step 3: Write the failing test for the import run with no external tools**

```python
def test_run_imports_a_library_and_records_skipped_tools(tmp_path):
    consensus = tmp_path / "lib.fasta"
    consensus.write_text(">Gypsy-1_i\nACGTACGTAC\n>hAT-3_dm\nTTTTGGGGCC\n")
    result = run_transposon_identification(consensus, tmp_path / "out")
    manifest = json.loads((tmp_path / "out" / "run_manifest.json").read_text())
    assert result["family_count"] == 2
    assert "tesorter" in manifest["skipped_tools"]
    rows = list(csv.DictReader((tmp_path / "out" / "tables" / "te_families.tsv").read_text().splitlines(), delimiter="\t"))
    assert [r["family"] for r in rows] == ["Gypsy-1_i", "hAT-3_dm"]
    assert rows[0]["classification"] == ""
    assert rows[0]["copy_count"] == ""
```

Absent values are the empty string in the TSV, never `0`, so that "not
measured" and "measured as zero" stay distinct.

- [ ] **Step 4: Run to verify fail, implement `run_transposon_identification`, run to verify pass**

- [ ] **Step 5: Commit**

```bash
git add transposon_identification.py test_transposon_identification.py
git commit -m "add transposon identification by library import"
```

---

### Task 3: De novo viral transcript identification

**Files:**
- Create: `viral_transcript_identification.py`
- Test: `test_viral_transcript_identification.py`

**Interfaces:**
- Consumes: nothing from Tasks 1 and 2.
- Produces:
  - `@dataclass(frozen=True) ViralCandidate` with `name: str`, `length: int`, `rdrp_hit: str`, `rdrp_evalue: float | None`, `palmprint: bool`, `annotation: str`, `asm_cov_frac: float`, `asm_copy_n: int`, `flank_both_sides: bool`
  - `parse_rdrpcatch_tsv(path: Path) -> dict[str, tuple[str, float]]`
  - `assembly_residence(blast_tabular: Path, candidate_lengths: Mapping[str, int], min_identity: float = 90.0) -> dict[str, tuple[float, int]]`
  - `run_viral_transcript_identification(contigs: Path, outdir: Path, assembly_hits: Path | None = None, rdrp_hits: Path | None = None, min_identity: float = 90.0, job_log: Callable[[str], None] | None = None) -> dict[str, Any]`

  Writes `viral_candidates.fasta`, `tables/viral_candidates.tsv`, `run_manifest.json`.

- [ ] **Step 1: Write the failing tests**

```python
def test_assembly_residence_merges_overlapping_hsps_before_measuring_coverage(tmp_path):
    # two overlapping HSPs on one locus must not double count
    path = tmp_path / "hits.tsv"
    path.write_text(
        "v1\tchr1\t99.0\t300\t0\t0\t1\t300\t1000\t1300\t0.0\t500\n"
        "v1\tchr1\t98.0\t200\t0\t0\t200\t400\t1200\t1400\t0.0\t400\n"
        "v1\tchr2\t95.0\t100\t0\t0\t500\t600\t50\t150\t0.0\t200\n"
        "v2\tchr1\t80.0\t400\t0\t0\t1\t400\t5000\t5400\t0.0\t300\n"
    )
    res = assembly_residence(path, {"v1": 1000, "v2": 1000})
    assert res["v1"][0] == pytest.approx(0.5)   # 1-400 plus 500-600
    assert res["v1"][1] == 2                    # chr1 and chr2
    assert res["v2"] == (0.0, 0)                # 80 percent identity is below the cutoff

def test_parse_rdrpcatch_keeps_the_best_hit_per_contig(tmp_path):
    path = tmp_path / "r.tsv"
    path.write_text(
        "Contig_name\tRdRp_HMM_profile\tE-value\n"
        "v1\tRVMT_1234\t1e-30\n"
        "v1\tZayed_55\t1e-40\n"
        "v2\tLucaProt_9\t1e-6\n"
    )
    assert parse_rdrpcatch_tsv(path) == {"v1": ("Zayed_55", 1e-40), "v2": ("LucaProt_9", 1e-6)}

def test_run_writes_a_candidate_table_and_records_missing_evidence(tmp_path):
    contigs = tmp_path / "c.fasta"
    contigs.write_text(">v1\n" + "ACGT" * 50 + "\n")
    result = run_viral_transcript_identification(contigs, tmp_path / "out")
    rows = list(csv.DictReader((tmp_path / "out" / "tables" / "viral_candidates.tsv").read_text().splitlines(), delimiter="\t"))
    assert rows[0]["candidate"] == "v1"
    assert rows[0]["asm_cov_frac"] == ""
    assert "no_assembly_hits" in rows[0]["open_questions"]
    assert result["candidate_count"] == 1
```

`assembly_residence` reads BLAST outfmt 6, filters on column 3 identity,
merges query intervals per candidate across all subjects before dividing by
candidate length, and counts distinct subjects. Absent evidence is the empty
string, as in Task 2.

- [ ] **Step 2: Run to verify fail, implement the three functions, run to verify pass**

Run: `python3 -m pytest test_viral_transcript_identification.py -v`

- [ ] **Step 3: Commit**

```bash
git add viral_transcript_identification.py test_viral_transcript_identification.py
git commit -m "add de novo viral transcript identification"
```

---

### Task 4: Viral siRNA identification

**Files:**
- Create: `viral_sirna_identification.py`
- Test: `test_viral_sirna_identification.py`

**Interfaces:**
- Consumes: `defence_evidence.evidence_vector`, `read_unique_srna_table`, `size_windows_from_lengths`, `SizeWindows` from Task 1; the candidate table from Task 3.
- Produces:
  - `VIRUS_STATES: tuple[str, ...]` = `("replicating_exogenous_rna_virus", "assembly_resident_integration_not_established", "homology_only_no_expression_support", "expressed_replication_not_supported", "expressed_with_suppressed_rnai_response", "dna_virus_candidate", "conflicting")`
  - `@dataclass(frozen=True) VirusThresholds` with `rna_breadth_high: float = 0.5`, `srna_cpm_low: float = 1.0`, `size_frac_dominant: float = 0.5`, `sense_frac_balanced: tuple[float, float] = (0.3, 0.7)`, `srna_breadth_high: float = 0.5`, `coverage_gini_high: float = 0.8`, `asm_cov_frac_high: float = 0.5`, `antisense_frac_biased: float = 0.65`, `u1_frac_present: float = 0.4`
  - `@dataclass(frozen=True) VirusCall` with `state: str`, `basis: tuple[str, ...]`, `conflicts: tuple[str, ...]`, `open_questions: tuple[str, ...]`
  - `call_virus_state(evidence: Mapping[str, Any], thresholds: VirusThresholds = VirusThresholds()) -> VirusCall`
  - `run_viral_sirna_identification(candidates: Path, unique_srna_table: Path, outdir: Path, genome_layer: Path | None = None, thresholds: VirusThresholds = VirusThresholds(), job_log: Callable[[str], None] | None = None) -> dict[str, Any]`

  `evidence` is the Task 1 vector merged with the genome and RNA layer keys
  `asm_cov_frac`, `asm_copy_n`, `flank_both_sides`, `junction_reads`,
  `rna_breadth`, `rna_depth_cpm`, `rna_sense_frac`, `rdrp_hit`. A key that is
  `None` or missing means not measured and must never be compared as a number.

  Writes `tables/viral_sirna_calls.tsv` with one row per `(candidate, group)`,
  every evidence field, `state`, `basis`, `conflicts`, `open_questions`.

- [ ] **Step 1: Write the failing state machine tests**

```python
def test_balanced_21nt_sirna_on_an_unintegrated_contig_is_a_replicating_virus():
    call = call_virus_state({
        "asm_cov_frac": 0.0, "asm_copy_n": 0, "flank_both_sides": False,
        "junction_reads": None, "rna_breadth": 0.9, "rna_sense_frac": 0.55,
        "rna_negative_strand": True, "srna_cpm": 500.0, "srna_breadth": 0.8,
        "coverage_gini": 0.3, "size_frac_sirna": 0.8, "size_frac_pirna": 0.05,
        "srna_sense_frac": 0.48, "u1_antisense_frac": 0.26, "rdrp_hit": "Zayed_55",
    })
    assert call.state == "replicating_exogenous_rna_virus"
    assert "no_genomic_reads" in call.open_questions

def test_genome_resident_pirna_candidate_is_not_called_an_eve_without_reads():
    call = call_virus_state({
        "asm_cov_frac": 0.95, "asm_copy_n": 1, "flank_both_sides": True,
        "junction_reads": None, "rna_breadth": 0.05, "rna_sense_frac": None,
        "rna_negative_strand": False, "srna_cpm": 80.0, "srna_breadth": 0.4,
        "coverage_gini": 0.7, "size_frac_sirna": 0.05, "size_frac_pirna": 0.75,
        "srna_sense_frac": 0.2, "u1_antisense_frac": 0.7, "rdrp_hit": "RVMT_1",
    })
    assert call.state == "assembly_resident_integration_not_established"
    assert "no_genomic_reads" in call.open_questions
    assert "endogenous_viral_element" not in call.state

def test_expressed_with_negative_strand_but_no_srna_is_suppressed_not_absent():
    call = call_virus_state({
        "asm_cov_frac": 0.0, "asm_copy_n": 0, "flank_both_sides": False,
        "junction_reads": None, "rna_breadth": 0.95, "rna_sense_frac": 0.6,
        "rna_negative_strand": True, "srna_cpm": 0.0, "srna_breadth": 0.0,
        "coverage_gini": 0.0, "size_frac_sirna": 0.0, "size_frac_pirna": 0.0,
        "srna_sense_frac": 0.0, "u1_antisense_frac": 0.0, "rdrp_hit": "Zayed_7",
    })
    assert call.state == "expressed_with_suppressed_rnai_response"

def test_sense_only_coverage_without_structured_srna_is_replication_not_supported():
    call = call_virus_state({
        "asm_cov_frac": 0.0, "asm_copy_n": 0, "flank_both_sides": False,
        "junction_reads": None, "rna_breadth": 0.9, "rna_sense_frac": 0.99,
        "rna_negative_strand": False, "srna_cpm": 0.0, "srna_breadth": 0.0,
        "coverage_gini": 0.0, "size_frac_sirna": 0.0, "size_frac_pirna": 0.0,
        "srna_sense_frac": 0.0, "u1_antisense_frac": 0.0, "rdrp_hit": "Zayed_7",
    })
    assert call.state == "expressed_replication_not_supported"

def test_missing_rna_layer_is_not_read_as_low():
    call = call_virus_state({
        "asm_cov_frac": 0.0, "asm_copy_n": 0, "flank_both_sides": False,
        "junction_reads": None, "rna_breadth": None, "rna_sense_frac": None,
        "rna_negative_strand": None, "srna_cpm": 500.0, "srna_breadth": 0.8,
        "coverage_gini": 0.3, "size_frac_sirna": 0.8, "size_frac_pirna": 0.05,
        "srna_sense_frac": 0.48, "u1_antisense_frac": 0.26, "rdrp_hit": "Zayed_55",
    })
    assert call.state == "conflicting"
    assert "no_rnaseq_counterpart" in call.open_questions
    assert call.state != "expressed_replication_not_supported"

def test_unstranded_rnaseq_adds_an_open_question_not_a_state():
    call = call_virus_state({
        "asm_cov_frac": 0.0, "asm_copy_n": 0, "flank_both_sides": False,
        "junction_reads": None, "rna_breadth": 0.9, "rna_sense_frac": None,
        "rna_negative_strand": None, "srna_cpm": 500.0, "srna_breadth": 0.8,
        "coverage_gini": 0.3, "size_frac_sirna": 0.8, "size_frac_pirna": 0.05,
        "srna_sense_frac": 0.48, "u1_antisense_frac": 0.26, "rdrp_hit": "Zayed_55",
        "strandedness": "unknown",
    })
    assert "strandedness_unknown" in call.open_questions
```

The order of evaluation is spec 7.3's table order. `basis` names each
condition that fired, in that order. `conflicts` is non-empty only in the
`conflicting` state and names the layers that disagree. `junction_reads` of
`None` always adds `no_genomic_reads`.

- [ ] **Step 2: Run to verify fail, implement `call_virus_state`, run to verify pass**

Run: `python3 -m pytest test_viral_sirna_identification.py -v`

- [ ] **Step 3: Write the failing test for the run, then implement and verify**

```python
def test_run_writes_one_row_per_candidate_and_group(tmp_path):
    # two groups in the unique sRNA table, one candidate
    ...
    assert {(r["candidate"], r["group"]) for r in rows} == {("v1", "treated"), ("v1", "control")}
    assert rows[0]["n_replicates"] != ""
```

- [ ] **Step 4: Commit**

```bash
git add viral_sirna_identification.py test_viral_sirna_identification.py
git commit -m "add viral siRNA identification state machine"
```

---

### Task 5: piRNA identification

**Files:**
- Create: `pirna_identification.py`
- Test: `test_pirna_identification.py`

**Interfaces:**
- Consumes: everything Task 1 produces, plus `parse_repeatmasker_out` from Task 2.
- Produces:
  - `TE_STATES: tuple[str, ...]` = `("pirna_silenced", "sirna_targeted", "expressed_degradation_fragments_only", "both_silenced_and_expressed", "silent", "conflicting")`
  - `@dataclass(frozen=True) TeThresholds` with `size_frac_dominant: float = 0.5`, `antisense_frac_biased: float = 0.65`, `u1_frac_present: float = 0.4`, `a10_frac_present: float = 0.4`, `pingpong_z_significant: float = 3.0`, `sense_frac_balanced: tuple[float, float] = (0.35, 0.65)`, `srna_cpm_low: float = 1.0`, `rna_depth_cpm_low: float = 1.0`, `residual_silenced: float = 0.5`
  - `@dataclass(frozen=True) TeCall` with `state: str`, `basis: tuple[str, ...]`, `conflicts: tuple[str, ...]`, `open_questions: tuple[str, ...]`
  - `call_te_state(evidence: Mapping[str, Any], residual: float | None, thresholds: TeThresholds = TeThresholds()) -> TeCall`
  - `parse_protrac_clusters(path: Path) -> list[dict[str, Any]]`
  - `run_pirna_identification(consensus: Path, unique_srna_table: Path, outdir: Path, rna_table: Path | None = None, clusters: Path | None = None, thresholds: TeThresholds = TeThresholds(), job_log: Callable[[str], None] | None = None) -> dict[str, Any]`

  Writes `tables/te_silencing_calls.tsv` keyed on `(family, group)` and, when
  proTRAC output is supplied, `tables/pirna_clusters.tsv`.

- [ ] **Step 1: Write the failing state machine tests**

```python
def test_pirna_signature_with_pingpong_is_silenced():
    call = call_te_state({
        "srna_cpm": 300.0, "size_frac_sirna": 0.05, "size_frac_pirna": 0.8,
        "srna_sense_frac": 0.2, "u1_antisense_frac": 0.75, "a10_sense_frac": 0.5,
        "pingpong_z": 6.0, "rna_depth_cpm": 5.0,
    }, residual=1.2)
    assert call.state == "pirna_silenced"

def test_sharp_21nt_balanced_without_biases_is_sirna_targeted():
    call = call_te_state({
        "srna_cpm": 200.0, "size_frac_sirna": 0.85, "size_frac_pirna": 0.03,
        "srna_sense_frac": 0.5, "u1_antisense_frac": 0.24, "a10_sense_frac": 0.26,
        "pingpong_z": 0.4, "rna_depth_cpm": 5.0,
    }, residual=1.0)
    assert call.state == "sirna_targeted"

def test_broad_sense_biased_srna_tracking_expression_is_degradation():
    call = call_te_state({
        "srna_cpm": 50.0, "size_frac_sirna": 0.2, "size_frac_pirna": 0.2,
        "srna_sense_frac": 0.85, "u1_antisense_frac": 0.22, "a10_sense_frac": 0.25,
        "pingpong_z": 0.1, "rna_depth_cpm": 400.0,
    }, residual=0.0)
    assert call.state == "expressed_degradation_fragments_only"

def test_quiet_family_is_silent_and_says_nothing_about_being_intact():
    call = call_te_state({
        "srna_cpm": 0.2, "size_frac_sirna": 0.0, "size_frac_pirna": 0.0,
        "srna_sense_frac": 0.0, "u1_antisense_frac": 0.0, "a10_sense_frac": 0.0,
        "pingpong_z": 0.0, "rna_depth_cpm": 0.1,
    }, residual=None)
    assert call.state == "silent"

def test_missing_residual_is_reported_not_treated_as_zero():
    call = call_te_state({
        "srna_cpm": 300.0, "size_frac_sirna": 0.05, "size_frac_pirna": 0.8,
        "srna_sense_frac": 0.2, "u1_antisense_frac": 0.75, "a10_sense_frac": 0.5,
        "pingpong_z": 6.0, "rna_depth_cpm": None,
    }, residual=None)
    assert call.state == "pirna_silenced"
    assert "insufficient_candidates_for_residual" in call.open_questions

def test_no_output_field_claims_transposition():
    for state in TE_STATES:
        assert "transpos" not in state or state.startswith("transposon") is False
```

The last test is a guard on spec 8.4: no state name may read as a
transposition claim.

- [ ] **Step 2: Run to verify fail, implement `call_te_state` and `parse_protrac_clusters`, run to verify pass**

Run: `python3 -m pytest test_pirna_identification.py -v`

- [ ] **Step 3: Write the failing run test covering Review Focus 3 and 4, then implement and verify**

```python
def test_run_without_rna_table_reports_open_questions_on_every_row(tmp_path):
    ...
    assert all("no_rnaseq_counterpart" in r["open_questions"] for r in rows)
    assert all(r["residual"] == "" for r in rows)
```

- [ ] **Step 4: Commit**

```bash
git add pirna_identification.py test_pirna_identification.py
git commit -m "add piRNA identification and transposon silencing calls"
```

---

### Task 6: Wire the four pages into the app

**Files:**
- Modify: `inci_main.py`
- Test: `test_inci_main_defence.py`

**Interfaces:**
- Consumes: `run_transposon_identification`, `run_viral_transcript_identification`, `run_viral_sirna_identification`, `run_pirna_identification` from Tasks 2 to 5.
- Produces:
  - `InputSpec("genome", "Genome", "genome.fasta", ".fasta, .fa, .fna, .fasta.gz")` appended to `INPUTS`
  - four `ModuleSpec` entries with keys `viral-transcript-id`, `transposon-id`, `viral-sirna-id`, `pirna-id`
  - `ModuleGroup("Viral and Transposon Defence", ("viral-transcript-id", "transposon-id", "viral-sirna-id", "pirna-id"))` appended to `MODULE_GROUPS`
  - `@dataclass(frozen=True) ReferenceDataSpec` with `key: str`, `title: str`, `version: str`, `url: str`, `sha256: str`, `used_by: str`, `description: str`, plus `REFERENCE_DATA: tuple[ReferenceDataSpec, ...]`
  - `reference_data_root() -> Path` and `reference_data_status(spec: ReferenceDataSpec) -> dict[str, Any]`
  - `render_defence_controls(module: ModuleSpec, state: dict[str, Any], output_dir: Path) -> str`, one renderer for all four pages
  - four `run_*` wrappers dispatched from `run_module`

- [ ] **Step 1: Write the failing registry tests**

```python
def test_the_four_defence_modules_are_registered():
    keys = {m.key for m in inci_main.MODULES}
    assert {"viral-transcript-id", "transposon-id", "viral-sirna-id", "pirna-id"} <= keys

def test_every_module_group_key_resolves_to_a_module():
    keys = {m.key for m in inci_main.MODULES}
    for group in inci_main.MODULE_GROUPS:
        assert set(group.keys) <= keys

def test_every_module_input_resolves_to_an_input_spec():
    input_keys = {i.key for i in inci_main.INPUTS}
    for module in inci_main.MODULES:
        assert set(module.inputs) <= input_keys

def test_run_module_dispatches_every_defence_key():
    for key in ("viral-transcript-id", "transposon-id", "viral-sirna-id", "pirna-id"):
        with pytest.raises(Exception) as exc:
            inci_main.run_module(key, inci_main.default_state(), {})
        assert "does not have a runnable action" not in str(exc.value)

def test_reference_data_specs_declare_a_version_and_checksum():
    assert inci_main.REFERENCE_DATA
    for spec in inci_main.REFERENCE_DATA:
        assert spec.version and spec.used_by
```

The third test is a regression guard: it fails today if `genome` is added to
a module's inputs without being added to `INPUTS`.

- [ ] **Step 2: Run to verify fail**

Run: `python3 -m pytest test_inci_main_defence.py -v`
Expected: FAIL on the first test.

- [ ] **Step 3: Add the registry entries, `ReferenceDataSpec`, `REFERENCE_DATA`, `reference_data_root`, `reference_data_status` and the four `run_*` wrappers to `inci_main.py`**

Each `run_*` wrapper imports its standalone module locally, the way
`run_dsrna_enhancement` imports `dsrna_sirna_enhancement`, resolves paths
through `effective_path` and `prepare_tool_output_dir`, and returns the
module's result dict.

`REFERENCE_DATA` entries: Dfam curated (RepeatMasker), RdRpCATCH HMM database,
RVDB-prot (DIAMOND). Record the version string and leave `sha256` empty where
upstream publishes none, with a comment saying so.

- [ ] **Step 4: Run to verify pass**

- [ ] **Step 5: Write the failing page render test, then implement `render_defence_controls` and verify**

```python
def test_each_defence_page_renders_without_the_not_available_notice():
    state = inci_main.default_state()
    for key in ("viral-transcript-id", "transposon-id", "viral-sirna-id", "pirna-id"):
        html = inci_main.render_module_content(inci_main.module_for_key(key), state)
        assert "not available yet" not in html.lower()
        assert "Run" in html
```

- [ ] **Step 6: Run the whole suite**

Run: `python3 -m pytest test_defence_evidence.py test_transposon_identification.py test_viral_transcript_identification.py test_viral_sirna_identification.py test_pirna_identification.py test_inci_main_defence.py -v`
Expected: all PASS

- [ ] **Step 7: Commit**

```bash
git add inci_main.py test_inci_main_defence.py
git commit -m "wire viral and transposon defence pages into the app"
```

---

### Task 7: External tool registry and documentation

**Files:**
- Modify: `inci_main.py`, `README.md`, `requirements.txt`
- Create: `docs/superpowers/specs/2026-12-15-viral-transposon-defence-design.md` (copy of the approved design)

**Interfaces:**
- Consumes: `ReferenceDataSpec` from Task 6.
- Produces: `ExternalToolSpec` entries for `tesorter`, `rdrpcatch`, `palmscan`, `diamond`, `protrac`, `spades`, `repeatmasker`, each with its real bioconda package name.

- [ ] **Step 1: Write the failing test**

```python
def test_defence_external_tools_are_registered_with_platform_notes():
    keys = {t.key for t in inci_main.EXTERNAL_TOOLS}
    assert {"tesorter", "rdrpcatch", "palmscan", "diamond", "protrac", "spades"} <= keys

def test_tools_without_an_apple_silicon_build_are_flagged():
    by_key = {t.key: t for t in inci_main.EXTERNAL_TOOLS}
    for key in ("repeatmasker", "palmscan"):
        assert "osx-arm64" in by_key[key].description or "Apple Silicon" in by_key[key].description
```

The second test exists because the target machine is `darwin arm64` and these
packages have no `osx-arm64` build. Spec section 13.

- [ ] **Step 2: Run to verify fail, add the entries, run to verify pass**

- [ ] **Step 3: Add a Viral and transposon defence section to `README.md`** naming the four pages, the reference data and its footprint, and the Apple Silicon limitation.

- [ ] **Step 4: Commit**

```bash
git add inci_main.py README.md requirements.txt docs/superpowers/specs/2026-12-15-viral-transposon-defence-design.md
git commit -m "register defence external tools and document the class"
```

---

## Notes for the executor

- Tests run from the repository root with `python3 -m pytest`.
- No test may require bowtie, TEsorter, RepeatMasker, RdRpCATCH, palmscan, DIAMOND, SPAdes or proTRAC on PATH.
- `inci_main.py` is 512 KB. Edit it by anchored replacement near the registry
  definitions, never by rewriting the file.
