# Viral and transposon defence: design for four tools

Design proposal, 2026-12-15. Nothing is implemented. This document is for review.

Scope: a new tool class in the app, **Viral and transposon defence**, holding four pages.

1. De novo viral transcript identification
2. Transposon identification
3. Viral siRNA identification
4. piRNA identification

Inputs across the class: a genome assembly, RNA-seq, and sRNA-seq. miRNA identification and
miRNA targeting are a separate class owned by another thread and are out of scope here, except
that this class needs miRNA loci masked and says so in section 10.

---

## 1. Intent

The four pages split along a single line: pages 1 and 2 **build candidates**, pages 3 and 4
**decide what the host is doing to them**. Both halves of the second group run the same
computation on the same small RNA table and differ only in which state machine they apply.

The reason it is one class and not two is that the same three evidence layers answer both
questions:

- **Genome layer.** Is this sequence part of the host genome, and if so, is it integrated or
  merely present in the assembly file?
- **RNA layer.** Is it transcribed, and is there evidence of double-stranded RNA?
- **Small RNA layer.** Is the RNAi machinery processing it, and through which pathway?

A virus and a transposon give different answers to the same three questions. An endogenous
viral element and a replicating virus differ on layer one. An actively silenced transposon and
a passively degraded transcript differ on layer three.

### Why the second half is cheap

The project already has read trimming, grouped replicates, CPM denominators, perfect-hit
mapping with strand and length per alignment, control-reference screening, low-complexity
flagging, and coverage plotting. `unique_srna_table_rows` in `inci_main.py` already emits
`sample_id`, `group`, `sequence`, `length`, `mismatches`, `contig`, `strand`, `start_1based`,
`end_1based`, `CPM`, `group_mean_CPM` and `group_replicates` per alignment. Every small RNA
statistic in this document is computable from those columns. Pages 3 and 4 are a scoring layer
and a state machine over an existing table, not new read handling.

---

## 2. Goals, non-goals, anti-goals

**Goals**

1. One call per candidate per small RNA group, from a fixed and named set of states, with the
   numbers that produced it in the same row.
2. The small RNA layer used as a discriminator, not as a confirmation. It is the only layer
   that speaks to what the host is doing.
3. Every threshold either derived from the data itself or written down as a choice.
4. Reuse of the existing small RNA mapping and unique sRNA table rather than new read handling.

**Non-goals**

1. Phylogenetic placement or species naming of discovered viruses.
2. Transposition activity. Not answerable from these three inputs. See 8.4.
3. Differential expression between conditions. This is discovery.
4. Bacterial, fungal or microsporidian content of the sample, except as a confounder to flag.
5. DNA viruses in version one. See open question 6.

**Anti-goals**, outcomes that would make this a failure even if it ran

1. A candidate list where the call cannot be reproduced from the columns next to it.
2. Silent dropping of candidates that fail one layer. Failing a layer is a result.
3. A majority vote across layers. Layers are not interchangeable and disagreement is
   informative.
4. Presenting "no siRNA response" as "not replicating". See 7.3.

---

## 3. Approaches considered

**A. Four independent pages, each with its own small RNA scoring.** Matches the four names
exactly and is the simplest to write. Rejected because pages 3 and 4 would carry two copies of
the same size-profile, strand, nucleotide-bias and ping-pong code, which means two sets of
thresholds that drift apart. It also hides the case that matters most, where a candidate is
both: a virus-derived sequence sitting inside a transposon-rich piRNA cluster.

**B. One page taking all three inputs and emitting one table.** Rejected on runtime. The repeat
library step takes a day or more on a real insect genome; the small RNA scoring takes minutes.
One job means every re-threshold of the small RNA layer re-runs the repeat annotation.

**C. Four pages over one shared scoring library. Recommended.** Pages 1 and 2 are
candidate-builders that each emit a candidate FASTA plus a genome-layer table. Pages 3 and 4
are two state machines over one internal scoring module that computes the evidence vector from
the existing unique sRNA table. The scoring module is candidate-agnostic; the pages are not,
and that is deliberate. It also makes the scoring module directly reusable for the wider
endogenous small RNA goal (tRNA- and rRNA-derived fragments) without redesign.

C is the recommendation, and it resolves a contradiction that an earlier draft of this document
had: a candidate-type-agnostic module cannot apply a candidate-type-specific state machine.
The shared piece is the vector, not the call.

---

## 4. Tool choices, and where I disagree with the shape already discussed

### 4.1 Transposon identification

**Do not use EDTA.** It is built and validated for plants. In TE_Bench, the only published
benchmark comparing the three current pipelines head to head on simulated genomes modelled on
*Arabidopsis*, *Drosophila*, human, bat and yeast, EDTA scored MCC 0.64 against RepeatModeler2
at 0.85 and Earl Grey at 0.83, all at default settings
([TE_Bench](https://pmc.ncbi.nlm.nih.gov/articles/PMC13656589)). Its structural modules target
plant LTR and Helitron architectures. On an insect genome it is the weakest of the three, and
it is the only one of the three whose authors have published a response specifically about
accounting for differing TE landscapes
([Genome Biology 2023](https://link.springer.com/article/10.1186/s13059-023-03118-1)).

**Use Earl Grey, with RepeatModeler2 as the fallback.** They are within noise of each other on
MCC. Earl Grey wraps RepeatModeler2 with automated boundary curation and RepeatMasker, and the
curated consensus library is what pages 3 and 4 need, since small RNA has to be mapped to
family consensi rather than to raw genomic copies (see 9.3). One caveat from the same
benchmark: Earl Grey's default RepeatMasker step suppressed small tRNA-derived SINEs, and
disabling that flag raised recovery from 32.6% to 87.1%. That flag has to be set rather than
left at default, and it matters here because tRNA-derived fragments are in the wider goal for
this project.

**TEsorter for family assignment, with a stated limit.** TEsorter is accurate, but its paper
and its primary database REXdb are about LTR retrotransposons in plant genomes
([PMC9002660](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9002660/)). Its `rexdb-metazoa`
database is the one to use, but outside LTR elements its labels for insect superfamilies should
be reported as provisional, not as the family assignment.

**Skip DeepTE.** Not packaged in bioconda, so it is an out-of-band install, and a CNN
classifier does not beat domain-based assignment for the insect superfamilies in question. Low
priority rather than wrong.

### 4.2 De novo viral transcript identification

**Do not use geNomad or VirSorter2 for this.** This is the strongest disagreement in the
document. Both are trained on microbial metagenomes. VirSorter2's own paper describes training
data of phage, NCLDV and animal ssDNA viruses
([Microbiome 2021](https://microbiomejournal.biomedcentral.com/articles/10.1186/s40168-020-00990-y)).
The 2024 cross-biome benchmark tested nine tools on Antarctic seawater, tomato soil and human
gut, all DNA-based, did not test RNA viruses at all, and does not include geNomad
([Genome Biology 2024](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-024-03236-4)).
Running either on insect RNA-seq contigs is off-distribution use. The false positive rate
flagged as a worry about homology-free calling is a predictable consequence of that
off-distribution use, not an inherent property of homology-free methods. The fix is to use the
right homology class for the organism, not to bolt a discriminator onto a misapplied
classifier.

**Use RdRp profile search as the primary screen, via RdRpCATCH rather than NeoRdRp.**
RdRpCATCH integrates eight published RdRp HMM sets and benchmarks them against each other
([NAR Genom Bioinform 2026](https://academic.oup.com/nargab/article/8/3/lqag076/8729038)). On
7,080 viral RdRps against 229,434 non-RdRp negatives, Zayed_HMM scored F1 0.9997, LucaProt_HMM
0.9995, RVMT comparable, RdRp-Scan 0.9983. **NeoRdRp scored 0.8667 and NeoRdRp 2.1 scored
0.9475, the two weakest sets in the comparison, with the highest false positive rates.** So the
specific suggestion of NeoRdRp HMMs is, on the only head-to-head benchmark that exists, the
worst available choice. Recommendation: RdRpCATCH in its balanced mode (LucaProt_HMM + RVMT +
Zayed_HMM) at E-value 1e-5, which is the paper's own suggested compromise. Its full mode yields
roughly one false positive per 200 sequences and should not be the default.

**palmscan2 as confirmation, not as the screen.** The RdRpCATCH paper uses palmscan exactly
this way, as motif-level validation of the palmprint A-B-C motifs on candidates the HMMs
already flagged. It is also linux-64 only in bioconda, which matters for where this runs.

**DIAMOND against RVDB-prot, kept.** Fast, permissive, and the right tool for annotating what a
flagged contig is. It is annotation, not calling.

**Assembly of unmapped reads, kept, with a change.** `rnaviralSPAdes` rather than generic
rnaSPAdes or MEGAHIT. The distinction matters for low-coverage viral contigs in a
host-dominated library.

### 4.3 piRNA identification

**proTRAC for cluster prediction**, bioconda 2.4.2, the standard tool for de novo piRNA cluster
calling from mapped small RNA. **unitas** 1.6.1 for small RNA class annotation and as a
cross-check on the ping-pong computation. PingPongPro is not in bioconda, so the ping-pong
z-score is computed in-pipeline from the existing unique sRNA table, which is straightforward
and avoids a tenth external dependency.

### 4.4 A correction on licences

RVDB is not a licence problem. The actual terms permit use, reproduction, derivatives and
redistribution, with flow-down of the disclaimers and attribution to the original submitters
and to the Goodacre et al. paper
([RVDB licence terms](https://rvdb.dbi.udel.edu/RVDBonlinelicenseterms040921.pdf)). There is no
commercial-use prohibition in the text. The only operational risk, in its section 7, is that
the FDA may stop updating it and Delaware may stop hosting it, so a downloaded copy should be
versioned and kept.

The licence problem in this stack is on the transposon side. RepeatMasker can use either Dfam,
which is open, or **RepBase, which requires a paid GIRI subscription and forbids
redistribution** ([Repbase and Dfam](https://www.girinst.org/repbase/repbase_and_dfam.html)).
Nothing here should depend on RepBase, and any shared environment must be built against Dfam
only.

---

## 5. Page 1: De novo viral transcript identification

**Inputs:** RNA-seq, genome assembly.
**Output:** a candidate viral contig FASTA, plus a genome-layer and RNA-layer evidence table.

Steps: host-deplete RNA-seq against the assembly, assemble the remainder with rnaviralSPAdes,
screen six-frame translations with RdRpCATCH in balanced mode, confirm palmprint motifs with
palmscan2, annotate with DIAMOND against RVDB-prot, then run the assembly-residence test in 7.2.

It also carries the RNA layer: per-contig breadth, depth, sense fraction and whether
negative-strand coverage is present. **This is not optional in practice.** Page 3 treats a
missing RNA layer as a conflict rather than a low value, so a run without it reports every
candidate as `conflicting` and calls nothing. An end-to-end run during implementation did
exactly that before the layer was wired through.

This page makes no call about replication. It emits candidates and the genome and RNA layers.
The call is page 3's.

## 6. Page 2: Transposon identification

**Inputs:** genome assembly, or an externally built consensus library.
**Output:** a TE family consensus FASTA, a genomic copy annotation table, family classification.

**My call: version one imports a library rather than building one.** The existing job system is
the deciding constraint. `PIPELINE_JOBS` is an in-memory dict of jobs on daemon threads inside
the local HTTP process, with no persistence and no resume. A multi-day Earl Grey run does not
survive an app restart and leaves no recoverable state. Making it survive means adding durable,
resumable jobs to the host app, which is a larger infrastructure change than all the science in
this document, or a submit-and-poll design against an external machine. Neither is something to
decide implicitly. So version one accepts a consensus FASTA, runs TEsorter classification and
RepeatMasker-based copy annotation (hours, not days), and leaves in-pipeline library
construction as a named later step. This is flagged for Doga in open question 3, because it
depends on whether a library already exists for the species.

## 7. Page 3: Viral siRNA identification

### 7.1 The evidence vector

Pages 3 and 4 share this vector. Every field is a number in the output table, next to the call.

**Genome layer** (from pages 1 and 2)

| Field | Definition |
|---|---|
| `asm_cov_frac` | fraction of candidate length aligning to the assembly at ≥90% nt identity |
| `asm_copy_n` | number of distinct assembly loci above that threshold |
| `flank_both_sides` | whether unique host sequence flanks the locus on both sides |
| `junction_reads` | genomic reads spanning unique host sequence into the candidate. Version two |
| `in_pirna_cluster` | whether the locus falls in a proTRAC-called cluster |

**RNA layer**

| Field | Definition |
|---|---|
| `rna_breadth` | fraction of candidate length with coverage ≥ 1x |
| `rna_depth_cpm` | mean normalised coverage |
| `rna_sense_frac` | sense reads / total, stranded libraries only |
| `orf_complete` | whether the expected ORFs are intact and full length |

**Small RNA layer**

| Field | Definition |
|---|---|
| `srna_cpm` | normalised small RNA abundance on the candidate |
| `srna_breadth` | fraction of candidate length covered |
| `coverage_gini` | Gini coefficient of per-base small RNA coverage. Low means spread, high means one hotspot |
| `size_peak`, `size_frac_21`, `size_frac_24_29` | from the per-candidate length distribution |
| `srna_sense_frac` | sense small RNA / total |
| `u1_bias`, `a10_bias` | 5' U on antisense, position 10 A on sense |
| `pingpong_z` | z-score of 10 nt 5'-overlap enrichment against a shuffled null |
| `phasing_score` | 21 nt register periodicity, for phased secondary siRNA |

`coverage_gini` replaces the vaguer "not concentrated in one hotspot" that an earlier draft
used. It is a named statistic rather than a judgement.

### 7.2 The genome layer does not answer the question people think it answers

`asm_cov_frac` high means the candidate sequence is **in the assembly file**. It does not mean
the candidate is integrated in the host genome. An assembly built from infected individuals
contains the virus as its own contig. This is common, and it is the single most likely way this
class would produce a confident wrong answer, because it looks exactly like an endogenous viral
element on every other metric.

So integration is a separate test, not a threshold on `asm_cov_frac`:

> A candidate is called **integrated** only when genomic reads span a junction from unique,
> single-copy host sequence into the candidate, and unique host sequence flanks the locus on
> both sides. Absent that, it is called **assembly-resident, integration not established**, and
> it is not eligible for the EVE call.

**My call on version one:** the junction test needs genomic reads, a short-read DNA aligner,
and split-read logic, none of which exist in the pipeline today. There is no DNA aligner in
`EXTERNAL_TOOLS`; bowtie1, minimap2 and the proposed HISAT2 are all wrong for this. So version
one ships the weaker `flank_both_sides` test from the assembly alone and reports
**assembly-resident, integration not established** instead of **EVE**. The EVE state and the
"both EVE and cognate virus" state become reachable only once genomic reads are available.
That is a deliberate downgrade, not an oversight: I would rather report a weak label honestly
than a strong one on assembly residence alone. This is open question 1, and it is the most
consequential answer in the document.

### 7.3 Virus calls

Named states, applied in this order. Nothing is dropped.

| State | Conditions | What it means |
|---|---|---|
| **Replicating exogenous RNA virus** | not assembly-resident; `rna_breadth` high; negative-strand coverage present; `size_frac_21` dominant; `srna_sense_frac` 0.3 to 0.7; `srna_breadth` high; `coverage_gini` low | Viral RNA present, not in the assembly, abundant, with a dsRNA intermediate, processed by the siRNA pathway |
| **Endogenous viral element** | integration test positive (v2) or `flank_both_sides` with `asm_cov_frac` high (v1, reported as the weaker label); `rna_breadth` low or confined to the locus; `size_frac_24_29` dominant; `u1_bias` present; and **either** `pingpong_z` significant **or** antisense-biased (see 9.6) | Genome-resident viral fragment feeding the piRNA pathway |
| **Homology-only, no expression support** | RdRp or capsid homology; `rna_breadth` low; `srna_cpm` near zero | Candidate from homology alone. Includes host genes with viral-like domains and retrotransposon RTs misread as RdRp |
| **Expressed, replication not supported** | `rna_breadth` high; strictly sense-only coverage; no size-structured small RNA | Transcript present. Could be a passenger, diet, a non-replicating fragment, or a host gene |
| **Expressed with suppressed RNAi response** | `rna_breadth` high; negative-strand coverage present; `srna_cpm` low or absent | Explicitly distinguished from the row above. See below |
| **DNA virus candidate** | capsid or DNA-polymerase homology, no RdRp | Out of scope in v1. The RNA-virus logic does not apply |
| **Both EVE and cognate circulating virus** | integration positive at one locus plus an unintegrated contig with balanced 21 nt small RNA | Genuinely both, the commonest real confound in mosquitoes. v2 |
| **Conflicting** | any combination not matched above | Named, with a `conflicts` field listing which layers disagree |

The **suppressed RNAi response** state exists because of a specific recent result, and it is
the reason the small RNA layer must not be read as a necessary condition for replication.
According to PubMed, Morrow and Riegler surveyed six virus families in *Bactrocera tryoni* with
stranded RNA and small RNA sequencing. Five vertically transmitted viruses replicated and gave
siRNA responses, but the response to a horizontally transmitted cripavirus and a second
iflavirus **was suppressed**, with the viral genomes degraded non-specifically by some other
route ([10.1111/imb.70081](https://doi.org/10.1111/imb.70081)). Two of the five also produced
piRNAs, and the siRNA response was generally weaker in ovaries than in somatic tissue.

Three consequences:

1. Absence of a 21 nt siRNA signature is **not** evidence against replication. A virus encoding
   a suppressor of RNAi produces exactly the "expressed, no small RNA" pattern. This gets its
   own state and is not folded into "not replicating".
2. Presence of piRNA-size small RNA is **not** sufficient for the EVE call, because replicating
   exogenous viruses also generate piRNAs in some insects. The EVE call needs the integration
   test.
3. The siRNA to piRNA balance is tissue-dependent. Comparing a whole-body library to an ovary
   library shifts every size fraction in the table. Libraries from different tissues must not be
   pooled before scoring, which is why the output key is per candidate per group (see 9.5).

On the EVE side: across 48 arthropod genomes, EVEs were widespread, enriched in piRNA clusters,
and commonly gave rise to primary piRNAs, but in the vast majority of cases they were **not
similar enough at the nucleotide level to any described virus** to act as antiviral piRNA
sources ([10.1128/JVI.02124-18](https://doi.org/10.1128/JVI.02124-18)). The same holds in
tephritids, where the nrEVE repertoire showed low similarity to circulating viruses
([10.1007/s00248-023-02310-x](https://doi.org/10.1007/s00248-023-02310-x)). Practically: most
EVEs will have no matching contig in the RNA-seq assembly, the "both EVE and cognate virus"
state will be rare, and an EVE with a matching circulating virus is itself a notable finding
rather than an ordinary case.

## 8. Page 4: piRNA identification

**Inputs:** sRNA-seq, plus the candidate FASTA from page 2 and optionally page 1.
**Outputs:** called piRNA clusters, a per-cluster signature table, and a per-TE-family call.

Two products, and they are different claims.

**8.1 Cluster calling.** proTRAC over the genome-mapped small RNA, giving cluster coordinates,
strand architecture (uni- or bidirectional), and the fraction of the library each cluster
explains. This is a genomic annotation and does not depend on the TE library.

**8.2 Per-family silencing calls.** The state machine below, over the page 2 consensus library.

| State | Signature |
|---|---|
| **piRNA-silenced** | `size_frac_24_29` dominant; `u1_bias` on antisense; and **either** `pingpong_z` above the shuffled null **or** antisense-biased (see 9.6); `a10_bias` on sense supports the ping-pong case |
| **siRNA-targeted** | sharp `size_peak` at 21 nt; `srna_sense_frac` near 0.5; `u1_bias` and `a10_bias` absent; consistent with dsRNA from sense/antisense pairs or read-through transcription |
| **Expressed, degradation fragments only** | no size peak; broad 18 to 30 distribution; sense-biased; no 1U or 10A; no ping-pong; abundance tracks `rna_depth_cpm` |
| **Both silenced and expressed** | a silencing signature present and `rna_depth_cpm` high. Normal for an active family |
| **Silent** | low `rna_depth_cpm`, low `srna_cpm`. Says nothing about whether the family is intact |

### 8.3 The one criterion that actually separates silencing from degradation

Presence of small RNA on a transposon does not distinguish the two, because a highly expressed
family produces both at once. The discriminator is that **degradation fragments scale with
transcript abundance and silencing products do not.**

So: fit `srna_cpm` against `rna_depth_cpm` across all TE families in the sample, and report each
family's residual. A family whose small RNA is explained by its own expression sits on the line.
A genuinely silenced family sits above it. This turns a presence call into a comparative one
and gives a within-sample null, which is better than any absolute threshold and needs no
external reference set.

**The fit must be robust, not least squares.** The whole point is to find the families sitting
far above the line, and those same families tilt a least-squares line enough to drag the on-line
families negative. On a trial set of six families with one strongly silenced, least squares put
the five on-line families between -2.2 and +0.56, which is not a usable null; a Theil-Sen fit
(median of pairwise slopes) on the same data held them inside plus or minus 0.03 while the
silenced family sat at 5.1. Theil-Sen tolerates about 29 percent outliers and needs no tuning
constant.

**The null needs enough families to mean anything.** Below ten families with both axes, the
residual is reported as not measured rather than as a number. At six families with two silenced,
the two exceed the robust fit's breakdown point and neither clears the cutoff. A real run has
hundreds of families with a silenced minority, where this does not arise.

**A ping-pong signature is not subject to the residual gate.** Passive degradation cannot
produce a 10 nt 5'-overlap bias, so ping-pong is mechanistic evidence of piRNA amplification and
stands on its own. The residual gates only the signatures degradation could mimic: a piRNA-size,
antisense-biased population without ping-pong, and the siRNA case.

For this regression to mean anything, both axes must be on the same units. **My call:** quantify
the RNA layer for TE families by mapping RNA-seq to the **consensus library**, with the same
all-hits fractional weighting as the small RNA layer, rather than mapping to the genome and
aggregating over annotated copies. Consequence: HISAT2 and STAR drop out of version one
entirely, and the TE copy annotation table leaves the critical path. An earlier draft listed
HISAT2/STAR as a new dependency; on this decision it is not one.

### 8.4 What this page cannot do

**Transpositional activity cannot be called from these three inputs, and the page should not
offer it.** That needs insertion polymorphism between individuals, long reads spanning novel
insertions, or an intact full-length element plus evidence of a new insertion. A single
assembly with RNA-seq and sRNA-seq establishes that a family is transcribed and engaged by the
silencing machinery. That is upstream of transposition and is not the same claim. The output
schema should carry no field that invites the reading.

### 8.5 Two mandatory filters

1. **miRNA exclusion.** The insect miRNA peak at 22 nt sits adjacent to the 21 nt siRNA peak.
   miRNA loci must be masked, not just size-gated. This is the one hard dependency on the
   separate miRNA class, and it should be a shared annotation rather than duplicated.
2. **rRNA and tRNA fragment exclusion.** These dominate small RNA libraries and are the largest
   source of spurious 21 nt signal. The existing `srna-control-filtering` module already does
   control-reference screening and low-complexity flagging and is reusable as-is.

---

## 9. What happens when layers disagree, and other cross-cutting rules

### 9.1 Never a vote

1. **The genome layer can veto a label but not create one.** A failed integration test moves a
   candidate out of the EVE state. It never moves a candidate into "replicating virus", because
   absence from an assembly can be an assembly failure.
2. **The small RNA layer names the pathway and nothing else.** It says which machinery engaged
   the sequence. It does not establish replication, integration, transposition, or function.
3. **An unmatched combination gets its own row in the conflicting state**, with the layers
   named. These rows are the interesting ones. The output sorts them to the top.

### 9.2 Ping-pong and antisense bias are alternatives, not a conjunction

Both state machines originally required a piRNA-size population to be antisense-biased **and**
show ping-pong. That describes neither of the two real cases. Ping-pong amplification generates
the secondary, 10A-biased sense piRNAs, so a strong ping-pong signature comes with roughly
balanced strands. Primary piRNAs from a unistrand cluster are antisense-biased and need not show
ping-pong at all. Requiring both left a candidate with `pingpong_z` of 69 and a 1U fraction of
1.0 unclassified in an end-to-end run. Either signature now suffices, and the `basis` field names
which one fired. This is numbered 9.6 in the state tables above.

### 9.3 Mismatch tolerance, and what it costs

The small RNA layer runs on bowtie1 with `-v`, which caps at three mismatches. For 21 nt reads
that is consistent with the 90% identity choice in 10.4. For older, diverged families and for
diverged EVEs it will drop exactly the reads that distinguish a silenced family from a silent
one. **My call:** stay on bowtie1, and report the mapped fraction per candidate so that a
family with suspiciously low recovery is visible rather than silently called silent. A more
permissive aligner is a tenth external tool and should be a later decision, not a first one.

### 9.4 Multimapping

The largest single effect in the whole design, and it has no correct answer. TE families are
multicopy by definition, and the youngest, most active families have the most identical copies.
Unique-only assignment systematically undercounts exactly the families of interest. The
existing small RNA mapping already exposes this as a bowtie1 `-a` flag. **My call:** map to
family consensi with all-hits fractional weighting as the primary number, and report
unique-only counts in a parallel column as a sensitivity check. Both go in any figure.

### 9.5 Reference data needs a registry concept

`ExternalToolSpec` carries executables and a conda or brew package name and has no concept of a
reference database. This class needs Dfam, the RdRp HMM sets and RVDB-prot, roughly 10 to 20 GB
before any genome. **My call:** add a `ReferenceDataSpec` alongside `ExternalToolSpec`, with a
version, a checksum, a configured location outside the project directory, and a
download-and-verify job plus a manual-import path for an offline compute host. This is a
visible addition to the app's install page, not an implementation detail, which is why it is
here and not left to the builder.

### 9.6 The output key

**One row per candidate per small RNA group.** Groups already carry replicate counts, so every
reported abundance goes out as `n = <replicates>` with SEM, matching the rest of the project.
Two consequences that need saying:

1. The RNA layer and the small RNA layer appear in the same row, so each small RNA group needs
   a declared RNA-seq counterpart. **My call:** a group-correspondence setting on pages 3 and 4,
   defaulting to matching group names, rather than a new input file.
2. When two tissues of the same candidate land in different states, that is reported as two
   rows plus a cross-group flag. It is not a conflict between layers and should not be labelled
   as one.

---

## 10. Choices, not measurements

Every item changes results and none is determined by the data. Each is a visible parameter with
its default recorded in the run manifest, as other modules already do.

1. **Size windows.** 21 nt for siRNA and 24 to 29 for piRNA are *Drosophila* and *Aedes*
   conventions. **My call:** set them per run from the library's own global length distribution
   rather than hardcoding, and record what was chosen. For a beetle or a hemipteran the
   conventions may be wrong.
2. **Strand-balance thresholds.** The 0.3 to 0.7 window in 7.3 is arbitrary. Report the
   continuous value alongside, and treat the threshold as a display choice.
3. **Multimapping assignment.** Resolved in 9.4, but it is a choice and the largest one.
4. **Identity threshold for "same as the genomic copy".** 90% is a choice. It sets how diverged
   an EVE can be and still be matched to its contig.
5. **RdRp HMM E-value.** 1e-5 follows the RdRpCATCH paper's own recommendation; below 1e-9 when
   minimising false positives matters more than sensitivity.
6. **Ping-pong z-score cutoff.** The z-score against a shuffled null is a measurement. The
   cutoff for calling it significant is a choice.
7. **Burden of proof for integration.** The junction rule in 7.2 is deliberately conservative
   and will miss real EVEs in repeat-rich regions where no unique flank exists.
8. **Tissue pooling.** Pooling silently changes every size fraction.
9. **The qualitative terms in the state tables.** `rna_breadth` "high", `size_frac_21`
   "dominant", `srna_cpm` "near zero", `u1_bias` "present", a "sharp" peak. **My call:**
   version one uses documented constants for all of these, recorded in the manifest, and keeps
   within-sample nulls only for the two places they are cheap: strand balance, and the
   `srna_cpm` against `rna_depth_cpm` regression in 8.3. Both need only the candidate set
   itself. Deriving a null for each of the others requires a host mRNA reference set, which is
   open question 2.

---

## 11. Validation

The state machines in 7.3 and 8.2 are the product, and most of their conditions are
qualitative. Shipping them untested means thresholds tuned on whatever sample they first run
on. **My call:** build a small evaluation fixture alongside the code rather than after it, with
two positive controls:

- *Aedes aegypti*, which has a catalogued EVE repertoire, annotated piRNA clusters and known
  circulating viruses, as the test of the EVE, cluster and replicating-virus states.
- The *B. tryoni* data behind the suppressed-RNAi state, as the test that the pipeline reaches
  that state rather than calling those viruses absent.

This is a real fraction of the build and cannot be retrofitted cheaply, so it belongs in the
plan from the start. Whether it is worth that fraction is a question for Doga, listed below.

---

## 12. What each call does and does not license

### 12.1 "Replicating exogenous RNA virus"

**Licenses:** a viral RNA is present in this sample; it is not in the assembly; it is
transcriptionally abundant; negative-strand coverage is present; and host Dicer processed it
into 21 nt siRNAs across both strands.

**Does not license:** that the virus replicates in the insect. Both-strand RNA coverage is also
produced by a virus replicating in a gut bacterium, a fungus or a parasitoid, by dsRNA in the
diet, and by library-prep antisense artefacts. The small RNA layer narrows this only to "host
Dicer encountered this dsRNA", which an ingested virus can also satisfy. No claim about
pathogenicity, fitness, tropism or novelty follows. Novelty needs phylogeny, out of scope.

### 12.2 "Endogenous viral element"

**Licenses:** a viral-derived sequence is integrated at a defined locus with host flanks on both
sides, and piRNA-size small RNA maps to it. In version one, without genomic reads, it licenses
only that the sequence is assembly-resident with flanking host sequence, which is weaker and is
labelled as such.

**Does not license:** that the EVE confers protection against any virus. On the arthropod-wide
evidence most EVEs are too diverged from described viruses to target them. Nor which cluster
the piRNAs come from, which needs unique-mapping evidence rather than consensus mapping.

### 12.3 "piRNA-silenced TE family"

**Licenses:** small RNA of piRNA size, with ping-pong and nucleotide-bias signatures, maps to
this family's consensus at an abundance above what the family's own expression predicts.

**Does not license:** that silencing controls copy number; that silencing is effective; or that
the family would mobilise without it. Those are hypotheses the data is consistent with, not
measurements.

### 12.4 "Transpositionally active"

Not offered. See 8.4.

---

## 13. What each tool needs that this project may not have

Checked against the bioconda channel on 2026-12-15, since the pipeline installs external tools
through conda and brew.

| Tool | bioconda | Platforms | Needs | Runtime |
|---|---|---|---|---|
| Earl Grey | 7.5.0 | linux-64, osx-64. **No osx-arm64** | Dfam, RMBlast, TRF. Bundles RepeatModeler and RepeatMasker | Days on a 500 Mb to 1 Gb insect genome at 16 to 32 cores |
| RepeatModeler | 2.0.9 | linux-64, osx-64, noarch. **No osx-arm64** | same | 1 to 3 days, same scale |
| RepeatMasker | 4.2.4 | linux-64, osx-64, noarch | **Dfam (open) or RepBase (paid, no redistribution)**. Dfam only | Hours |
| TEsorter | 2.0.0 | noarch | `rexdb-metazoa`, not the plant default | Minutes |
| RdRpCATCH | 1.0.2 | noarch | HMM database, several GB. MMseqs2 plus RefSeq Riboviria for taxonomy | Minutes to hours per assembly |
| palmscan | 2.0.0 | **linux-64 only** | none | Seconds |
| DIAMOND | 2.2.9 | all four, incl. osx-arm64 | RVDB-prot or an nr viral subset, several GB | Minutes |
| SPAdes (rnaviral) | 4.3.0 | all four | 32 to 64 GB RAM for a host-depleted insect library | Hours |
| proTRAC | 2.4.2 | linux-64, osx-64, noarch | Perl. Genome-mapped small RNA | Minutes |
| unitas | 1.6.1 | linux-64, osx-64, noarch | Perl. Optional reference annotations | Minutes |
| Bowtie 1 | installed | all four | Correct aligner for 18 to 30 nt reads. The whole small RNA layer runs on what is already there | Minutes |

Three practical consequences:

1. **Apple Silicon is a hard blocker for the genome half.** Earl Grey, RepeatModeler,
   RepeatMasker and palmscan have no osx-arm64 build. If the Mac at
   `/Users/dogacedden/PycharmProjects/inci_pipeline` is Apple Silicon, those need Rosetta with
   an osx-64 environment, a Linux box, or a container. I could not check the architecture
   because the device was unreachable while this was written. It is a one-command check when it
   is back. proTRAC and unitas are Perl and fine either way.
2. **Repeat annotation does not belong on a laptop** regardless of architecture, which is the
   other half of the version-one import decision in section 6.
3. **10 to 20 GB of reference data**, handled by the registry concept in 9.5.

---

## 14. How it fits the existing app

One new `InputSpec`, four new `ModuleSpec` entries, one new `ModuleGroup`, additions to
`EXTERNAL_TOOLS`, and the new `ReferenceDataSpec`. Nothing existing changes behaviour.

- **New input:** `genome`. `transcriptome` is the current generic reference slot and could be
  reused, but a separate key is worth it because the genome half needs different index-building
  and mapping defaults.
- **New group:** `ModuleGroup("Viral and Transposon Defence", ("viral-transcript-id",
  "transposon-id", "viral-sirna-id", "pirna-id"))`.
- **Shared internal module:** the scoring library behind pages 3 and 4. Not a page.

**What is reused rather than rewritten.** Read trimming, grouping, CPM denominators, replicate
handling, control-reference filtering, low-complexity flagging, bowtie index building and
`parse_srna_sam` all stay as they are. The new code is the candidate-builders, the scoring
library, and two state machines.

---

## 15. Open questions

In order of how much they change the design. The first two change it most.

1. **Are genomic reads available, or only the assembly?** The integration test in 7.2 needs
   reads, a DNA aligner and split-read logic, none of which exist yet. Without them the EVE call
   degrades to "assembly-resident", which is weak enough that I would rather report it as such.
   With them, the junction caller is a substantial component of its own. If long reads exist,
   the test is much easier. This is the single most consequential answer.
2. **What host annotation exists besides the assembly?** A GFF or CDS set, a miRNA annotation
   to mask, and something to define "unique single-copy host sequence". If these exist, they
   are joins. If not, each becomes a derivation step with its own tools and failure modes, the
   mandatory filters in 8.5 are not deliverable in version one, and the within-sample nulls in
   10.9 stay restricted to the two cheap ones. This is the largest hidden scope item.
3. **Which species, and is there an existing TE library for it or a close relative?** Decides
   whether page 2 imports a library, which is version one as designed, or has to build one.
4. **Which tissue and stage are the small RNA libraries from, and is it the same tissue as the
   RNA-seq?** The siRNA to piRNA balance differs between soma and germline, and the *B. tryoni*
   work found the siRNA response weaker in ovaries. If the two library types come from different
   tissues, layers two and three are not strictly comparable and the output has to say so.
5. **Which stranded library kit?** Not just whether the RNA-seq is stranded. The existing code
   derives sense and antisense from SAM flag 16 alone, which is wrong for a dUTP paired-end
   library without knowing the protocol. `rna_sense_frac` and the negative-strand replication
   evidence in 7.3 both depend on getting this right.
6. **Is the assembly built from the same individuals as the RNA-seq?** If yes, it almost
   certainly contains any abundant virus, and 7.2 becomes the central problem rather than an
   edge case.
7. **Is the validation fixture in section 11 worth building?** It is a real fraction of the
   effort and cannot be retrofitted cheaply, so the answer is needed before the plan, not after.
8. **Where does the heavy compute run, and does that host have outbound network?** Ties to
   questions 3 and to the download path in 9.5.
9. **Are DNA viruses wanted later?** Scoped out of version one. They need a separate rule set,
   since replication is not indicated by negative-strand RNA and their siRNAs arise largely from
   convergent transcription, giving patchy rather than even coverage.
