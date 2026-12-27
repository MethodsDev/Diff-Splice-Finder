# Diff-Splice-Finder

**Intron-focused differential splicing analysis for bulk RNA-seq**

A robust pipeline for detecting differential intron usage in bulk RNA-seq data.
Each intron is tested against a local splice-plus-retained depth denominator with
a DEXSeq focal-versus-other interaction model (the default); edgeR engines are
also available.

## Overview

Diff-Splice-Finder identifies changes in splicing by testing **individual intron
usage relative to a selected depth denominator**, rather than absolute intron
counts. This approach:

- ✅ Works consistently across short and long-read technologies
- ✅ Separates splicing changes from expression changes
- ✅ Uses DEXSeq (default) or edgeR count models with selected depth denominators
- ✅ Tests each intron once without donor/acceptor clustering
- ✅ Requires minimal annotation (splice junctions define features)

## Key Concepts

### Selected Denominator Model

For each intron and sample, DSF uses a selected local read-depth denominator.
The default denominator is:

```
max_splice_plus_retained_depth =
    max(left_splice_depth + left_retained_depth,
        right_splice_depth + right_retained_depth)
```

Splice depths are sums of canonical intron counts sharing each splice-site
boundary. Retained depths are intron-interior coverage windows computed with
`samtools depth`, and by default begin 20 bases inside the intron.
PSI, delta PSI, and pre-test denominator filtering always use this
splice-plus-retained denominator. An optional gene-scoped model mode
(`splice_vs_rest`) extends the statistical denominator with gene-total junction
evidence; see [Offset Modes](#offset-modes) below.

The selected denominator is used by both supported statistical modes. In
`--stat_mode interaction` (the default), it is split into focal and other counts
for a DEXSeq usage model. In `--stat_mode offset`, it is instead supplied as a
fixed log-offset:

```
log(μ_i,s) = X_s × β_i + log(D_i,s)
```

where `D_i,s` is the selected depth denominator for intron `i` in sample `s`.

### How the Statistical Testing Works

#### The Core Problem

Raw intron junction counts mix splicing usage with local expression and
coverage. A junction can have more reads simply because the locus is more
deeply sequenced in one sample. DSF therefore tests each intron against a
selected denominator: local splice-site plus retained depth by default, or the
gene-scoped `splice_vs_rest` denominator when requested.

For each intron/sample pair, the model input is:

- `Y`: the focal intron junction count
- `D`: the selected denominator for that intron and sample
- `D - Y`: the remaining local/gene evidence not assigned to the focal intron

DSF supports two statistical modes over these same quantities:

- `--stat_mode interaction` (default) models focal counts against the "other"
  counts (`max(0, D - Y)`) in a DEXSeq-style design.
- `--stat_mode offset` uses `log(D)` as a fixed edgeR GLM offset.
  It requires `D >= 1` in every biological replicate and, by default, `D - Y > 0`
  in at least 25% of replicates. It never substitutes a pseudocount.

Both modes ask whether focal intron usage changes between groups after
accounting for the selected denominator. They differ in the model parameter and
therefore in the interpretation of `logFC`.

#### Why the Denominator Matters

Consider one intron:
- **Condition 1**: 20 junction reads, 100 reads of selected local depth
- **Condition 2**: 40 junction reads, 400 reads of selected local depth

The raw junction count doubled, but usage relative to the selected denominator
fell from 20% to 10%. DSF's statistical modes are designed to model that usage
change instead of treating the raw count increase as higher intron usage.

#### Offset Statistical Mode

In `--stat_mode offset`, edgeR uses a negative binomial generalized linear
model (GLM) with the log-transformed selected denominator supplied as a fixed
offset:

```
log(expected intron count) = group effect + log(selected denominator)
```

Because the offset is on the log scale, it is equivalent to a multiplier on the
count scale:

```
expected intron count = selected denominator x exp(group effect)
```

You can think of the model as comparing:

```
log(intron count) - log(selected denominator)
= log(intron count / selected denominator)
```

In this mode, `logFC` is an **offset-adjusted intron usage log fold-change**,
not a raw intron-count fold-change and not a whole-gene expression fold-change.
A rough intuition in `splice_plus_retained` mode is:

```
logFC ~= log2(mean reported PSI in group A / mean reported PSI in group B)
```

However, the edgeR `logFC` is model-based: it uses counts, replicate structure,
dispersion estimates, and the GLM offset. A direct PSI ratio is a simple ratio
of summary PSI values and can be unstable when the denominator PSI is near zero.

#### Interaction Statistical Mode

In `--stat_mode interaction`, DSF creates focal/other evidence per intron and
sample:

- focal: `Y`
- other: `max(0, D - Y)`

The interaction mode can run with either `--intx_engine DEXSeq` (default) or
`--intx_engine edgeR`. Both engines test a group-by-feature-type interaction;
the difference is the statistical implementation.

With `--intx_engine edgeR`, DSF builds a doubled count matrix and fits:

```
design: ~ sample_id + exon_type + group:exon_type
```

The `sample_id` term blocks on each original sample, and the interaction term
tests whether the focal/other ratio differs between groups.

For a step-by-step walkthrough of the interaction model, its coefficients and a
worked example, see
[docs/DEXSeq_Interaction_Model_Walkthrough.md](docs/DEXSeq_Interaction_Model_Walkthrough.md).

Both engines estimate DESeq2 median-ratio size factors from the undoubled focal
count matrix. Each biological sample's factor is then shared by its focal and
other observations. The edgeR implementation calculates these factors directly;
it does not run DEXSeq or estimate normalization from the pseudo-library totals.

With `--intx_engine DEXSeq`, DSF passes focal counts and "other" counts to the
DEXSeq package as `countData` and `alternativeCountData`, then runs the DEXSeq
size-factor, dispersion and LRT workflow. DEXSeq's own fold-change estimation is
not used; `logFC` is the empirical log2 odds ratio below. If DESeq2 cannot fit a
dispersion trend (all gene-wise estimates near the minimum, as with very few
introns), the gene-wise dispersion estimates are used and a warning is printed.
In the simulation benchmark, the DEXSeq engine gave about 8 points more recall
than the edgeR interaction engine at a slightly higher observed FDP, which is
why it is the default.

In this mode, `logFC` is a log2 focal/other odds-ratio change:

```
logFC = log2((focal_A / other_A) / (focal_B / other_B))
```

This is usually larger in magnitude than the offset-mode `logFC` for the same
absolute PSI shift when baseline PSI is high. Use `delta_PSI` as the common
PSI-scale effect size across both statistical modes.

#### How to Interpret `delta_PSI`

`delta_PSI` is computed from the splice-plus-retained denominator before
statistical testing in both offset modes:

```
delta_PSI = mean PSI in group A - mean PSI in group B
```

It measures the absolute change in usage proportion. In offset mode, `logFC`
measures a relative, model-estimated fold change in usage proportion; in
interaction mode, `logFC` measures a focal/other odds-ratio change. Because the
two modes use different `logFC` scales, `delta_PSI` is the easiest effect size
to compare across modes.

For offset statistical mode with `--offset_mode splice_plus_retained`,
`delta_PSI` and `logFC` are linked by the baseline PSI:

```
delta_PSI = PSI_control * (2^logFC - 1)
```

So you can convert between them only with the baseline control PSI, and neither
can be derived from the other alone. See
[docs/PSI_and_logFC.md](docs/PSI_and_logFC.md) for the derivation and worked examples.

#### The Statistical Test

For each intron, DSF:
1. **Estimates dispersion** (biological variability between replicates)
2. **Fits the selected model**
   - `interaction --intx_engine DEXSeq` (default): DEXSeq focal/other model using `alternativeCountData`
   - `interaction --intx_engine edgeR`: stacked focal/other NB model with a group-by-exon-type interaction
   - `offset`: edgeR quasi-likelihood NB GLM with a fixed log-denominator offset
3. **Tests the null hypothesis**: no difference in intron usage between groups
   - `interaction`: likelihood-ratio test on the interaction term
   - `offset`: quasi-likelihood F-test on the group coefficient
4. **Computes p-values** from the selected test
5. **Adjusts for multiple testing over the prefiltered test set** → FDR (False Discovery Rate)

#### What Makes an Intron "Significant"?

You need **both**:
- **FDR < 0.05** (statistically reliable, accounting for testing thousands of introns)
- **|logFC| ≥ threshold** (biologically meaningful effect size)
- The intron must have passed the pre-test `--min_delta_psi` filter if enabled (off by default)

An intron with FDR=0.001 but logFC=0.1 might be statistically significant but biologically uninteresting (only 7% change in proportion).

#### Why This Approach Works

Traditional differential expression tools (like analyzing total gene counts) would fail here because:
- They'd detect changes even when **total splicing stays the same** but switching occurs
- They'd miss changes when **expression increases** but one intron's proportion drops

Both statistical modes focus the test on **intron usage changes** rather than
raw abundance changes, giving you a clean answer to: "Did this intron's usage
relative to its selected model denominator change between conditions?"

## Installation

### Requirements

**Python 3.7+** with packages:
```bash
pip install pandas numpy scipy statsmodels pysam
```

**R 4.0+** with Bioconductor (DEXSeq is needed for the default engine):
```R
install.packages("BiocManager")
BiocManager::install(c("DEXSeq", "edgeR"))
install.packages("optparse")
```

For `--sva`, also install:
```R
BiocManager::install("sva")
```

For the gene-level DEXSeq-like plotting utility, also install:
```R
install.packages(c("dplyr", "tidyr", "readr", "stringr", "tibble", "ggplot2", "patchwork", "ggrepel"))
BiocManager::install("rtracklayer")
```

### Clone Repository
```bash
git clone https://github.com/MethodsDev/Diff-Splice-Finder.git
cd Diff-Splice-Finder
chmod +x DSF.py
chmod +x util/*.py
chmod +x util/*.R
chmod +x examples/*.sh
```

## Quick Start

### 1. Count Introns from BAM Files
```bash
# For each sample
python3 util/count_introns_from_bam.py \
    --genome_fa reference.fa \
    --bam sample1.bam > sample1.introns

# Build count and depth denominator matrices
python3 util/build_intron_count_matrix.py \
    --intron_files sample*.introns \
    --output_matrix intron_counts.matrix
    
# Optional: Compress matrix to save space (gzipped files are supported)
gzip intron_counts.matrix
```

When the `.introns` files contain depth columns, the matrix builder also writes
column-specific denominator matrices such as
`intron_counts.max_adjacent_depth.matrix` and
`intron_counts.max_splice_plus_retained_depth.matrix`.
The `splice_plus_retained` analysis mode uses
`intron_counts.max_splice_plus_retained_depth.matrix`.

For complete depth denominators across all samples, run
`count_introns_from_bam.py` with a shared target intron list once that list is
known:

```bash
python3 util/count_introns_from_bam.py \
    --genome_fa reference.fa \
    --bam sample1.bam \
    --target_introns intron_counts.matrix > sample1.targeted.introns
```

For strand-specific depth denominators, add
`--site_depth_strand_mode F`, `R`, `FR`, or `RF`. The default is
`unstranded`.

Retained-depth windows skip the first `--retained_depth_inner_offset` intronic
bases at each splice boundary before measuring intron-body depth. The default
inner offset is `20`; the retained window width defaults to
`--site_depth_window_radius` unless `--retained_depth_window_radius` is set.

Stranded mode applies to the **depth denominator**. Junction counts are
discovered from split alignments without an explicit read-orientation filter;
for canonical splice motifs, the intron strand is inferred from the reference
dinucleotides. This is usually sufficient for the junction numerator, while the
stranded depth mode prevents antisense/local-coverage contamination in the
denominator. Use `unstranded` for unstranded libraries.

When the intron-counting WDL is run with a stranded mode, it also returns
`*.transcript_plus.bam(.bai)` and `*.transcript_minus.bam(.bai)` files.

To count a cohort in two passes, as `DSF.py` does, run the WDL once per sample
with `counts_only = true` (junction counts only), build the discovery matrix
from those files, then run it again with `target_introns` set to that matrix and
`intron_counts` set to the sample's discovery output (`.gz` is fine). The second
pass then reads the BAM only for the depth columns. The task's `cpu` input sets
`--cpu` (contigs counted in parallel).

**Note**: The pipeline automatically handles gzipped input files (`.gz` extension).

### 2. Create Sample Metadata
```tsv
sample_id	group
sample1	perturb
sample2	perturb
sample3	control
sample4	control
```

**Sample Subsetting:** The pipeline supports analyzing a subset of samples from your count matrix. Simply include only the samples you want to analyze in your metadata file. The pipeline will automatically filter the count and offset matrices to match. This is useful for:
- Comparing specific conditions from a larger dataset
- Excluding outlier samples
- Focusing on particular experimental contrasts

For example, if your count matrix has 50 samples but you only want to compare 10 of them, just list those 10 samples in your metadata file.

### 3. Run Differential Splicing Analysis
```bash
python3 DSF.py \
    --matrix intron_counts.matrix \
    --offset_matrix intron_counts.max_splice_plus_retained_depth.matrix \
    --samples sample_metadata.tsv \
    --output_dir results \
    --contrast "perturb,control"
```

That's it! Results are in `results/` directory.

### Alternative: Count BAMs During the Pipeline

Instead of providing count and denominator matrices, `DSF.py`
can start from a BAM manifest:

```tsv
sample_type	replicate_id	bam_file
perturb	perturb_1	/path/to/perturb_1.bam
perturb	perturb_2	/path/to/perturb_2.bam
control	control_1	/path/to/control_1.bam
control	control_2	/path/to/control_2.bam
```

Then run:

```bash
python3 DSF.py \
    --samples samples.tsv \
    --genome_fa reference.fa \
    --output_dir results \
    --contrast "perturb,control" \
    --site_depth_strand_mode RF
```

In this mode the pipeline writes intermediate matrices under
`results/workdir/bam_inputs/`. If `--site_depth_strand_mode` is omitted, depth
denominators are computed as unstranded.

### Offset Modes

The default mode uses splice-site boundary depth (splice counts + intron-body
retained depth):

```bash
--offset_mode splice_plus_retained   # default
```

A gene-scoped alternative adds gene-total junction evidence to the denominator:

```bash
--offset_mode splice_vs_rest \
--gtf annotation.gtf
```

For repeated fits of the same matrix, build the gene annotations once:

```bash
python3 util/build_intron_annotations.py \
    --matrix intron_counts.matrix \
    --gtf annotation.gtf \
    --output intron_annotations.tsv

python3 DSF.py \
    ... \
    --gtf annotation.gtf \
    --intron_annotations intron_annotations.tsv
```

The builder uses exact transcript membership for known GTF introns and a
chromosome- and strand-specific interval tree for novel introns. DSF requires
the artifact to contain each matrix intron exactly once in matrix row order.
The builder reads the matrix and writes the annotation table as streams, so its
memory use does not grow with the number of matrix rows.

`splice_vs_rest` computes `D = gene_total_junction_count + max(0, D^spr - Y_i)`,
combining all intron counts in the gene with the local spr remainder (competing
site splices and retained depth). Introns with no gene assignment fall back to
`splice_plus_retained` automatically.

Both modes use `max_splice_plus_retained_depth.matrix` as `--offset_matrix`.
The `splice_vs_rest` transformation uses gene assignments parsed from the GTF
or supplied through a validated `--intron_annotations` artifact.

### Statistical Modes

Two statistical modes are available via `--stat_mode`:

```bash
--stat_mode interaction   # default: focal/other interaction model
--stat_mode offset        # edgeR NB GLM with log-depth fixed offset
```

**`offset` mode**: The log-transformed denominator is supplied as a
fixed edgeR offset. With the SPR model denominator, `logFC` approximates
`log2(reported_PSI_A / reported_PSI_B)`; with SVR it describes change relative
to the gene-wide model denominator instead.

**`interaction` mode** (default): Tests focal counts against "other" counts
(`max(0, denominator - focal)`) by LRT. Choose the engine with `--intx_engine`:

```bash
--intx_engine DEXSeq   # default: DEXSeq package with alternativeCountData
--intx_engine edgeR    # edgeR stacked NB interaction model
```

Both interaction engines report `logFC` as a log2 focal/other odds-ratio-like
change, which is numerically larger than the offset-mode `logFC` for the same
PSI shift when baseline PSI is high. `delta_PSI` is unaffected by
`--stat_mode` and remains the PSI-scale effect size.

### Resume on Crash

The pipeline automatically resumes where it left off if interrupted:

```bash
# Run pipeline
python3 DSF.py ...

# If it crashes or is interrupted, just rerun the same command
python3 DSF.py ...
# Will skip completed steps and resume

# To force complete rerun from scratch:
python3 DSF.py ... --force_rerun
```

The pipeline checks for existing output files and skips completed steps, saving time and avoiding redundant computation.

## Gene-Level Visualization

You can generate a gene-centric PDF view of intron results with transcript structure and per-group mean logCPM:

```bash
Rscript util/plot_intron_dexseq_like.R \
    --output_dir results \
    --gene RPL3 \
    --gtf annotation.gtf \
    --contrast perturb_vs_control \
    --output results/RPL3_perturb_vs_control_intron_DEXseq_like.pdf
```

Notes:
- The script expects the PSI-enhanced results file, typically `results/workdir/edgeR_results.intron_results_with_psi.tsv`.
- If your results contain multiple contrasts, pass `--contrast`. It accepts either `GroupA_vs_GroupB` or the pipeline contrast syntax `GroupA,GroupB1;GroupB2`.
- If `gene_name` is absent from the results, the script falls back to selecting introns by overlap with the target gene locus from the GTF.
- Add `--use_fitted_logcpm` to plot fitted rather than observed mean logCPM values.

## Detailed Workflow

### Step-by-Step Pipeline

The main script orchestrates these steps:

1. **Load count and splice-plus-retained denominator matrices**
   - Count matrix rows are introns
   - Offset matrix has the same introns and samples
   - Offsets are raw denominators, not log-transformed

2. **Annotate introns** (if GTF provided)
   - Maps introns to gene names
   - Marks known vs novel intron status

3. **Filter low-confidence features before statistical testing**
   - Keep canonical splice sites only (GT-AG, GC-AG, AT-AC)
   - Filter introns with insufficient read support
   - Filter introns with insufficient splice-plus-retained denominator support
   - Filter introns whose alternative is not observed in at least two samples (alternative-observed filter:
     denominator minus the intron's own count, i.e. competing splices plus retained reads, at least
     `--min_other_depth` (1) reads in at least `--min_other_samples` (2) samples), mirroring the requirement that
     the junction itself is seen in at least two samples
   - Testability filter (`--testable_filter tarone`): drop introns that could not reach significance under any
     assignment of samples to groups, given only their pooled junction and alternative reads (Tarone 1990, Biometrics
     46:515-522; Gilbert 2005, JRSS-C 54:143). The most extreme split puts all junction reads in one group and all
     alternative reads in the other; its binomial likelihood-ratio statistic gives a minimum attainable p-value
     p_min. The testable set is the K introns with p_min <= alpha/K, K the smallest k with
     #{p_min <= alpha/k} <= k (`--tarone_alpha`, 0.05); BH is applied to those K
   - All pre-test filters use only label-blind summaries (totals and per-sample presence), so they reduce the
     multiple-testing burden without biasing the test
   - Compute splice-plus-retained PSI; optionally filter by minimum `|delta_PSI|` (off by default)

4. **Prepare model inputs**
   - Creates count, offset, and annotation files
   - Log-transform selected denominators for GLM

5. **Run statistical analysis** (controlled by `--stat_mode`)
   - `interaction --intx_engine DEXSeq` (default): DEXSeq focal/other LRT using `alternativeCountData`
   - `interaction --intx_engine edgeR`: doubled focal/other count matrix, edgeR LRT
   - `offset`: edgeR NB QL GLM with log-depth fixed offset
   - Tests intron usage proportions, not expression
   - Each intron tested once

6. **Add PSI values to results**
   - Merges PSI values with model results
   - Reports model FDR over the prefiltered tested intron set
   - Does not recompute FDR after statistical testing

### Running Individual Modules

The main pipeline is the recommended interface. Matrix mode consumes existing
count and offset matrices; BAMs are only used in BAM-manifest mode.

Useful lower-level steps are:

```bash
# Run edgeR on prepared matrices
Rscript util/run_edgeR_analysis.R \
    --counts edgeR_input.counts.tsv \
    --offsets edgeR_input.offsets.tsv \
    --annotations edgeR_input.annotations.tsv \
    --samples sample_metadata.tsv \
    --output results \
    --contrast "perturb,control"

# Compute PSI summaries from prepared matrices
python3 util/compute_psi.py \
    --counts edgeR_input.counts.tsv \
    --annotations edgeR_input.annotations.tsv \
    --samples sample_metadata.tsv \
    --results results.intron_results.tsv \
    --output results_with_psi.tsv
```

## Output Files

### Key Results Files

**Intron-level results:**
- `edgeR_results.all.tsv` - All tested introns with model statistics and PSI values
- `edgeR_results.significant_introns.tsv` - Significant introns among the prefiltered tested set, using model FDR and the configured `--min_logFC`.

**Intermediate files:**
- `workdir/introns_filtered.tsv` - Counts and annotations after count, denominator-depth, alternative-observed and delta-PSI prefilters
- `workdir/site_depth_offsets.filtered.tsv` - Filtered raw model denominators (SVR in `splice_vs_rest` mode)
- `workdir/edgeR_input.counts.tsv` - Filtered count matrix used by the statistical model
- `workdir/edgeR_input.offsets.tsv` - Log-transformed selected denominators used by offset mode
- `workdir/edgeR_input.annotations.tsv` - Intron annotations used by the statistical model
- `workdir/edgeR_results.intron_results.tsv` - Raw model output before PSI columns are added
- `workdir/psi.psi_values.tsv` - Per-sample PSI values, group means, and delta PSI

**Diagnostics:**
- `workdir/edgeR_results.diagnostics.pdf` - BCV, dispersion, MA, volcano plots

### Result Interpretation

**Intron-level columns:**
- `intron_id`: Intron coordinates and splice sites (chr:start-end^splice_pair^flag)
- `chr`, `start`, `end`, `strand`, `donor`, `acceptor`: Parsed intron coordinates
- `splice_pair`, `splice_flag`: Splice motif and canonical flag
- `offset_mode`: selected offset mode (`splice_plus_retained` or `splice_vs_rest`)
- `model_denominator_mode`: denominator requested for statistical modeling
- `psi_denominator_mode`: always `splice_plus_retained`
- `offset_source`: denominator source; `splice_vs_rest` introns without a gene assignment show `splice_plus_retained`
- `stat_mode`: statistical mode used (`offset` or `interaction`)
- `intx_engine`: interaction engine used (`edgeR` or `DEXSeq`; present in interaction-mode results)
- `gene_name`: Gene name (if GTF provided)
- `intron_status`: known/novel (if GTF provided)
- `logFC`: Model-based log2 effect size.
  In **offset mode**: model-denominator-adjusted log fold-change. It approximates
  `log2(reported_PSI_A / reported_PSI_B)` only in `splice_plus_retained` mode.
  In **interaction mode**: log2 focal/other odds-ratio-like change. With an SPR
  model denominator, it is larger in magnitude than offset logFC for the same
  PSI shift when baseline PSI is high.
  Positive = increased usage in the first group of the contrast.
- `logCPM`: Average log2 counts per million (focal pseudo-samples in interaction mode)
- `F` / `LR`: F-statistic (offset mode QL F-test) or likelihood-ratio statistic (interaction mode LRT)
- `PValue`: p-value from the selected statistical test
- `FDR`: Benjamini-Hochberg adjusted p-value over introns that passed pre-test filters
- `*_mean_PSI`: Mean PSI in each group (if PSI computed)
- `delta_PSI`: Difference in mean PSI between groups (if PSI computed)

**Important notes:**
- Each canonical intron is tested **once** with the selected denominator
- In **offset mode**, `logFC` represents relative change after accounting for the selected model denominator; it approximates `log2(reported_PSI_A/reported_PSI_B)` only in `splice_plus_retained` mode
- In **interaction mode**, `logFC` is a log2 odds ratio; use `delta_PSI` as the PSI-scale effect size regardless of stat mode
- `--min_delta_psi` (off by default) is applied before statistical testing, so FDR is not recomputed after results are generated. A pre-test `|delta_PSI|` filter selects introns on the same data that are then tested, which inflates small p-values on null comparisons; filter on `delta_PSI` after testing instead

## Parameter Tuning

### Default Parameters (recommended)
```bash
--stat_mode interaction --intx_engine DEXSeq \
--min_intron_count 10 \
--min_intron_samples 2 \
--min_offset_depth 5 \
--min_offset_samples 2 \
--min_other_depth 1 \
--min_other_samples 2 \
--testable_filter tarone \
--tarone_alpha 0.05 \
--min_delta_psi 0
```

These defaults were chosen by a filter sweep over simulated paired-end, mate-1 and
PacBio data, simulated null splits and TDP-43 knockdown data (short and long
reads). They apply to both short and long reads; no separate long-read setting is
needed. To reproduce 0.0.7, set `--min_other_depth 0 --testable_filter none`; to reproduce 0.0.8,
`--min_other_depth 5 --testable_filter none`. A per-sample magnitude threshold on the alternative (0.0.8's
`--min_other_depth 5`) selects introns whose alternative reads are concentrated in few samples, which raised the
share of small p-values on null splits; the default requires presence only and leaves magnitude to the
testability filter, which uses pooled totals.

### For Conservative Analysis (fewer false positives)
```bash
--min_intron_count 20 \
--min_offset_depth 50 \
--min_logFC 1.0 \
--fdr_threshold 0.01
```

See [examples/PARAMETER_GUIDE.md](examples/PARAMETER_GUIDE.md) for detailed guidance.

## Example Analyses

### Basic Analysis
```bash
./examples/run_example_analysis.sh
```

### With Batch Correction
```bash
./examples/run_with_batch_correction.sh
```

Run one explicit contrast per invocation:

```bash
python3 DSF.py \
    --matrix data/intron_counts.matrix \
    --offset_matrix data/intron_counts.max_splice_plus_retained_depth.matrix \
    --samples examples/sample_metadata.tsv \
    --output_dir results/perturb_vs_control \
    --contrast perturb,control \
    --offset_mode splice_plus_retained
```

### Custom Parameters
```bash
python3 DSF.py \
    --matrix data/intron_counts.matrix \
    --offset_matrix data/intron_counts.max_splice_plus_retained_depth.matrix \
    --samples examples/sample_metadata.tsv \
    --output_dir results/custom \
    --min_intron_count 20 \
    --min_offset_depth 30 \
    --min_logFC 0.5 \
    --fdr_threshold 0.05 \
    --contrast perturb,control \
    --offset_mode splice_plus_retained \
    --batch_col batch
```

## Known covariates and surrogate variables (DEXSeq engine)

With `--stat_mode interaction --intx_engine DEXSeq`, DSF can adjust the test for sample-level covariates. Each
covariate `c` is added to both models as `c:exon`, so it absorbs covariate-driven changes in an intron's
focal/other ratio:

```
full:    ~ sample + exon + c1:exon + ... + sv1:exon + ... + condition:exon
reduced: ~ sample + exon + c1:exon + ... + sv1:exon + ...
```

- `--covariate_cols batch,rin`: columns of the sample sheet. Text columns are factors; numeric columns are
  continuous (centred). `--batch_col` still works and is treated as one more covariate.
- `--sva auto` (or an integer): surrogate variables (Leek & Storey 2007) are estimated with the `sva` R package
  on the filtered introns' focal-vs-other log-odds, `log2((Y + 0.5) / (O + 0.5))`, with condition plus any known
  covariates as the model of interest and the known covariates alone as the null model. `auto` uses
  `sva::num.sv(method = "be")`. The number is capped so that at least one residual degree of freedom remains,
  and surrogate variables whose correlation with condition is at least `--sva_max_cor` (default 0.8) are dropped.
  The estimated variables are written to `<workdir>/edgeR_results.surrogate_variables.tsv`. Needs the `sva`
  Bioconductor package.

Example, with a processing-date column in the sample sheet:

```bash
python3 DSF.py --matrix intron_counts.matrix \
    --offset_matrix intron_counts.max_splice_plus_retained_depth.matrix \
    --samples samples.tsv --output_dir out --contrast kd,ctrl \
    --stat_mode interaction --intx_engine DEXSeq \
    --covariate_cols batch --sva auto
```

## Single-cell / single-nucleus mode (`--single_cell`)

`--single_cell` runs DSF on UMI data from barcoded single-cell or single-nucleus
libraries (for example 10x or Kinnex long reads). Cells are pooled into one
pseudobulk per sample and cell group, and each cell group is analysed
separately, with samples (donors) as the replicates. The statistical back end is
the same matrix pipeline as bulk mode.

### Inputs

`--samples` lists one row per sample. It holds `sample_id`, the contrast column
(`--group_col`, default `group`), any covariates, and exactly one input column:

| column | input |
|---|---|
| `bam_file` | BAM with cell-barcode and UMI tags (`--barcode_tag`, `--umi_tag`; e.g. `CB`/`UB`, or `CB`/`XM` for Kinnex) |
| `read_table` | per-read TSV(.gz): barcode and UMI columns named like the tags, `chrom`, `start`, `end` (1-based, inclusive), `introns` (`a-b;c-d`, first and last intron base), optional `mapq`, and either `strand` or minimap2 `reverse` + `ts`. Several tables can be joined with `;`; when they carry a `read` column, a read keeps the row of the first table it appears in |
| `junction_table` | UMI-collapsed per-barcode junction counts: `chrom`, `start`, `end`, `strand`, barcode column, `n_umi` |

`--cell_groups` is a TSV with `sample_id`, `barcode`, `cell_group`. Only listed
barcodes are used. `--genome_fa` is required for splice motifs.

### Counting and denominators

* One molecule = (sample, barcode, UMI). A junction (N gap >= `--sc_min_intron_length`, default 30) is counted once per molecule. Reads need MAPQ >= `--sc_min_mapq` (default 1).
* With a transcript strand (`--sc_read_strand minimap2_ts`, the default: alignment orientation, flipped when `ts:A:-`), a canonical intron counts only the molecules whose read strand matches its motif strand.
* A pseudobulk enters a cell group's analysis only with >= `--min_cells_per_pseudobulk` cells (default 50).
* The denominator is DSF's local depth, `D = max(S_L, S_R)`. Here `S_L` and `S_R` are the molecule counts of the canonical introns sharing the intron's left or right coordinate on the same strand, the intron included. Introns with fewer than `--min_competitor_count` molecules in total do not add to other introns' site depth.
* `--sc_retention` (off by default; needs `bam_file` or `read_table` input) adds UMI-aware retained molecules, `D = max(S_L + R_L, S_R + R_R)`. `R` counts the distinct molecules whose aligned block runs from the exon across the splice site into DSF's retained window (10 nt starting 20 nt inside the intron), excluding molecules spliced at that site. It is the molecule-level counterpart of DSF's maximum per-base depth in that window, and it is unstranded.
* `--require_annotated_end` (with `--gtf`) tests only introns with at least one end at an annotated splice site. Competitors can still be any observed canonical intron.

### Engines, filters and multiple testing

The single-cell defaults differ from the bulk defaults, which stay unchanged. Each of them applies only when the option is not given on the command line:

| option | `--single_cell` default | bulk default |
|---|---|---|
| `--intx_engine` | `betabinom` | `DEXSeq` |
| `--min_intron_count` | 3 | 10 |
| `--min_intron_samples` | 1 | 2 |
| `--min_offset_depth` | 1 | 5 |
| `--min_offset_samples` | 3 | 2 |

All of these filters are label-free. The bulk defaults would drop sparse UMI events, for example a cryptic junction seen as 8 molecules in three donors.

`betabinom` fits a penalised beta-binomial GLM per intron.

* The model is `Y ~ BetaBinomial(D, mu, rho)` with `logit(mu) = b0 + b1 * group`, and one overdispersion shared by the samples.
* A weak ridge prior `N(0, 10^2)` on the log-odds keeps the fit finite when one group has no junction molecules, and the effect is tested by a likelihood-ratio test.
* It is two-sided by default; `--bb_alternative greater` tests group1 > group2.
* `--bb_min_samples` (default 3) sets the minimum number of covered samples per group.
* Introns with no alternative count anywhere (PSI 1 in every sample) are reported as untestable.
* It also works in bulk interaction mode.

DEXSeq remains available (`--intx_engine DEXSeq`), but on sparse UMI pseudobulks its p-values are conservative. In that regime its dispersion trend is dominated by introns seen in a few donors. The parametric trend fit fails, so a local fit is substituted, and about 10% of p-values sit at 1. Under donor-label permutation, far fewer than 5% of p-values fell below 0.05, and introns with zero molecules in one group lose most of their power.

Two options restrict and stratify the tests.

* `--test_novel_only` (with `--gtf`) tests only introns absent from the annotation. Annotated introns still count in site depth.
* `--fdr_strata strata.tsv` (columns `chrom`, `start`, `end`, `stratum`) replaces FDR by Benjamini–Hochberg within a priori strata, applied within each cell group. An example stratum is a published catalog of cryptic junctions; introns not listed form the stratum `other`. The unstratified value is kept as `FDR_unstratified`.

This option works in every mode.

The alternative-observed filter (`--min_other_depth`, `--min_other_samples`, `--min_other_total`) and the
Tarone testability filter (`--testable_filter`) apply in single-cell mode too, with their bulk defaults, on
the pseudobulks of each cell group.

### Example

```bash
python3 DSF.py --single_cell \
    --samples samples.tsv --cell_groups cell_groups.tsv \
    --barcode_tag CB --umi_tag XM \
    --genome_fa genome.fa --gtf genes.gtf \
    --output_dir sc_out --contrast FTLD,Healthy \
    --bb_alternative greater --test_novel_only --require_annotated_end \
    --fdr_strata catalog_strata.tsv \
    --min_cells_per_pseudobulk 50 --min_competitor_count 3 --cpu 8
```

### Within-specimen contrasts (one donor)

With one donor there are no biological replicates. `--replicates pseudo` (next section)
compares cell groups within the specimen: it deals each side's cells at random into
pseudo-replicates, runs `--single_cell` on them, repeats this over several seeds, and
reports an intron as stable when it is called under most seeds. `--shuffle_control`
gives the matching null control.

`util/sc_pseudoreplicate_stability.py` does the same for one contrast whose sides are
sets of labels (for example two sets of clusters); it uses the same split and merge code
and gives the same table for the same seeds. `--shuffle` gives the null control.

```bash
util/sc_pseudoreplicate_stability.py \
    --cell_labels clusters.tsv --barcode_col cell_barcode --label_col cluster \
    --group1 memCD4=0,5 --group2 naiveCD4=3,7 \
    --source_col junction_table --source sample.junctions.tsv.gz \
    --n_pseudoreps 3 --n_seeds 5 --min_stable_seeds 4 --min_abs_dpsi 0.2 \
    --output_dir out/memCD4_vs_naiveCD4 \
    -- --genome_fa genome.fa --gtf genes.gtf --barcode_tag CB --umi_tag XM
```

Pseudo-replicates measure cell-to-cell sampling noise only, so the p-values rank
introns within this specimen; they are not population-level inference. See
[docs/SINGLE_CELL_TRANSCRIPTOMICS.md](docs/SINGLE_CELL_TRANSCRIPTOMICS.md).

### Outputs

* `sc_results.all.tsv` and `sc_results.significant_introns.tsv` (all cell groups, with a `cell_group` column).
* `groups/<cell_group>/`, the usual DSF outputs for each cell group.
* `workdir/sc_inputs/` holds the build outputs:
  * `pseudobulk_junctions.tsv.gz`, `pseudobulk_cells.tsv` and, with retention, `pseudobulk_retention.tsv.gz`;
  * per group, `groups/<cell_group>/` with `intron_counts.matrix`, `denominators.matrix`, `sample_metadata.tsv` and `intron_flags.tsv`;
  * per group, `site_components.tsv.gz`, which gives `S_L`, `S_R`, `R_L`, `R_R`, `D` and the side the maximum picks, for every intron and sample.

See [docs/SINGLE_CELL_UMI_MODE.md](docs/SINGLE_CELL_UMI_MODE.md) for the definitions and a methods description.

## Pseudo-replicates and termini (`--replicates`, `--feature`)

Single-cell DSF has two replicate designs and two feature types:

| | introns (`--feature introns`, default) | termini (`--feature termini`) |
|---|---|---|
| donors as replicates (`--replicates donors`, default) | `--single_cell` | pseudobulk per sample x cell group, samples contrasted within each cell group |
| pseudo-replicates + seed stability (`--replicates pseudo`) | `--single_cell --replicates pseudo` | `--feature termini --replicates pseudo` |

### Pseudo-replicates

For one specimen, contrasts are pairs of cell groups: `--contrast A,B`, `--contrast 'A,B;C,D'`,
`--contrasts_file pairs.tsv` (one `group1<tab>group2` per line), or every pair (`--contrast all`, the
default). Groups with fewer than `--min_cells_per_group` cells (default 30) are not tested.

1. For each contrast and seed, the cells of each side are dealt at random into `--n_pseudoreps`
   pseudo-replicates (default 3), which are the replicates of the test.
2. This is repeated for `--n_seeds` seeds (default 5, starting at `--first_seed`).
3. A feature is stable in a contrast when its BH-adjusted p-value is below `--fdr_threshold` and
   |delta usage| (termini) or |delta PSI| (introns) is at least `--min_abs_delta`, in at least
   `--min_stable_seeds` seeds (default 4). Each seed is gated on its own delta (the usage of that seed's
   pseudo-replicates; for a shuffled twin, between the shuffled sides). `--min_abs_delta` defaults to 0.2 for
   termini and 0 for introns.

Multiple testing is Benjamini-Hochberg within each contrast and seed; there is no correction across contrasts.
Two controls run on the same data:

* `--shuffle_control` adds a shuffled-label twin of every contrast. The two sides' cells are pooled and dealt back at random with the original side sizes, with a new permutation per seed.
* `--null_split G1,G2,...` is a control run of its own. Each named group is halved at random (`--null_split_seed`, default 11, on the input's cell order), and the halves are tested against each other.

Both controls should give few or no stable features. Pseudo-replicates measure cell-to-cell sampling noise
only, so the calls rank features within the specimen; they are not population-level inference.

The two features deal cells differently.

* For introns, the pseudo-replicate deal is `util/sc_pseudoreps.py` `split_cells` (Python `random.Random(seed)`), as in `util/sc_pseudoreplicate_stability.py`. Each seed runs the donor-mode pipeline with the pseudo-replicates as samples, with the sides named `sideA` / `sideB` (cell-group names with `_` or a leading digit would break DSF's contrast naming).
* For termini with the beta-binomial engine, each contrast is dealt by a numpy generator seeded with a hash of `A|B|seed`. A pair therefore gets the same splits whether it is run alone or under `all`.
* For termini with the DEXSeq engine, every cell group is dealt once per seed (R `set.seed(seed)`, as LRAA's `site_usage_dexseq.R`), and shuffled twins are re-dealt from the pair's hash seed.

Intron inputs are the `--single_cell` inputs. `--samples` has one specimen row, and `--cell_groups` holds
`sample_id`, `barcode`, `cell_group`.

```bash
python3 DSF.py --single_cell --replicates pseudo \
    --samples specimen.tsv --cell_groups cell_groups.tsv \
    --contrast memCD4,naiveCD4 --shuffle_control --min_abs_delta 0.2 \
    --genome_fa genome.fa --gtf genes.gtf --barcode_tag CB --umi_tag XM \
    --output_dir pr_introns
```

Intron outputs:

* `stability.all.tsv`, `stability.stable_introns.tsv` and `stability.summary.tsv` cover all contrasts. Each has `contrast` and `control` (`none`, `shuffled`, `null_split`) columns, plus per seed `PValue_s<N>`, `FDR_s<N>`, `delta_PSI_s<N>` and `sig_s<N>`, and `n_seeds_tested`, `n_seeds_significant`, `median_FDR`, `median_delta_PSI` and `stable`.
* `contrasts/<A>_vs_<B>[.shuffled]/` holds the same tables for one contrast. Its `seed<N>/` subdirectories contain the split (`samples.tsv`, `cell_groups.tsv`) and the DSF output (`dsf/`). A rerun reuses finished seeds.

### Termini (TSS / PolyA sites)

DSF does not count read ends: the site molecule counts come from LRAA. Either input works:

| option | input |
|---|---|
| `--site_counts PREFIX` | LRAA `util/sc/site_usage/site_counts_from_lraa_support.py` output: `PREFIX.site_counts.mtx.gz` (sites x cells MatrixMarket, integer molecules), `PREFIX.sites.tsv.gz` (site id per row), `PREFIX.barcodes.tsv.gz` (`barcode<tab>cell group` per column, no header); site table `PREFIX.sites.tsv` unless `--site_table` is given |
| `--site_sparse PREFIX` | LRAA `util/sc/site_read_support_to_sparse_matrix.py` output: `PREFIX.TSS-sparseM/` and `PREFIX.PolyA-sparseM/` (10x layout: `matrix.mtx.gz` features x barcodes, `features.tsv.gz` site ids, `barcodes.tsv.gz`); needs `--site_table` and `--cell_groups` (`barcode`, `cell_group`, optional `sample_id`) |

`--site_table` is LRAA's site table (`prep_site_table.py`); DSF reads `site_id`, `kind` (`TSS` / `PolyA`),
`gene_key`, `gene_symbol` and `competing`. Matrix rows are matched to it by site id. `--cell_groups`, when
given, overrides the cell groups in `PREFIX.barcodes.tsv.gz`.

The same test applies to LRAA's other feature-usage kinds, which come as the same combined counts plus a
feature table (`util/sc/site_usage/feature_counts_from_sparse_matrix.py`): `SplicePattern` (splice patterns
competing within a gene) and `IsoformTermini` (TSS / PolyA combinations competing within a splice pattern, the
pattern being their `gene_key`). Give the kind's prefix and name it in `--site_kinds`; `PREFIX.features.tsv` is
the default site table when there is no `PREFIX.sites.tsv`:

```bash
python3 DSF.py --feature termini --replicates pseudo --termini_engine dexseq \
  --site_counts PBMCs.SplicePattern --site_kinds SplicePattern --contrast all --shuffle_control --output_dir sp_out
```

These counts are fractional (EM shares of reads). The site filter uses them as they are; replicate pseudobulks
are rounded to whole reads before the test (DEXSeq rounds them the same way, and the beta-binomial engine
rounds them too). `--site_sparse` carries TSS and PolyA only.

For each site, `Y` is the site's molecules and `D` is the molecules of its gene (`gene_key`) at the gene's
tested sites. The beta-binomial engine tests `Y` out of `D` with the cell group (pseudo) or the sample group
(donors) as the factor. The site filter runs once per site kind (`--site_kinds`, default `TSS,PolyA`) on the
cell-group pseudobulks, before any test:

| option | default | rule |
|---|---|---|
| (site table) | | competing sites with a `gene_key` only |
| `--min_site_usage`, `--min_gene_group_count` | 0.1, 20 | usage >= 0.1 with >= 20 gene molecules in at least one cell group |
| `--min_site_count` | 10 | >= 10 molecules over all cells |
| `--min_sites_per_gene` | 2 | >= 2 such sites per gene |

Per contrast, as for introns, the alternative-observed filter applies (`D - Y >= --min_other_depth` in
`>= --min_other_samples` replicates). So does the Tarone testability filter (`--testable_filter`). It is
label-blind and works on the contrast's pooled `Y` and `D - Y`, for sites with gene molecules on both sides.
Two engines test termini (`--termini_engine`):

* `betabinom` (default) runs the beta-binomial test per contrast, with the filters above.
* `dexseq` (pseudo-replicates only) runs the test of LRAA's `util/sc/site_usage/site_usage_dexseq.R`, with sites as DEXSeq's exon bins and genes as its groups. For each seed it fits DEXSeq on all cell groups at once (`~ sample + exon + cluster:exon` vs `~ sample + exon`), estimating dispersions in `--dexseq_dispersion_parts` fixed blocks (default 8) so that results do not depend on `--cpu`. Genes enter the pairwise tests when their gene q (`perGeneQValue`) is below `--fdr_threshold` in at least `--min_stable_seeds` seeds. For each seed and pair, a DEXSeq LRT on the pair's pseudo-replicates uses that seed's all-group dispersions, and BH runs within the pair. The alternative-observed and Tarone filters do not apply. Pseudo-replicates, sites and fits are the same as `site_usage_dexseq.R`'s, so a seed's pairwise p-values equal that script's for the same seed. The engine needs the DEXSeq R package; its gene q values are written to `termini.K.dexseq_genes.tsv`, and the `tarone_testable` column becomes `gene_screened`.

```bash
# one specimen, every pair of cell groups, with shuffled twins
python3 DSF.py --feature termini --replicates pseudo --site_counts lraa/PBMCs \
    --shuffle_control --cpu 4 --output_dir termini_pr

# null-split control: three groups halved
python3 DSF.py --feature termini --replicates pseudo --site_counts lraa/PBMCs \
    --null_split Cluster_0,Cluster_1,Cluster_3 --null_split_seed 11 --cpu 4 --output_dir termini_null11

# donors: samples.tsv has sample_id, group and site_counts (an LRAA prefix per sample)
python3 DSF.py --feature termini --samples samples.tsv --site_table sites.tsv \
    --contrast ALS,control --min_cells_per_pseudobulk 50 --cpu 4 --output_dir termini_donors
```

Pseudo-replicate outputs are written per site kind `K` in the layout that LRAA's
`annotate_site_usage_events.py --dexseq_prefix <output_dir>/termini --kind K` reads. Shuffled twins use
the prefix `termini_shuffled` and null-split runs `termini_null`.

| file | contents |
|---|---|
| `termini.K.pairwise.tsv.gz` | one row per site x contrast tested under any seed: `gene_key`, `site_id`, `cluster_A`, `cluster_B`, `pvalue` (first seed), `padj` (the `--min_stable_seeds`-th smallest per-seed padj, so `padj < FDR` means significant in enough seeds), `reads_A`, `gene_reads_A`, `usage_A`, `reads_B`, `gene_reads_B`, `usage_B`, `delta_usage` (= `usage_B - usage_A`, from the cell-group pseudobulks), `tarone_testable`, `p_seed<N>`, `padj_seed<N>`, `delta_seed<N>` (the delta the seed's call is gated on), `n_seeds_tested`, `n_seeds_sig`, `stable` |
| `termini.K.genes.tsv` | `gene_key`, `gene_symbol`, `n_seeds_significant` (max over the gene's rows), `median_q` (DEXSeq engine: median gene q over seeds; NA otherwise) |
| `termini.K.sites.tsv` | `site_id`, `n_seeds_confirmed` (max `n_seeds_sig` over contrasts) |
| `termini.K.cluster_usage.tsv.gz` | `site_id`, `gene_key`, `cluster`, `reads`, `gene_reads`, `usage` per cell group |
| `termini.K.contrasts.tsv` | per contrast: sites testable, tested in the first seed, and stable |

A switch event (the reciprocal pair of sites, FSM support, flags, tandem class) is called downstream by LRAA,
not by DSF.

In donor mode, cells are pooled per sample and cell group, and a pseudobulk needs at least
`--min_cells_per_pseudobulk` cells. Within each cell group (`--sc_groups` restricts them) the `--group_col`
groups of the samples are contrasted (`--contrast g1,g2`; `--batch_col` and `--covariate_cols` allowed), and
BH runs per cell group. The outputs per kind are as follows.

* `termini.K.donor_results.tsv.gz` has one row per tested site and cell group. Its columns are `pvalue`, `padj`, the reads, gene reads and usage of each group, `delta_usage` (= group1 - group2, as DSF's `delta_PSI`), `logFC`, `bb_psi_group1/2`, `bb_rho`, the covered samples per group, `tarone_testable`, `alt_observed` and `significant` (`padj < --fdr_threshold` and |delta usage| >= `--min_abs_delta`). In donor mode, too, `--min_abs_delta` defaults to 0.2 for termini; give `--min_abs_delta 0` to call on padj alone.
* `termini.K.significant_sites.tsv` holds the significant rows.
* `termini.K.cluster_usage.tsv.gz` gives the usage per cell group.

## Testing

### Quick Integration Test
Run automated tests to verify the pipeline works correctly:
```bash
make test
```

This runs a quick test (~1-2 minutes) using a small dataset (550 introns). It validates:
- Offset matrix input handling
- Count, denominator-depth, and delta-PSI prefiltering
- statistical analysis
- Shared splice-plus-retained PSI calculation across model denominator modes
- All expected output files are created

### Single-cell and bulk regression tests
```bash
make test-sc                # synthetic UMI fixture: counts, site components, retention, BAM = read table
make test-sc-stability      # within-specimen pseudo-replicates over seeds: split, stable calls, shuffled null, built-in mode
make test-sc-termini        # synthetic termini: pseudo-replicates, controls, LRAA output layout, sparse input, donors
make test-bulk-regression   # bulk tests, compared with the pre-single-cell master snapshot (testing/expected_bulk/)
```

### Visualization Test
Run the DEXSeq-like PDF plotting smoke test:
```bash
make test-viz
```

This exercises the plotting CLI against committed quick-test results plus a synthetic GTF fixture and checks that a non-empty PDF is written.

### Full Integration Test
Test all features including gene annotation and PSI filtering:
```bash
make test-full
```

### Testing From `testing/`
```bash
make -C testing test
make -C testing test_modes
make -C testing test_viz
make -C testing clean
```

The shell scripts in `testing/` are used by the local Makefile and are not the recommended public entrypoint.

See [testing/README.md](testing/README.md) for fixture details and expected outputs.

## Design Principles

This pipeline implements specific design choices:

1. **Intron-level analysis** - Each intron is tested once
2. **Depth denominators** - Usage is modeled relative to selected local read depth
3. **Counts remain counts** - No PSI/TPM transformation before statistical testing; model inputs remain count-like
4. **Pre-test effect-size filtering** - `--min_delta_psi` defines the tested intron set
5. **Technology-agnostic** - Same framework for short and long reads
6. **Annotation-light** - Introns defined from observed junctions
7. **Robust statistics** - edgeR's QL framework with robust dispersion

## Non-Goals

This pipeline does NOT attempt to:
- Assemble or quantify transcript isoforms
- Detect isoform switching
- Calculate PSI/Ψ from exon inclusion
- Handle single-cell data
- Perform UMI deduplication

For isoform-level analysis, consider IsoformSwitchAnalyzeR, SUPPA2, or rMATS.

## Citation

If you use this pipeline, please cite:
- **edgeR**: Robinson MD, McCarthy DJ, Smyth GK (2010). Bioinformatics 26(1):139-140
- **ACAT** (if using Cauchy aggregation): Liu Y, Xie J (2020). JASA 115(529):393-402

## Support

For issues, questions, or feature requests:
- GitHub Issues: https://github.com/MethodsDev/Diff-Splice-Finder/issues
- See [AI_ONBOARDING.md](AI_ONBOARDING.md) for design rationale
- See [examples/PARAMETER_GUIDE.md](examples/PARAMETER_GUIDE.md) for parameter tuning

## License

BSD 3-Clause License - see [LICENSE](LICENSE). Release history: [CHANGELOG.txt](CHANGELOG.txt).
`DSF.py --version` prints the installed version; each run also writes `dsf_run_info.json` (version, git
commit, command line and arguments) to its output directory.
