# Single-cell / single-nucleus UMI mode

This note documents `--single_cell`: its definitions, where each step lives in
the code, and a methods paragraph drafted for a manuscript. Usage is in the
README section "Single-cell / single-nucleus mode".

## Data flow

1. **Molecules** (`util/sc_molecules.py`, `count_sample`).
   - Reads are streamed from a BAM, a per-read table or a per-barcode junction table, in chunks of 2M rows.
   - A read is kept when it is mapped and primary, has MAPQ >= `--sc_min_mapq`, carries a barcode and a UMI, and its barcode is listed for that sample in `--cell_groups`.
   - A molecule is identified by a 64-bit hash of (barcode, UMI) within its sample.
   - Each N gap of at least `--sc_min_intron_length` is a junction, counted once per (intron, read strand, molecule).
2. **Pseudobulk.**
   - The counts are summed per (sample, cell group).
   - A pseudobulk with fewer than `--min_cells_per_pseudobulk` cells is left out of that cell group's analysis.
3. **Strand and motif** (`resolve_strands`).
   - The splice motif comes from `--genome_fa` and gives DSF's intron ID (`chr:start-end^GT--AG^OK`).
   - When reads carry a transcript strand, a canonical intron keeps only the molecules whose read strand matches the motif strand. Reads labelled antisense, and reads without a strand, therefore add nothing to that intron.
4. **Denominator** (`build_group_matrices`).
   - For intron *i* in sample *s*, `S_L` (`S_R`) is the sum of the molecule counts of the canonical introns that share *i*'s left (right) coordinate on the same strand, *i* included.
   - Only introns with at least `--min_competitor_count` molecules over every sample and cell group contribute to other introns' sums. This is a noise floor; *i* always counts toward its own sums.
   - Without retention `D = max(S_L, S_R)`. With `--sc_retention`, `D = max(S_L + R_L, S_R + R_R)`.
5. **Retention** (`retention_sample`; `--sc_retention` only).
   - `R_L` at an intron start *a* is the number of distinct molecules with an aligned block that starts at or before *a* - 1 and ends at or after *a* + 20. Such a block runs from the exon across the splice site into DSF's retained window, positions *a* + 20 to *a* + 29.
   - Molecules with a gap starting at *a* are removed.
   - `R_R` at an intron end *b* mirrors this, using blocks with start <= *b* - 20 and end >= *b* + 1.
   - For blocks that cross the site, the molecule depth over the window is largest at its first base. `R` is therefore the molecule-level counterpart of DSF's bulk statistic, the maximum per-base read depth over the window.
   - Introns of 40 nt or less have no window, so their `R` is 0, as in bulk DSF.
   - Retention is unstranded.
   - Molecules that start inside the intron, such as internal-priming or pre-mRNA fragments that do not reach back into the exon, never count.
6. **Matrices** (`util/sc_build_matrices.py`).
   - Each cell group gets an introns x samples count matrix and a denominator matrix.
   - Introns below the downstream total-count filter are not written. They still count toward other introns' site depth.
   - `DSF.py` then runs the bulk matrix back end (`run_matrix_pipeline`) once per cell group. That back end applies DSF's filters, then the interaction engine, then the PSI summaries.
7. **Engines.**
   - DEXSeq, edgeR (stacked interaction) and `betabinom` (`util/run_betabinom_interaction.py`).
   - `betabinom` is the default with `--single_cell`.
   - The beta-binomial engine is the donor-level test of the FTLD-TDP snRNA long-read study, ported with the same numerics. It has a two-sided default, `--bb_alternative greater` / `less`, and optional covariates.
   - `--fdr_strata` replaces FDR by Benjamini–Hochberg within a priori strata.

## Choices that differ from bulk mode

- **Count unit.** The unit is the molecule. DEXSeq and edgeR therefore model UMI counts, and size factors are computed on them.
- **Site keys.** Bulk splice-site depth is keyed by coordinate. Single-cell site depth is keyed by coordinate and motif strand, and it uses only introns above the competitor noise floor.
- **Retention input.** Bulk retention comes from `samtools depth` over the BAM. Single-cell retention counts molecules and needs read-level input. A junction table cannot provide it.
- **Non-canonical introns.** As in bulk mode, these are neither tested nor counted in site depth.

## Methods paragraph (draft)

Here, we extended Diff-Splice-Finder (DSF) to barcoded single-cell and
single-nucleus libraries, so that the local-denominator intron test developed
for bulk RNA-seq could be applied within cell types with donors as the unit of
replication. We first collapsed reads to molecules by sample, cell barcode and
UMI, so that each splice junction was counted at most once per molecule. We kept
only reads with a cell barcode assigned to a cell type, and for strand-aware
long reads we counted a junction only on the strand of its canonical splice
motif. We then summed molecule counts within each donor and cell type, and
retained a donor for a given cell type when it contributed at least 50 nuclei of
that type. For each junction we took the local denominator used by DSF in bulk
data, the larger of the two splice-site depths, where the depth at a site is the
number of molecules supporting any canonical junction that uses that site,
including the junction itself; junctions supported by fewer than three molecules
across the study were excluded from other junctions' site depths as a noise
floor. Because nuclear RNA carries abundant unspliced pre-mRNA, we did not count
reads that continue into the intron in the primary analysis. As a sensitivity
analysis, we added to each site the number of molecules whose aligned block runs
from the exon across the site into DSF's retained-depth window, 20 to 29 nt
inside the intron, excluding molecules spliced at that site. This is the
molecule-level counterpart of the per-base depth DSF uses for bulk data.
Finally, we tested within each cell type every novel junction (absent from
GENCODE v47) with a canonical motif and at least one annotated end, using a
beta-binomial model in which the junction count of donor *s* follows
BetaBinomial(*D_s*, *μ_s*, *ρ*), with logit(*μ_s*) = *β_0* + *β_1*·FTLD_s and one
overdispersion parameter shared by the donors of that junction. A weak normal
prior (s.d. 10) on the log-odds coefficients kept the fit finite when no healthy
donor showed the junction, and greater use in FTLD was assessed by a one-sided
signed-root likelihood-ratio test of *β_1* = 0 in junctions with at least three
UMIs overall and with at least three covered donors in each group; both
thresholds are blind to the disease labels. We controlled the false discovery
rate with Benjamini–Hochberg separately in two strata fixed in advance, the
junctions of published TDP-43 cryptic-splicing catalogs and all others, and we
confirmed calibration by repeating every test under balanced permutations of the
donor labels.

## Known limitations

- **DEXSeq on sparse UMI pseudobulks.**
  - The dispersion trend is dominated by introns seen in only a few donors. The parametric fit fails, so DEXSeq falls back to a local fit, and about 10% of p-values sit at 1.
  - Under donor-label permutation, 1.5% of p-values fall below 0.05 with the bulk filters, and fewer still with the UMI filters.
  - Events with zero molecules in one group lose most of their power.
  - DEXSeq is kept as an option for concordance checks only; `betabinom` is the single-cell default.
- **Retention input.** Retention needs read-level input (`bam_file` or `read_table`), and a `junction_table` cannot provide it. With per-read tables that cover only selected regions, `R` is complete only for introns whose ends lie well inside those regions.
- **Untestable introns.** Some introns have no alternative count anywhere, so their PSI is 1 in every sample. Both engines report them as untestable.
- **Label-dependent test set.** The number of covered donors per group depends on the labels. The set of testable introns can therefore vary slightly between permutations.
