# The DEXSeq interaction test, step by step

This note walks through the statistical model behind DSF's default test (`--stat_mode interaction`,
`--intx_engine DEXSeq`). It starts with one made-up intron and builds the model one idea at a time.
The equations are written in plain text, so the note reads the same in a terminal and on GitHub.
Related notes: [PSI_and_logFC.md](PSI_and_logFC.md) relates `logFC` to `delta_PSI`, and
[Diff-Splice-Finder_GLM_Tutorial.md](Diff-Splice-Finder_GLM_Tutorial.md) covers the edgeR offset test
(`--stat_mode offset`).

The code is in `util/run_DEXSeq_interaction_analysis.R`.

---

## Step 1: the question

You have one intron and two groups of samples, say 3 controls and 3 TDP-43 knockdowns, run with
`--contrast knockdown,control`. The question is whether this intron is used more, or less, relative to the
other things the RNA does at the same place in the knockdowns.

Whether the gene is expressed more or less is a different question. The gene can go up or down; what matters
here is the intron's share.

## Step 2: the two numbers per sample

For each sample, DSF counts two things at the intron:

- **Y**: reads that splice exactly this intron (the *focal* junction).
- **O**: reads that do something else at the same place, either splicing to a different partner or continuing
  into the intron (retention). With the default splice-plus-retained denominator D, `O = max(0, D - Y)`.

Here is an example:

| sample | group | Y | O | share Y/(Y+O) |
|---|---|---|---|---|
| ctl1 | control | 90 | 10 | 0.90 |
| ctl2 | control | 180 | 20 | 0.90 |
| ctl3 | control | 45 | 5 | 0.90 |
| kd1 | knockdown | 60 | 40 | 0.60 |
| kd2 | knockdown | 120 | 80 | 0.60 |
| kd3 | knockdown | 30 | 20 | 0.60 |

The share drops from 90% to 60%, so usage changed.

The **raw counts** are a trap. ctl2 has twice the reads of ctl1 simply because it was sequenced deeper, or
because the gene is more highly expressed there. Comparing Y alone would mix up depth and usage. The rest of the
model exists to compare the *share* and ignore depth.

## Step 3: from shares to odds to log-odds

Instead of the share, the model uses the **odds**, Y/O:

- controls: 90/10 = **9**, so the junction is used 9 times for every alternative read;
- knockdowns: 60/40 = **1.5**.

Then it takes the natural log:

- controls: log(9) = **2.20**
- knockdowns: log(1.5) = **0.41**

There are two reasons for the log:

- it turns "multiply by" into "add", so effects can be written as sums;
- it puts "up" and "down" on a symmetric scale, with 0 meaning even odds.

## Step 4: the coefficients

The model is a description of that table:

```
log(odds in sample s) = β + δ·x_s
```

- **x_s** is a switch: 0 for a control, 1 for a knockdown. The second group in `--contrast` is the reference
  (x = 0); the first group gets x = 1.
- **β** is the reference log-odds, **2.20**. Call it the baseline.
- **δ** is how much the knockdown changes it: 0.41 − 2.20 = **−1.79**.

So:

- for a control, β + δ·0 = 2.20, which gives odds 9 and a share of 90%;
- for a knockdown, β + δ·1 = 0.41, which gives odds 1.5 and a share of 60%.

**δ is the effect.** δ = 0 means no change, a negative δ means the junction is used less in the knockdown, and a
positive δ means it is used more. Everything else in the model is there so that δ can be estimated fairly.

## Step 5: why the model has two lines and a γ

DEXSeq doesn't model the odds directly. It models the two counts separately, because counts are what the data
are. Each intron is treated as a two-bin "gene": bin Y and bin O. The model formulas in the code are

```
full:     ~ sample + exon + condition:exon
reduced:  ~ sample + exon
```

and the full model, written out, is

```
log E[O_s] = log σ_s + γ_s
log E[Y_s] = log σ_s + γ_s + β + δ·x_s
```

Here is what each term does:

| term | in the R formula | meaning |
|---|---|---|
| σ_s | (size factor) | the sample's library-size correction (DESeq2 median-of-ratios on the focal counts), shared by its Y and O and held fixed |
| γ_s | `sample` | a separate number for every sample: how many reads that sample has at this intron, in total |
| β | `exon` | baseline log-odds of Y versus O in the reference group |
| δ | `condition:exon` | change in that log-odds in the other group; **the tested parameter** |

σ_s and γ_s appear in both lines. Subtract the first line from the second and both cancel:

```
log(E[Y_s] / E[O_s]) = β + δ·x_s
```

That is the equation from Step 4. **So γ is how the model handles depth:** each sample gets its own depth term,
the depth terms cancel, and only the share is left to be explained by β and δ. That is why ctl1, ctl2 and ctl3
above all count as "the same" despite their different totals.

A note on the R formula: `condition:exon` expands to one column per bin-and-condition combination, and DEXSeq
drops the redundant ones. What remains is the single contrast δ.

## Step 6: noise between replicates (the negative binomial and α)

Real replicates never agree perfectly. One control might be 88% and another 92%. The model needs to know how much
wobble to expect by chance; otherwise any difference would look significant.

- Counts are treated as **negative binomial**, a count distribution with an extra knob for replicate-to-replicate
  variation:

  ```
  Y_s ~ NB(mean μ^Y_s, dispersion α)      O_s ~ NB(mean μ^O_s, dispersion α)
  Var = μ + α·μ²
  ```

- **α** is the **dispersion**:
  - α = 0 means counts vary only by sampling chance (Poisson);
  - a larger α means replicates disagree more than chance alone would explain.
- α is estimated per intron and shared by Y and O. DEXSeq (through DESeq2) borrows strength across all introns,
  pulling noisy estimates toward a typical value. This matters with only 3 replicates.

**In practice:** the same drop from 90% to 60% is convincing if the replicates are tight and unconvincing if they
are scattered. α is how the model tells the two apart.

## Step 7: the test, is δ really different from zero?

The model is fitted twice:

1. **Full model:** δ is free to be anything. It finds δ ≈ −1.79.
2. **Reduced model:** δ is forced to 0, so both groups must share one share.

Each fit gets a **likelihood**, a score for how well it explains the observed counts. The full model always fits
at least as well, because it has an extra knob. The question is whether it fits *much* better:

```
Λ = 2 × (log-likelihood of full − log-likelihood of reduced)
```

- If the groups really don't differ, Λ is small and follows a **χ² distribution with 1 degree of freedom**: one
  degree because the two models differ by one parameter, δ.
- A large Λ is unlikely under "no change". For example, Λ = 10 gives p ≈ 0.0016.

Λ is reported in the `LR` column and its p-value in `PValue`.

An intron with no alternative reads in any sample (O = 0 everywhere) has nothing to compare against. DEXSeq gives
it no p-value, and it counts as untested.

## Step 8: many introns at once

DSF runs this test for tens of thousands of introns, so some small p-values will appear by luck. Two safeguards
handle this:

1. **Filters first.** Before testing, DSF drops introns that could not be significant even in the most lopsided
   labelling of the samples (Tarone's testability filter, `--testable_filter tarone`), along with
   low-count introns. Such an intron would only dilute the correction in the next step, so dropping it costs
   nothing. The filters never look at the group labels, so they do not bias the test.
2. **Benjamini–Hochberg (BH)** then converts p-values into FDRs (`FDR` column). "FDR < 0.05" means that among the
   calls made, about 5% are expected to be false.

## Step 9: covariates (optional, off by default)

Suppose some samples were prepared on a different day, and that day shifts the share by itself. A term for it can
be added to the log-odds:

```
log(E[Y_s] / E[O_s]) = β + η_batch(s) + δ·x_s
```

- **η** soaks up the batch's effect on the share.
- **δ** then measures only the change that the batch doesn't explain.

In the R formulas this is `batch:exon`, added to both the full and reduced models. Other covariates
(`--covariate_cols`) and surrogate variables (`--sva`) enter the same way, as `covariate:exon` or `sv:exon`.

## Step 10: the numbers DSF reports

The p-value comes from the model above. The **effect size** in the `logFC` column is computed directly from group
means of the raw counts, in log₂ so that 1 means "odds doubled", and is the first `--contrast` group relative to
the second:

```
logFC = log₂((Ȳ_kd + 0.5) / (Ō_kd + 0.5)) − log₂((Ȳ_ctl + 0.5) / (Ō_ctl + 0.5))
```

The **0.5** keeps the formula finite when a count is 0.

For the example, the means are Ȳ = 105 and Ō = 11.7 in controls and Ȳ = 70 and Ō = 46.7 in knockdowns:

```
logFC = log₂(70.5 / 47.2) − log₂(105.5 / 12.2) ≈ 0.58 − 3.11 = −2.53
```

This is close to δ in log₂ units: −1.79 / ln 2 ≈ −2.58. The difference comes from the 0.5.

DSF also reports **`delta_PSI`**, the difference in mean share between the groups (first minus second): here
0.60 − 0.90 = **−0.30**, which is the most intuitive number. See [PSI_and_logFC.md](PSI_and_logFC.md) for how
the two scales relate.

---

## Summary

For each intron, DSF compares the reads that use it (Y) with the reads that do something else there (O), in every
sample. It models the log of their ratio as a baseline (β) plus a group effect (δ). A depth term per sample (γ)
makes depth differences cancel, and the dispersion (α) sets how much replicates are allowed to disagree. A
likelihood-ratio test asks whether letting δ differ from 0 explains the counts significantly better. After
filtering and BH, an intron is called if its FDR is below the threshold, and its size is reported as a log₂ odds
ratio (`logFC`) and a `delta_PSI`.

### The full model, compactly

```
Counts, intron i, sample s:
  Y_is ~ NB(μ^Y_is, α_i)            focal junction reads
  O_is ~ NB(μ^O_is, α_i)            alternative reads, O_is = max(0, D_is − Y_is)
  Var = μ + α_i·μ²

Full model     (~ sample + exon + condition:exon)
  log μ^O_is = log σ_s + γ_is
  log μ^Y_is = log σ_s + γ_is + β_i + δ_i·x_s
  ⇒ log(μ^Y_is / μ^O_is) = β_i + δ_i·x_s

Reduced model  (~ sample + exon):   δ_i = 0

Test:  Λ_i = 2·[ℓ_full − ℓ_reduced] ~ χ²₁ under H₀: δ_i = 0;  BH over the filtered introns

With covariates (batch:exon, covariate:exon, sv:exon):
  log(μ^Y_is / μ^O_is) = β_i + η_b(s) + Σ_k λ_k·z_ks + δ_i·x_s
```
