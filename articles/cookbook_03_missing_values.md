# 3 · Missing values

**Goal:** understand why values are missing, fill them in sensibly, and
check that the samples group the way the experiment says they should.

**Catch-up**: run this if you’re starting here

``` r

library(proteoSE)
library(SummarizedExperiment)
se <- optimized_spectronaut_to_se(
  report         = system.file("extdata", "example_project_report.tsv",     package = "proteoSE"),
  conditionSetup = system.file("extdata", "example_project_conditions.tsv", package = "proteoSE"),
  candidates     = NULL)
se_filt <- filter_perseus(se, perc_na = 0.33, filter_mode = "each_group")
```

## Two kinds of missing

- **Missing not at random (MNAR):** the protein is there, but below what
  the instrument can see. Typical for low-abundance proteins. The true
  value is *low*.
- **Missing at random (MAR):** the protein was just not picked up in
  that run, for reasons unrelated to its amount. The true value could be
  anything.

In chapter 2, `plot_detect()` showed that proteins with missing values
are the low-abundance ones, so here most missingness is MNAR. That’s
typical for proteomics.

## Impute

**Imputation** replaces each missing value with a plausible number. The
standard choice for MNAR data (from the Perseus software) draws from a
narrow distribution placed at the low end of each sample’s intensities:

``` r

se_imp <- impute_perseus(se_filt)
assayNames(se_imp)
#> [1] "imputed_perseus" "raw"             "imputed"
```

Nothing is overwritten. The object now holds three matrices:

- `imputed_perseus`: the filled-in matrix. It comes first, so every
  function uses it by default.
- `raw`: your original values with the NAs.
- `imputed`: 1 where a value was invented, 0 where it was measured.

``` r

sum(assay(se_imp, "imputed"))     # how many values were invented
#> [1] 4521
mean(assay(se_imp, "imputed"))    # ... as a fraction of all values
#> [1] 0.1064641
```

Imputed values are **guesses**. A protein whose “change” rests on many
imputed values is weak evidence, so always look at that fraction for
your hits (chapter 5 shows how).

Check where the imputed values landed:

``` r

DEP2::plot_imputation(se_filt, se_imp)
```

![](cookbook_03_missing_values_files/figure-html/unnamed-chunk-5-1.png)

The imputed data (bottom) grows a shoulder on the left, at low
intensity, where MNAR values belong. If the shoulder were on the right
or in the middle, something would be wrong.

**Alternatives:** if you think much of the missingness is random,
`impute_DEP2(add_randna(se_filt), fun = "mixed", mar = "knn", mnar = "QRILC")`
treats the two kinds differently. You can also skip imputation entirely
(see `perc_missing` in chapter 4).

## Are the samples comparable?

``` r

DEP2::plot_normalization(se_imp)
```

![](cookbook_03_missing_values_files/figure-html/unnamed-chunk-6-1.png)

The boxes should sit at roughly the same height. If one sample is
shifted up or down as a whole (more loaded material), its proteins all
look “changed”. Spectronaut normalizes by default, so this usually looks
fine.

## Do the replicates group together? (PCA)

A **PCA** squashes the thousands of protein measurements per sample into
two numbers, chosen so that samples that differ most end up far apart.
Each dot is one sample:

``` r

DEP2::plot_pca(se_imp, indicate = "condition")
#> Warning: Use of `pca_df[[indicate[1]]]` is discouraged.
#> ℹ Use `.data[[indicate[1]]]` instead.
```

![](cookbook_03_missing_values_files/figure-html/unnamed-chunk-7-1.png)

The warning `Use of pca_df[[indicate[1]]] is discouraged` is a note to
the DEP2 developers about their code. When a warning names code you
didn’t write and the result looks right, you can move on.

What you want to see: replicates of one condition close together, and
conditions apart. Here Ctrl, TreatA and TreatB each form a tight
cluster.

**What can go wrong:**

- **One sample sits with the wrong group:** probably a sample mix-up.
  Check your lab notes before anything else.
- **One sample is far from everything:** an outlier. Was it already low
  in `plot_numbers()`?
- **Samples group by date / batch instead of condition:** there’s a
  batch effect. Talk to Arvid before testing; it can be handled, but not
  with the default model.
- **Conditions overlap completely:** the treatment may change little.
  That’s a valid result, but expect few hits.

## Next

[4 · Which proteins changed?
→](https://adhutz.github.io/proteoSE/articles/cookbook_04_differential.md)
