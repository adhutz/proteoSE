# 2 · Quality control & filtering

**Goal:** catch a failed sample early, and remove proteins measured too
rarely to say anything about.

**Catch-up**: run this if you’re starting here

``` r

library(proteoSE)
library(SummarizedExperiment)
se <- optimized_spectronaut_to_se(
  report         = system.file("extdata", "example_project_report.tsv",     package = "proteoSE"),
  conditionSetup = system.file("extdata", "example_project_conditions.tsv", package = "proteoSE"),
  candidates     = NULL)
```

## Did every run work?

[`DEP2::plot_numbers()`](https://rdrr.io/pkg/DEP2/man/plot_numbers.html)
counts the proteins seen in each sample. Look for a sample far below its
replicates: a failed injection, too little material, a mix-up.

``` r

DEP2::plot_numbers(se)
```

![](cookbook_02_qc_filter_files/figure-html/unnamed-chunk-3-1.png)

All 15 runs are similar here. **If one sample has, say, half the
proteins of its replicates**, write it down, look at it again in the PCA
(chapter 3), and consider removing it
(`se <- se[, se$sample != "TreatA_3"]`). Removing samples is a
scientific decision: note why you did it.

## How complete is the data?

``` r

DEP2::plot_frequency(se)
```

![](cookbook_02_qc_filter_files/figure-html/unnamed-chunk-4-1.png)

Each bar counts the proteins seen in exactly *n* of the 15 samples. A
tall bar at 15 plus a tail of partly-seen proteins is normal for DIA
data.

## Where are values missing?

``` r

DEP2::plot_detect(se)
```

![](cookbook_02_qc_filter_files/figure-html/unnamed-chunk-5-1.png)

The left panel compares intensity of proteins *with* missing values
(cyan) against complete proteins. **The incomplete ones are less
abundant.** Values go missing mostly because a protein was close to the
detection limit, not at random. That matters for chapter 3.

## Filter: keep proteins measured often enough

A protein seen in 1 of 5 replicates cannot be tested: there is no spread
to compare against.
[`filter_perseus()`](https://adhutz.github.io/proteoSE/reference/filter_perseus.md)
removes such proteins.

``` r

se_filt <- filter_perseus(se, perc_na = 0.33, filter_mode = "each_group")
nrow(se)
#> [1] 4000
nrow(se_filt)
#> [1] 2831
```

`perc_na = 0.33` means at most a third missing. `filter_mode` decides
*where* that rule must hold:

| `filter_mode` | keeps a protein if… | use when |
|----|----|----|
| `"each_group"` | every condition has ≤ 33 % missing | the default; strictest |
| `"one_group"` | at least one condition has ≤ 33 % missing | you care about on/off proteins (present only after treatment) |
| `"total"` | ≤ 33 % missing over all samples | groups are very unequal in size |

With `"one_group"`, a protein that’s absent in Ctrl and present in
TreatA survives, but then most of its Ctrl values get invented by
imputation. Chapter 4 shows a way to test without imputing
(`perc_missing`) if that worries you.

**Check before you go on:** you typically keep 60–90 % of proteins. If
you lose much more, look at `plot_numbers()` again: is one group much
worse than the others?

## Next

[3 · Missing values
→](https://adhutz.github.io/proteoSE/articles/cookbook_03_missing_values.md)
