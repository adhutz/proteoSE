# 4 · Which proteins changed?

**Goal:** for every protein, decide whether it differs between groups,
by how much and how sure we are. This includes comparisons beyond “A vs
B”.

**Catch-up**: run this if you’re starting here

``` r

library(proteoSE)
library(SummarizedExperiment)
se <- optimized_spectronaut_to_se(
  report         = system.file("extdata", "example_project_report.tsv",     package = "proteoSE"),
  conditionSetup = system.file("extdata", "example_project_conditions.tsv", package = "proteoSE"),
  candidates     = NULL)
se_filt <- filter_perseus(se, perc_na = 0.33, filter_mode = "each_group")
se_imp  <- impute_perseus(se_filt)
```

## Four ideas, explained with one protein

Take one protein and look at its five values per group:

``` r

one <- data.frame(condition = se_imp$condition,
                  log2_intensity = assay(se_imp)["HSP90AB1", ])
one
#>          condition log2_intensity
#> Ctrl_1        Ctrl         18.408
#> Ctrl_2        Ctrl         18.405
#> Ctrl_3        Ctrl         18.408
#> Ctrl_4        Ctrl         19.039
#> Ctrl_5        Ctrl         18.528
#> TreatA_1    TreatA         20.679
#> TreatA_2    TreatA         20.987
#> TreatA_3    TreatA         20.581
#> TreatA_4    TreatA         20.780
#> TreatA_5    TreatA         20.689
#> TreatB_1    TreatB         19.117
#> TreatB_2    TreatB         19.333
#> TreatB_3    TreatB         19.183
#> TreatB_4    TreatB         19.448
#> TreatB_5    TreatB         19.128
aggregate(log2_intensity ~ condition, data = one, FUN = mean)
#>   condition log2_intensity
#> 1      Ctrl        18.5576
#> 2    TreatA        20.7432
#> 3    TreatB        19.2418
```

**1. Fold change, on the log2 scale.** Intensities are log2-transformed,
so *subtracting* two group means gives the **log2 fold change
(log2FC)**:

| log2FC | means              |
|--------|--------------------|
| +1     | twice as much      |
| +2     | four times as much |
| 0      | no change          |
| −1     | half as much       |

**2. A difference alone is not enough.** A difference of 1 is convincing
if the replicates agree tightly and meaningless if they scatter by ±2. A
statistical test weighs the **difference between groups** against the
**spread within groups**.

**3. The p-value** answers: *if this protein really didn’t change, how
often would replicates this different appear just by chance?* p = 0.01
means 1 in 100. A small p-value says the difference is unlikely to be
noise. It does **not** tell you the change is big or biologically
important; that’s what the fold change is for.

**4. Testing 3000 proteins at once.** At p \< 0.05, 5 % of proteins that
did *not* change still pass by chance: with ~2800 proteins that’s ~140
false hits. The **adjusted p-value** (`p.adj`) fixes this: among all
proteins with `p.adj < 0.05`, about 5 % are expected to be false. Always
use `p.adj` to call hits, never the raw `p.val`.

## The test: limma

`limma` is a t-test made for omics data. Each protein has only a few
replicates, so its spread is poorly estimated. limma borrows information
from all the other proteins to stabilise it. You don’t need to know more
than that to use it.

You tell it two things:

1.  **The model**: `~0 + condition`, “estimate one mean per condition”.
    This is the default; leave it.
2.  **The contrasts**: which group means to compare, written as
    arithmetic on the condition names.

``` r

se_diff <- test_diff_limma(
  se_imp,
  advanced_contrast = c(
    "TreatA - Ctrl",                              # TreatA vs Ctrl
    "TreatB - Ctrl",                              # TreatB vs Ctrl
    "TreatA - TreatB",                            # the two treatments vs each other
    both_vs_Ctrl = "(TreatA + TreatB)/2 - Ctrl"   # average of both treatments vs Ctrl
  ),
  fdr.type = "BH"
)
```

## Writing contrasts

A contrast is a sentence turned into arithmetic. **The group before the
minus is the one that goes “up” when log2FC is positive.**

| Question | Contrast |
|----|----|
| What changes in TreatA compared to Ctrl? | `"TreatA - Ctrl"` |
| What’s different between the two treatments? | `"TreatA - TreatB"` |
| What do both treatments do on average? | `"(TreatA + TreatB)/2 - Ctrl"` |
| What does TreatA do that’s different from everything else? | `"TreatA - (Ctrl + TreatB)/2"` |

Rules: condition names exactly as in `table(se$condition)` (case
matters), spaces around `-` and `+`. A contrast without spaces like
`"TreatA-Ctrl"` fails. Unnamed contrasts get named automatically
(`"TreatA - Ctrl"` becomes `TreatA_vs_Ctrl`). Name complex ones
yourself, as with `both_vs_Ctrl` above, or you get unwieldy column
names.

## Where did the results go?

Into `rowData`, as new columns named `<contrast>_<what>`:

``` r

res <- as.data.frame(rowData(se_diff))
grep("^TreatA_vs_Ctrl", colnames(res), value = TRUE)
#> [1] "TreatA_vs_Ctrl_diff"      "TreatA_vs_Ctrl_CI.L"     
#> [3] "TreatA_vs_Ctrl_CI.R"      "TreatA_vs_Ctrl_t.stastic"
#> [5] "TreatA_vs_Ctrl_p.val"     "TreatA_vs_Ctrl_p.adj"
```

| suffix           | meaning                                |
|------------------|----------------------------------------|
| `_diff`          | log2 fold change                       |
| `_CI.L`, `_CI.R` | 95 % confidence interval of the log2FC |
| `_p.val`         | p-value (don’t use it to call hits)    |
| `_p.adj`         | adjusted p-value (use this one)        |

## Check a contrast does what you meant

Always check one protein by hand. For HSP90AB1, compare the group means
from above with what limma reports:

``` r

m <- tapply(assay(se_imp)["HSP90AB1", ], se_imp$condition, mean)
m["TreatA"] - m["Ctrl"]                         # by hand
#> TreatA 
#> 2.1856
(m["TreatA"] + m["TreatB"]) / 2 - m["Ctrl"]     # by hand
#> TreatA 
#> 1.4349
res["HSP90AB1", c("TreatA_vs_Ctrl_diff", "both_vs_Ctrl_diff")]
#>          TreatA_vs_Ctrl_diff both_vs_Ctrl_diff
#> HSP90AB1              2.1856            1.4349
```

The numbers match, so the contrasts are what we meant. Do this check
once for every new contrast you write.

## Call hits

Decide on two thresholds, a **significance** (`p.adj`) and a minimum
**effect size** (`|log2FC|`), and flag proteins that pass both:

``` r

se_diff <- DEP2::add_rejections(se_diff, alpha = 0.05, lfc = 0.58)
res <- as.data.frame(rowData(se_diff))
colSums(res[, grep("_significant$", colnames(res))])
#>   TreatA_vs_Ctrl_significant   TreatB_vs_Ctrl_significant 
#>                          173                          150 
#> TreatA_vs_TreatB_significant     both_vs_Ctrl_significant 
#>                          274                          177
```

`lfc = 0.58` means at least 1.5-fold, which is what we use. `lfc = 1`
(2-fold) is also used. **Pick thresholds before you look at results**,
and write them in your methods. The column `significant` is TRUE if a
protein is a hit in *any* contrast.

The strongest hits in one contrast:

``` r

top <- res[order(res$TreatA_vs_Ctrl_p.adj), ]
head(top[, c("gene_names", "TreatA_vs_Ctrl_diff", "TreatA_vs_Ctrl_p.adj")], 10)
#>          gene_names TreatA_vs_Ctrl_diff TreatA_vs_Ctrl_p.adj
#> EIF3D         EIF3D            2.566600         1.218173e-06
#> BFAR           BFAR            2.801200         1.225094e-06
#> CNOT9         CNOT9           -2.799400         1.225094e-06
#> GLYCTK       GLYCTK           -2.613200         1.225094e-06
#> TRAM1L1     TRAM1L1            2.949283         1.225094e-06
#> WFS1           WFS1            2.695183         1.225094e-06
#> RPP40         RPP40            2.658800         1.290983e-06
#> HSP90AB1   HSP90AB1            2.185600         1.294978e-06
#> LRRC37A2   LRRC37A2           -2.565689         1.294978e-06
#> PDLIM5       PDLIM5            2.697587         1.294978e-06
```

## Without imputation: `perc_missing`

limma can test proteins with missing values; it just uses the values
that are there. `perc_missing` then drops, **per contrast**, proteins
with too many missing values in the groups *that contrast uses*. A
protein absent in TreatB is still tested for TreatA vs Ctrl.

``` r

se_noimp <- test_diff_limma(se_filt,
                            advanced_contrast = c("TreatA - Ctrl", "TreatB - Ctrl"),
                            fdr.type = "BH", perc_missing = 0.33)
```

Use this when you’d rather not invent data, and compare: real hits
should show up both ways. If a protein is missing in *all* replicates of
a group, limma warns “Partial NA coefficients”. That’s expected;
`perc_missing` removes those proteins from the affected contrasts
anyway.

*Personally I like it. But I’ve never seen something like this in a
publication. Maybe use it carefully until we feel confident about it.
The alternative is: Impute everywhere with low values where a condition
has 70-100% missing data. Otherwise dont impute. This will minimize the
artificial data while still giving you results for proteins specific for
one condition. Still artificial…there really is no good solution*

## Next

[5 · Plots
→](https://adhutz.github.io/proteoSE/articles/cookbook_05_plots.md)
