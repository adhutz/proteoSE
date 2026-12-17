# proteoSE example

## A complete proteoSE run: the “U2OS stress-response” example project

This walkthrough takes one made-up project from raw search-engine output
all the way to an interactive results browser, using nothing but
`proteoSE` and the Bioconductor packages it builds on. Every step shows
the code you would run, the console output it produces, and — where a
picture helps — a real figure generated from the bundled example data.

> New to Bioconductor or the `SummarizedExperiment` class? Skim the
> companion slide deck (`pkgdown/assets/proteoSE_pipeline_intro.pptx`)
> first — it explains the one data structure that every step below reads
> from and writes to.
>
> The figures on this page are produced by
> `data-raw/make_worked_example_figures.R`; re-run it to regenerate
> them.

### The project

We ran a (fictional) discovery experiment in human **U2OS** cells:

- **Ctrl** — untreated baseline
- **TreatA** — perturbation A
- **TreatB** — perturbation B

Five biological replicates per condition, 15 DIA-MS runs total,
quantified in **Spectronaut** and exported as a protein-level report
*without* a candidates (differential-testing) table — we will do the
statistics ourselves. The search reported ~4000 human protein groups. As
in any real DIA dataset a good fraction of values are missing, and the
missingness is not purely random: low-abundance proteins drop out more
often.

The two input files ship with the package:

| File | What it is |
|----|----|
| `example_project_report.tsv` | wide protein report, one row per protein group, one `…PG.Log2Quantity` column per run |
| `example_project_conditions.tsv` | run-to-condition map (`Run.Label`, `Condition`, `Replicate`, `File.Name`) |

### 0. Setup

``` r

library(proteoSE)
library(DEP2)                 # test_diff(), add_rejections(), QC plots
library(SummarizedExperiment) # assay(), rowData(), colData(), metadata()

report_path <- system.file("extdata", "example_project_report.tsv",     package = "proteoSE")
cond_path   <- system.file("extdata", "example_project_conditions.tsv", package = "proteoSE")
```

> **Heads-up — a name clash.** DEP2 *also* exports a
> [`plot_volcano()`](https://adhutz.github.io/proteoSE/reference/plot_volcano.md),
> so once [`library(DEP2)`](https://rdrr.io/r/base/library.html) is
> attached it masks proteoSE’s. When you want proteoSE’s richer volcano,
> call it fully qualified: `proteoSE::plot_volcano(...)`.

### 1. Import → SummarizedExperiment

[`optimized_spectronaut_to_se()`](https://adhutz.github.io/proteoSE/reference/optimized_spectronaut_to_se.md)
reads the report and the condition setup, cleans the notoriously messy
Spectronaut column names, and returns a `SummarizedExperiment`. Because
we exported no candidates table, we pass `candidates = NULL`.

``` r

se <- optimized_spectronaut_to_se(
  report         = report_path,
  conditionSetup = cond_path,
  candidates     = NULL
)

# The importer leaves the primary assay unnamed; name it so the downstream
# proteoSE helpers (which add extra assays alongside it) have something to anchor to.
assayNames(se)[1] <- "lfq_raw"

se
```

    class: SummarizedExperiment
    dim: 4000 15
    assays(1): lfq_raw
    rownames(4000): TSPAN14 PPP4C ... (gene-based unique names)
    rowData names(8): protein_groups genes protein_descriptions organisms ...
    colnames(15): Ctrl_1 Ctrl_2 ... TreatB_4 TreatB_5
    colData names(3): condition replicate sample

The object now holds everything as one unit: the 4000 × 15 intensity
matrix (`assay`), the protein annotation (`rowData` — real gene symbols,
UniProt accessions and descriptions, so downstream UniProt/GO lookups
resolve), and the sample design (`colData`).

``` r

table(colData(se)$condition)
#>   Ctrl TreatA TreatB
#>      5      5      5
```

**How many proteins did each run see?**
[`plot_numbers()`](https://rdrr.io/pkg/DEP2/man/plot_numbers.html) shows
identified vs quantified counts per sample — a first sanity check that
no run underperformed.

![Proteins identified and quantified per sample](figures/01_numbers.png)

Proteins identified and quantified per sample

**How complete is the dataset?**
[`plot_frequency()`](https://rdrr.io/pkg/DEP2/man/plot_frequency.html)
bins proteins by the number of samples they were detected in. A big
“seen in all 15” bar plus a tail of partly-observed proteins is exactly
what DIA data looks like.

![Protein identification frequency across
samples](figures/02_frequency.png)

Protein identification frequency across samples

### 2. Filter out sparsely-measured proteins

Imputing a protein that was measured once out of five replicates invents
data. First, look at *where* the missingness sits.
[`plot_missval()`](https://rdrr.io/pkg/DEP2/man/plot_missval.html) draws
the missing-value pattern (black = measured, light = missing);
[`plot_detect()`](https://rdrr.io/pkg/DEP2/man/plot_detect.html)
compares the intensity of proteins that are fully observed against those
with missing values.

![Missing-value pattern across samples](figures/03_missval.png)

Missing-value pattern across samples

![Intensity of complete vs partially-missing
proteins](figures/04_detect.png)

Intensity of complete vs partially-missing proteins

That second plot is the key diagnostic: the proteins **with** missing
values (cyan) sit at systematically **lower** intensity than the
complete ones. Missing here is not random — it is low-abundance dropout
(MNAR), which tells us how to impute later.

[`filter_perseus()`](https://adhutz.github.io/proteoSE/reference/filter_perseus.md)
keeps only proteins seen in enough replicates. With
`filter_mode = "each_group"` and `perc_na = 0.33`, a protein must have
at most ~1/3 missing values **in every condition** to survive.

``` r

se_filt <- filter_perseus(se, perc_na = 0.33, filter_mode = "each_group")
nrow(se)       #> 4000
nrow(se_filt)  #> 2831
```

We drop ~29% of protein groups — the ones too sparse to test reliably —
and keep 2831.

> **Alternatives:** `filter_mode = "one_group"` (survive if
> well-measured in at least one condition — useful for on/off proteins)
> or `"total"` (a global threshold across all samples).

### 3. Impute the remaining missing values

[`impute_perseus()`](https://adhutz.github.io/proteoSE/reference/impute_perseus.md)
replaces the leftover NAs by drawing from a left-shifted, narrowed
Gaussian per sample — the classic Perseus approach, and the right choice
given the low-abundance dropout we just saw. Crucially, proteoSE does
**not** overwrite your data: the raw matrix is preserved in its own
assay, and a binary mask records which cells were imputed.

``` r

se_imp <- impute_perseus(se_filt)
assayNames(se_imp)
#> "imputed_perseus"  "lfq_raw"  "imputed"
#     ^ main (used downstream)   ^ raw     ^ 1 = imputed, 0 = measured
```

[`plot_imputation()`](https://rdrr.io/pkg/DEP2/man/plot_imputation.html)
overlays the intensity distributions before (`se_filt`) and after
(`se_imp`) imputation. The imputed panel grows a lower-intensity
shoulder — the filled-in MNAR values landing where we expect them.

![Intensity distributions before and after
imputation](figures/06_imputation.png)

Intensity distributions before and after imputation

[`plot_normalization()`](https://rdrr.io/pkg/DEP2/man/plot_normalization.html)
shows per-sample boxplots so you can confirm the samples are comparable
(and apply
[`normalize_vsn()`](https://rdrr.io/pkg/DEP2/man/normalize_vsn.html)
first if they are not).

![Per-sample intensity distributions](figures/07_norm.png)

Per-sample intensity distributions

**If your missingness is mixed (some MAR, some MNAR)**, label each
protein first and let DEP2 impute each type differently:

``` r

se_rand <- add_randna(se_filt)
# impute_DEP2() reads rowData(se)$randna itself when fun = "mixed"
se_imp  <- impute_DEP2(se_rand, fun = "mixed", mar = "knn", mnar = "QRILC")
```

### 4. Quality control before testing

With a complete matrix we can ask whether the samples group the way the
design says they should.
[`plot_pca()`](https://rdrr.io/pkg/DEP2/man/plot_pca.html) projects the
samples onto their main axes of variation;
[`plot_cor()`](https://rdrr.io/pkg/DEP2/man/plot_cor.html) shows the
sample-to-sample correlation matrix.

``` r

DEP2::plot_pca(se_imp, indicate = c("condition"))
```

![PCA of the 15 samples, coloured by condition](figures/08_pca.png)

PCA of the 15 samples, coloured by condition

The three conditions separate cleanly — Ctrl, TreatA and TreatB each
form their own tight cluster, and replicates sit together. That is the
green light to test for differential abundance.

### 5. Differential abundance

Now the biology.
[`test_diff()`](https://rdrr.io/pkg/DEP2/man/test_diff.html) (DEP2,
limma under the hood) fits the linear model; `type = "control"` tests
every condition against a common reference.
[`add_rejections()`](https://rdrr.io/pkg/DEP2/man/DEP2_add_rejections.html)
then flags hits at a chosen significance and fold-change threshold.

``` r

se_diff <- test_diff(se_imp, type = "control", control = "Ctrl")
se_diff <- add_rejections(se_diff, alpha = 0.05, lfc = 1)
```

Two contrasts are produced — `TreatA_vs_Ctrl` and `TreatB_vs_Ctrl`.
Counting the significant proteins (adj. p \< 0.05 **and** \|log2FC\| \>
1):

``` r

rd <- as.data.frame(rowData(se_diff))
sum(rd$TreatA_vs_Ctrl_significant, na.rm = TRUE)  #> 140
sum(rd$TreatB_vs_Ctrl_significant, na.rm = TRUE)  #> 102
```

Out of 2831 tested proteins, 140 move in TreatA and 102 in TreatB — a
realistic “most things don’t change, a focused set does” result. The
strongest TreatA responders:

``` r

cols <- c("genes", "TreatA_vs_Ctrl_diff", "TreatA_vs_Ctrl_p.adj")
head(rd[order(rd$TreatA_vs_Ctrl_p.adj), cols], 8)
```

        genes  TreatA_vs_Ctrl_diff  TreatA_vs_Ctrl_p.adj
         BFAR                 2.80             3.59e-14
        CNOT9                -2.80             3.59e-14
      EIF2AK3                 3.08             3.59e-14
        EIF3D                 2.57             3.59e-14
        FCRL4                 2.15             3.59e-14
       GLYCTK                -2.61             3.59e-14
       GTPBP6                -2.91             3.59e-14
     HSP90AB1                 2.19             3.59e-14

Compare conditions after testing via correlation plot:

``` r

DEP2::plot_cor(se_imp)
```

![Sample correlation heatmap](figures/09_cor.png)

Sample correlation heatmap

proteoSE’s
[`plot_volcano()`](https://adhutz.github.io/proteoSE/reference/plot_volcano.md)
renders a publication-ready volcano straight from the `rowData` results.
`sig_from_column = TRUE` colours points using the `_significant` column
we just added, and the top hits are labelled automatically.

``` r

# proteoSE:: because DEP2's plot_volcano is masking it (see Setup)
vA <- proteoSE::plot_volcano(se_diff, contrast = "TreatA_vs_Ctrl",
                         sig_from_column = TRUE, top_n_sign = 12)
vA$plot_out
```

![Volcano plot, TreatA vs Ctrl](figures/10_volcano_A.png)

Volcano plot, TreatA vs Ctrl

``` r

proteoSE::plot_volcano(se_diff, contrast = "TreatB_vs_Ctrl",
                   sig_from_column = TRUE, top_n_sign = 12)$plot_out
```

![Volcano plot, TreatB vs Ctrl](figures/11_volcano_B.png)

Volcano plot, TreatB vs Ctrl

A heatmap of just the significant proteins, k-means–clustered, shows the
block structure of the response — which proteins go up in which
condition:

``` r

sig_se <- se_diff[which(rowData(se_diff)$significant), ]  # 220 proteins
DEP2::plot_heatmap(sig_se, type = "centered", kmeans = TRUE, k = 4,
                   indicate = "condition")
```

![Clustered heatmap of significant proteins](figures/12_heatmap.png)

Clustered heatmap of significant proteins

> proteoSE also wraps this as
> [`plot_heatmap_clustered()`](https://adhutz.github.io/proteoSE/reference/plot_heatmap_clustered.md),
> which additionally returns the per-cluster protein lists — handy when
> you want to feed one cluster into enrichment.

### 6. Functional enrichment (GO / GSEA)

[`enrich_go_se()`](https://adhutz.github.io/proteoSE/reference/enrich_go_se.md)
wraps
[`clusterProfiler::gseGO()`](https://rdrr.io/pkg/clusterProfiler/man/gseGO.html).
Point it at a fold-change column and it ranks all proteins and finds GO
terms enriched at the extremes. Results are stored back inside the
object’s `metadata`, so the SE stays your single source of truth.

``` r

se_go <- enrich_go_se(
  se_diff,
  col_names    = "TreatA_vs_Ctrl_diff",
  OrgDb        = "org.Hs.eg.db",
  pvalueCutoff = 0.5
)

names(metadata(se_go)$GO_enrichment)
#> "TreatA_vs_Ctrl_diff"

go_res <- as.data.frame(mcols(metadata(se_go)$GO_enrichment[[1]]))
```

Plot the significant terms by normalized enrichment score, split by
ontology:

``` r

library(ggplot2)
go_res |>
  subset(p.adjust < 0.5) |>
  ggplot(aes(NES, reorder(Description, NES), colour = p.adjust)) +
  geom_point() +
  facet_wrap(~ ONTOLOGY, scales = "free_y", ncol = 1) +
  theme_bw()
```

> *No figure shown here:* GSEA over all three ontologies with
> `simplify = TRUE` takes over ten minutes. The example data has two
> planted signals (unfolded protein response up in TreatA, mitochondrial
> translation down in TreatB), which this call and the ORA below
> recover. The [cookbook’s GO
> chapter](https://adhutz.github.io/proteoSE/articles/cookbook_06_go.md)
> shows them.

#### Alternative: Not enrichment but overrepresentation (ORA)

Instead of taking the full list we can also test if genes in a specific
set have common annotations. On the set of significantly upregulated
proteins this becomes: What biological themes are more present in
upregulated proteins. This is what I prefer over GSEA, but it stands and
falls with universe selection, so the *background* against which is
tested. Bad tools use the whole human proteome as background leading to
heavily biased results. This might work for RNAseq, but we only identify
a fraction of proteins. Only take proteins that were identified in the
experiment as background!

``` r

df_wide <- get_df_wide(se_diff)

universe <- df_wide$gene_names
sig_up_condA <- df_wide %>% dplyr::filter(TreatA_vs_Ctrl_diff > 0.58, TreatA_vs_Ctrl_p.adj < 0.05) %>% dplyr::pull(gene_names)

ora_up_condA <- clusterProfiler::enrichGO(
  gene = sig_up_condA, 
  OrgDb = "org.Hs.eg.db",
  keyType = "SYMBOL", 
  ont = "all", 
  pvalueCutoff = 0.2, 
  qvalueCutoff = 0.2,
  universe = universe)

library(ggplot2)
ora_up_condA %>% as.data.frame() %>%
  ggplot(aes(x = FoldEnrichment, 
             y = Description, 
             size = p.adjust,
             fill = ONTOLOGY)) +
  geom_point(shape = 21) +
  DEP2::theme_DEP1()
```

### 7. Explore interactively with iSEE

[`se_to_isee()`](https://adhutz.github.io/proteoSE/reference/se_to_isee.md)
registers the fold-change / p-value columns and the enrichment metadata
so proteoSE’s custom panels (volcano, NCBI gene links, GO table) work;
[`isee_mini()`](https://adhutz.github.io/proteoSE/reference/isee_mini.md)
launches the app.

``` r

isee_object <- se_to_isee(se_go)
app <- isee_mini(isee_object)
# shiny::runApp(app)   # opens the interactive browser
```

From here you can click a point in the volcano, see the protein light up
across replicates, follow its NCBI link, and read its enriched GO terms
— all driven by the one object we have been building.

### 8. Save

A `SummarizedExperiment` is a plain R object:
[`save()`](https://rdrr.io/r/base/save.html) it and everything — assays,
annotation, test results, enrichment — travels together.

``` r

save(isee_object, file = "u2os_stress_project.rda")
# later:  load("u2os_stress_project.rda")
```

### Recap

    Spectronaut report ─▶ optimized_spectronaut_to_se()  →  SE (4000 × 15)
                        ─▶ plot_numbers / plot_frequency  →  identification QC
                        ─▶ filter_perseus()               →  2831 proteins
                        ─▶ plot_missval / plot_detect     →  missingness is MNAR
                        ─▶ impute_perseus()               →  no NAs, raw kept
                        ─▶ plot_pca / plot_cor            →  conditions separate
                        ─▶ test_diff() + add_rejections() →  140 / 102 hits
                        ─▶ proteoSE::plot_volcano() + heatmap →  visualise the response
                        ─▶ enrich_go_se()                 →  GO terms in metadata()
                        ─▶ se_to_isee() + isee_mini()     →  interactive app

One object, one narrative, from raw output to browsable result.
