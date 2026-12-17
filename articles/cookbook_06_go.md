# 6 · GO enrichment: which biology changed?

**Goal:** go from “these 150 proteins changed” to “the unfolded protein
response went up”. Along the way, learn what GO is and how to avoid the
most common enrichment mistake.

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
se_diff <- test_diff_limma(se_imp,
  advanced_contrast = c("TreatA - Ctrl", "TreatB - Ctrl"), fdr.type = "BH")
se_diff <- DEP2::add_rejections(se_diff, alpha = 0.05, lfc = 0.58)
```

## What is GO?

The **Gene Ontology** is a curated dictionary of biological concepts
(“terms”), each with a list of genes known to be involved. It has three
branches:

| branch | short | describes | example term |
|----|----|----|----|
| Biological Process | BP | what the gene takes part in | *response to unfolded protein* |
| Molecular Function | MF | what the protein does biochemically | *ATP binding* |
| Cellular Component | CC | where it is | *mitochondrial ribosome* |

Terms are **nested**: *cellular response to unfolded protein* is part of
*response to unfolded protein*, which is part of *response to stress*.
So enrichment results come in families of near-identical terms. That’s
expected, not a bug.

Start with **BP**. It’s usually what your biological question is about.

## Two kinds of question

**Over-representation (ORA):** *“Among my hits, is any term more common
than expected?”* If 3 % of all measured proteins are UPR proteins but 20
% of your hits are, that’s enrichment. You need: a list of hits and a
**background** list.

**GSEA:** *“If I rank all proteins by fold change, do the members of a
term pile up at the top or bottom?”* No cut-off needed, so it also
catches many small coordinated shifts. You need: all proteins with their
fold changes.

Start with ORA. It’s easier to explain and to sanity-check.

## The background: the most common mistake

ORA compares your hits against a background. **The background must be
all proteins you measured and tested**, not the whole genome. Mass spec
sees mostly abundant proteins (ribosomes, chaperones, metabolism).
Against the whole genome, those always look “enriched”, whatever your
treatment did.

## ORA with clusterProfiler

``` r

library(clusterProfiler)
res <- as.data.frame(rowData(se_diff))

background <- res$gene_names                       # everything tested
up_A <- res$gene_names[which(res$TreatA_vs_Ctrl_significant & res$TreatA_vs_Ctrl_diff > 0)]
length(up_A)
#> [1] 119

ora_up_A <- enrichGO(gene     = up_A,
                     universe = background,
                     OrgDb    = "org.Hs.eg.db",    # human; mouse: "org.Mm.eg.db"
                     keyType  = "SYMBOL",          # we give gene symbols
                     ont      = "BP")
#> Warning in bitr(gene, fromType = fromType, toType = "ENTREZID", OrgDb = OrgDb):
#> 0.49% of input gene IDs are fail to map...
head(as.data.frame(ora_up_A)[, c("Description", "GeneRatio", "BgRatio", "p.adjust")])
#>                                                     Description GeneRatio
#> GO:0006986                         response to unfolded protein    29/107
#> GO:0035966          response to topologically incorrect protein    29/107
#> GO:0034620                cellular response to unfolded protein    23/107
#> GO:0035967 cellular response to topologically incorrect protein    23/107
#> GO:0030968      endoplasmic reticulum unfolded protein response    22/107
#> GO:0034976             response to endoplasmic reticulum stress    25/107
#>            BgRatio     p.adjust
#> GO:0006986 57/2465 5.012627e-23
#> GO:0035966 59/2465 9.251215e-23
#> GO:0034620 42/2465 4.572977e-19
#> GO:0035967 44/2465 1.444189e-18
#> GO:0030968 40/2465 2.057810e-18
#> GO:0034976 71/2465 2.463797e-15
```

How to read a row:

- **GeneRatio** `31/108`: 31 of your 108 hits (that have any GO
  annotation) are in this term.
- **BgRatio** `59/2465`: 59 of all background proteins are in this term.
- 31/108 ≈ 29 % against 59/2465 ≈ 2.4 %: strongly enriched.
- **p.adjust**: adjusted p-value, as in chapter 4.
- **geneID** (not shown): which of your hits are in the term. Read it!
  It’s the quickest way to check whether a term is driven by real
  biology or by the same three proteins.

Always split **up and down**. They usually mean different biology, and
mixed together they can cancel out.

## Plot it

``` r

library(enrichplot)
dotplot(ora_up_A, showCategory = 10)
```

![](cookbook_06_go_files/figure-html/unnamed-chunk-4-1.png)

(The `aes_string() was deprecated` warning is addressed to the
enrichplot developers, not to you. Ignore it.)

Nested terms clutter the plot;
[`simplify()`](https://rdrr.io/pkg/clusterProfiler/man/simplify-methods.html)
merges near-duplicates:

``` r

dotplot(simplify(ora_up_A), showCategory = 10)
#> Warning: semData is not provided. It will be calculated automatically.
```

![](cookbook_06_go_files/figure-html/unnamed-chunk-5-1.png)

## Several lists at once

One plot comparing several hit lists, for example up in A and down in B,
or the clusters from the heatmap in chapter 5:

``` r

down_B <- res$gene_names[which(res$TreatB_vs_Ctrl_significant & res$TreatB_vs_Ctrl_diff < 0)]

cc <- compareCluster(list(TreatA_up = up_A, TreatB_down = down_B),
                     fun = "enrichGO", universe = background,
                     OrgDb = "org.Hs.eg.db", keyType = "SYMBOL", ont = "BP")
#> Warning in bitr(gene, fromType = fromType, toType = "ENTREZID", OrgDb = OrgDb):
#> 0.49% of input gene IDs are fail to map...
#> Warning in bitr(gene, fromType = fromType, toType = "ENTREZID", OrgDb = OrgDb):
#> 0.49% of input gene IDs are fail to map...
dotplot(cc, showCategory = 5)
```

![](cookbook_06_go_files/figure-html/unnamed-chunk-6-1.png)

The example data recovers what was built into it: TreatA switches on the
unfolded protein response, TreatB switches off mitochondrial
translation.

## GSEA

Rank every protein by fold change, biggest first:

``` r

ranked <- sort(setNames(res$TreatA_vs_Ctrl_diff, res$gene_names), decreasing = TRUE)
head(ranked)
#>   PCDH18   TMBIM1   NFE2L2     GPC3   ZNF276     TBX4 
#> 3.745123 3.687407 3.510125 3.428594 3.393901 3.383560

gsea_A <- gseGO(ranked, OrgDb = "org.Hs.eg.db", keyType = "SYMBOL",
                ont = "BP", verbose = FALSE)
#> Warning in prepare_gsea_inputs(geneList, scoreType, exponent): There are ties
#> in the preranked stats (1.24% of the list). The order of those tied genes will
#> be arbitrary, which may produce unexpected results.
#> Warning in gsea(geneList = geneList, gene_sets = geneSets, weight = weight, :
#> For some pathways, in reality P-values are less than 1e-10. You can set the eps
#> argument to zero for better estimation.
head(as.data.frame(gsea_A)[, c("Description", "NES", "p.adjust")])
#>                                                     Description      NES
#> GO:0006986                         response to unfolded protein 2.552574
#> GO:0035966          response to topologically incorrect protein 2.528562
#> GO:0035967 cellular response to topologically incorrect protein 2.473967
#> GO:0034620                cellular response to unfolded protein 2.461555
#> GO:0030968      endoplasmic reticulum unfolded protein response 2.425947
#> GO:0034976             response to endoplasmic reticulum stress 2.361112
#>             p.adjust
#> GO:0006986 3.365e-08
#> GO:0035966 3.365e-08
#> GO:0035967 3.365e-08
#> GO:0034620 3.365e-08
#> GO:0030968 3.365e-08
#> GO:0034976 3.365e-08
```

**NES** (normalized enrichment score) \> 0: the term’s proteins tend to
go up; \< 0: down. GSEA prints warnings about “ties” and “P-values
likely overestimated”. Those are normal and can be ignored for
exploration.

GSEA takes about a minute per contrast with `ont = "BP"`. With
`ont = "ALL"` it takes much longer. proteoSE’s
[`enrich_go_se()`](https://adhutz.github.io/proteoSE/reference/enrich_go_se.md)
runs GSEA for several contrasts and stores the result inside the object;
expect it to run for a long time.

## Common problems

| problem | cause |
|----|----|
| `No gene can be mapped` | wrong `keyType` (UniProt IDs need `"UNIPROT"`) or wrong organism `OrgDb` |
| nothing enriched | too few hits (\< ~20), or the hits are really unrelated; try GSEA |
| only “ribosome”, “translation”, “RNA binding” | background is the genome, not your measured proteins |
| 40 terms saying the same thing | nested terms; use [`simplify()`](https://rdrr.io/pkg/clusterProfiler/man/simplify-methods.html) |

## Next

[7 · Reshape, save, export
→](https://adhutz.github.io/proteoSE/articles/cookbook_07_reshape_export.md)
