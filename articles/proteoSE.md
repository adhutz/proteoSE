# The proteoSE Package

## proteoSE - Proteomics analysis on SummarizedExperiment

### Overview

The proteoSE package is a utility package that relies completely on the
bioconductor packages DEP and iSEE/iSEEu for the analysis, adding only
convenience functions, imputation methods and additional iSEE
containers.

### Installation

Open up R and run the following code:

``` r

if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
    
BiocManager::install("iSEE")
BiocManager::install("iSEEu")

#All other dependencies are installed automatically with proteoSE. 
devtools::install_github("adhutz/proteoSE")
```

### Data import

Data can be imported directly from MaxQuant derived proteinGroups.txt or
similar files to create a summarized experiment.

#### Possibility 1: Read file in and “guess” sample names

lfq columns must begin with “lfq_intensity” and end with **sep**
followed by replicate number.

Example: “lfq_intensity_ctrl_rep_1”

``` r

se <- proteoSE::se_read_in(system.file("extdata", "example_1_proteinGroups.txt", package = "proteoSE"), sep = "_rep_")

se 
```

    ## class: SummarizedExperiment 
    ## dim: 1808 30 
    ## metadata(0):
    ## assays(1): lfq_raw
    ## rownames(1808): MIR1263 SUN5 ... HEG1 ACKR1
    ## rowData names(83): protein_ids majority_protein_ids ... name ID
    ## colnames(30): cond_a_1 cond_a_2 ... cond_f_4 cond_f_5
    ## colData names(5): label sample ID condition replicate

#### Possibility 2: Read exerimental design from file

For this, the design file must contain the columns “sample”, “label”,
“condition”, and “replicate”. The column sample must contain the name of
the column that stores the quantitative data (e.g. lfq values).

``` r

design <- read.csv(file = system.file("extdata", "example_1_design.txt", package = "proteoSE"))

design
```

    ##                         label       sample       ID condition replicate
    ## 1  lfq_intensity_cond_a_rep_1 cond_a_rep_1 cond_a_1    cond_a         1
    ## 2  lfq_intensity_cond_a_rep_2 cond_a_rep_2 cond_a_2    cond_a         2
    ## 3  lfq_intensity_cond_a_rep_3 cond_a_rep_3 cond_a_3    cond_a         3
    ## 4  lfq_intensity_cond_a_rep_4 cond_a_rep_4 cond_a_4    cond_a         4
    ## 5  lfq_intensity_cond_a_rep_5 cond_a_rep_5 cond_a_5    cond_a         5
    ## 6  lfq_intensity_cond_b_rep_1 cond_b_rep_1 cond_b_1    cond_b         1
    ## 7  lfq_intensity_cond_b_rep_2 cond_b_rep_2 cond_b_2    cond_b         2
    ## 8  lfq_intensity_cond_b_rep_3 cond_b_rep_3 cond_b_3    cond_b         3
    ## 9  lfq_intensity_cond_b_rep_4 cond_b_rep_4 cond_b_4    cond_b         4
    ## 10 lfq_intensity_cond_b_rep_5 cond_b_rep_5 cond_b_5    cond_b         5
    ## 11 lfq_intensity_cond_c_rep_1 cond_c_rep_1 cond_c_1    cond_c         1
    ## 12 lfq_intensity_cond_c_rep_2 cond_c_rep_2 cond_c_2    cond_c         2
    ## 13 lfq_intensity_cond_c_rep_3 cond_c_rep_3 cond_c_3    cond_c         3
    ## 14 lfq_intensity_cond_c_rep_4 cond_c_rep_4 cond_c_4    cond_c         4
    ## 15 lfq_intensity_cond_c_rep_5 cond_c_rep_5 cond_c_5    cond_c         5
    ## 16 lfq_intensity_cond_d_rep_1 cond_d_rep_1 cond_d_1    cond_d         1
    ## 17 lfq_intensity_cond_d_rep_2 cond_d_rep_2 cond_d_2    cond_d         2
    ## 18 lfq_intensity_cond_d_rep_3 cond_d_rep_3 cond_d_3    cond_d         3
    ## 19 lfq_intensity_cond_d_rep_4 cond_d_rep_4 cond_d_4    cond_d         4
    ## 20 lfq_intensity_cond_d_rep_5 cond_d_rep_5 cond_d_5    cond_d         5
    ## 21 lfq_intensity_cond_e_rep_1 cond_e_rep_1 cond_e_1    cond_e         1
    ## 22 lfq_intensity_cond_e_rep_2 cond_e_rep_2 cond_e_2    cond_e         2
    ## 23 lfq_intensity_cond_e_rep_3 cond_e_rep_3 cond_e_3    cond_e         3
    ## 24 lfq_intensity_cond_e_rep_4 cond_e_rep_4 cond_e_4    cond_e         4
    ## 25 lfq_intensity_cond_e_rep_5 cond_e_rep_5 cond_e_5    cond_e         5
    ## 26 lfq_intensity_cond_f_rep_1 cond_f_rep_1 cond_f_1    cond_f         1
    ## 27 lfq_intensity_cond_f_rep_2 cond_f_rep_2 cond_f_2    cond_f         2
    ## 28 lfq_intensity_cond_f_rep_3 cond_f_rep_3 cond_f_3    cond_f         3
    ## 29 lfq_intensity_cond_f_rep_4 cond_f_rep_4 cond_f_4    cond_f         4
    ## 30 lfq_intensity_cond_f_rep_5 cond_f_rep_5 cond_f_5    cond_f         5

``` r

se <- proteoSE::se_read_in(system.file("extdata", "example_1_proteinGroups.txt", package = "proteoSE"), experimental_design = design)

se
```

    ## class: SummarizedExperiment 
    ## dim: 1808 30 
    ## metadata(0):
    ## assays(1): lfq_raw
    ## rownames(1808): MIR1263 SUN5 ... HEG1 ACKR1
    ## rowData names(83): protein_ids majority_protein_ids ... name ID
    ## colnames(30): cond_a_1 cond_a_2 ... cond_f_4 cond_f_5
    ## colData names(5): label sample ID condition replicate

### Filter

MS data can contain a lot of missing values. Ultimately, a part can be
estimated and imputed based on other values. Before that, it is
necessary to filter out rows with too many missing values. The user can
specify the fraction of missing values that is tolerated. The condition
must be fulfilled in each group, at least one group or across all
samples, depending on the *filter_mode*.

``` r

# Filter out samples with too many missing values
se_filtered <- proteoSE::filter_perseus(se, perc_na = 0.33, filter_mode = "each_group")
```

### Imputation

Now that rows with too many missing values are excluded, we can replace
NAs with values. The *dep2::impute()* function already provides a
variety of options. The *proteoSE* package builds on that, but saves the
raw data including NAs in another assay instead of overwriting it. In
addition, a binary assay with 1 for imputed values and 0 for measured
values is created to easily visualize missing data via iSEE afterwards.

#### Possibility 1: Use DEP standard functions

``` r

se_imp <- proteoSE::impute_DEP2(se_filtered, fun="QRILC")
```

#### Possibility 2: Use mixed imputation for **MAR** vs. **MNAR**

It is possible to distinguish different types of “missingness”, termed
either **missing at random (MAR)** or **missing not at random (MNAR)**.
The *DEP* package already allows to select different imputation methods
depending on if rows contain **MAR** or **MNAR** values via the *mixed*
argument. For this, the column *randna* is necessary in the rowData that
specifies the type of missingness. This column can now be added via the
**proteoSE::add_randna()** function.

``` r

se_randna <- proteoSE::add_randna(se_filtered)
```

    ## Warning in ebp.null[!na] <- gren.ebp: number of items to replace is not a
    ## multiple of replacement length

    ## Warning in pval.pdf[!na] <- gren.pdf: number of items to replace is not a
    ## multiple of replacement length

``` r

se_imp <- proteoSE::impute_DEP2(se_randna, fun = "mixed", mar = "knn", mnar = "QRILC")
```

#### Possibility 3: Use Perseus method

A common approach is to replace NAs with small values, as missing data
appears with a higher rate for low abundance proteins. The standard
function in Perseus is, to replace missing values by drawing from a left
shiftet gaussian distribution.

``` r

se_imp <- proteoSE::impute_perseus(se_filtered)
```

### Expression test

Differential expression tests can be performed with the original *DEP*
functions that use limma in the background.

``` r

# Possibility 1: Use DEP method to test all contrasts
se_diff_all_contrasts <- test_diff(se_imp, type = "all")
se_diff_all_contrasts <- add_rejections(se_diff_all_contrasts, alpha = 0.05, lfc = 1)

# Possibility 2: Use DEP method to test all cases against a common control
se_diff_ctrl <- test_diff(se_imp, type = "control", control = "cond_a")
se_diff_ctrl <- add_rejections(se_diff_ctrl, alpha = 0.05, lfc = 1)

# Possibility 3: Use DEP method to test specific contrast 
se_diff_spec <- test_diff(se_imp, type = "manual", test = "cond_b_vs_cond_a")
se_diff_spec <- add_rejections(se_diff_spec, alpha = 0.05, lfc = 1)
```

### GO-term Enrichment

The *proteoSE::enrich_go_se()* wrapper around *clusterProfiler::gseGO()*
is used to perform GO-term enrichment analysis. In theory, any numerical
column can be selected as *col_name*, although only lfq_data or even
better fold changes should be used. If no col_name is provided, all
columns ending with “\_diff” are selected. Results are stored in the
*metadata* of the provided SummarizedExperiment.

``` r

se_GO <- proteoSE::enrich_go_se(se_diff_spec,
                                col_names = "cond_b_vs_cond_a_diff",
                                OrgDb = "org.Hs.eg.db",
                                pvalueCutoff = 0.5)
```

    ## Warning in gsea(geneList = geneList, gene_sets = geneSets, weight = weight, :
    ## For some pathways, in reality P-values are less than 1e-10. You can set the eps
    ## argument to zero for better estimation.

    ## Warning: semData is not provided. It will be calculated automatically.
    ## semData is not provided. It will be calculated automatically.
    ## semData is not provided. It will be calculated automatically.

#### Accessing GO-enrichment results

Enrichments are stored as lists within the *metadata* and can be
accessed as such. To get the complete dataframe containing NES, p-value
and similar information, the function *mcols()* can be used.

``` r

#Access list of enrichment result:
metadata(se_GO)$GO_enrichment %>% names()
```

    ## [1] "cond_b_vs_cond_a_diff"

``` r

#Get enrichment result
GO_res <- metadata(se_GO)$GO_enrichment[[1]] %>% # select the first GO-term enrichment saved in the metadata. 
  mcols() %>% # get table of the results
  as.data.frame() # transform to dataframe

library(ggplot2)
# Plot
GO_res %>% filter(p.adjust < 0.05) %>% ggplot(aes(x = NES, y = Description, color = p.adjust))+
  geom_point()+
  theme_bw()+
  facet_wrap(. ~ ONTOLOGY, scales="free", ncol=1)
```

![](proteoSE_files/figure-html/GO-plot-1.png)

### Using iSEE to visualize results

SummarizedExperiments can be interactivey explored via *iSEE*.
Additional containers are provided here, to plot volcanos, link genes to
the NCBI database and to return a table of GO-term enrichments.

#### Prepare data

Tp use the additional containers, it is necessary to register columns
that store p-values and fold-changes, as well as to register the the
metadata. The *se_to_isee()* function takes care of this. Be sure to
select the right assay as the main assay before running the code (the
imputation functions already do this for you).

``` r

# assay(se_GO) <- assays(se_GO)$imputed_perseus
isee_object <- proteoSE::se_to_isee(se_GO)
```

#### Create app with custom plots

You can start the app by calling or even store it as a Rda file for
future use.

``` r

# create app with custom plots
app <- proteoSE::isee_mini(isee_object)
```

### Minimize experiment

The input file might contain a lot of additional information that is not
of interest for you. The *minimal_data()* function returns the object
with only the bare necesseties. It is fairly easy (it only uses
*dplyr::select()* internally), so have a look at it if you need to
delete further columns (e.g. if you are only interested in certain
comparisons).

``` r

minimal_data <- proteoSE::make_mini(isee_object)
```

### Recording the analysis

Everything above is a chain of function calls, and the object at the end
remembers the *data* but not the calls. A pipeline records the calls
instead of running them, so the analysis can be inspected, saved
alongside the results, replayed, and turned into a first draft of a
methods paragraph.

``` r

pipe <- proteoSE::proteoSE_pipeline(se) |>
  proteoSE::add_step("filter_perseus", perc_na = 0.33, filter_mode = "each_group") |>
  proteoSE::add_step("impute_perseus") |>
  proteoSE::add_step("test_diff", type = "manual", test = "cond_b_vs_cond_a") |>
  proteoSE::add_step("add_rejections", alpha = 0.05, lfc = 1)

pipe
```

    ## <proteoSE pipeline>
    ##   input:  SummarizedExperiment [1808 x 30]
    ##   steps:
    ##    1. filter_perseus(perc_na = 0.33, filter_mode = "each_group")
    ##    2. impute_perseus()
    ##    3. test_diff(type = "manual", test = "cond_b_vs_cond_a")
    ##    4. add_rejections(alpha = 0.05, lfc = 1)
    ##   status: not run

Nothing has run yet.
[`run_pipeline()`](https://adhutz.github.io/proteoSE/reference/run_pipeline.md)
folds the steps over the input object, and reproduces the `se_diff_spec`
built by hand above:

``` r

pipe <- proteoSE::run_pipeline(pipe)

replayed <- proteoSE::pipeline_result(pipe)
all.equal(
  SummarizedExperiment::rowData(replayed)$cond_b_vs_cond_a_diff,
  SummarizedExperiment::rowData(se_diff_spec)$cond_b_vs_cond_a_diff
)
```

    ## [1] TRUE

[`write_methods()`](https://adhutz.github.io/proteoSE/reference/write_methods.md)
turns the same recipe into prose. Read it before it goes into a
manuscript – it is a template fill, not a co-author.

``` r

proteoSE::write_methods(pipe)
```

    ## Features were filtered to those quantified in at least 67% of samples (filter mode: each_group). Missing values were imputed from a downshifted normal distribution (width 0.3 SD, downshift 1.8 SD), as implemented in Perseus. test_diff() was applied with type = "manual", design_formula = ~0 + condition, fdr.type = "Strimmer's qvalue(t)", test = "cond_b_vs_cond_a". add_rejections() was applied with alpha = 0.05, lfc = 1, thresholdmethod = "intersect", curvature = 1, x0_fold = 2.
    ## 
    ## Analysis was performed with R version 4.6.2 (2026-10-29), proteoSE 0.1.0, DEP2 0.5.28.3.

### Save results

SummarizedExperiments can be saved like any other R object and read back
in via *load()*. Make sure to do this at the end of your analysis.

``` r

f <- file.path(tempdir(), "isee_object.rda")
save(isee_object, file = f)

load(f)
```

### Session information

Include session info

``` r

sessionInfo()
```

    ## R version 4.6.2 (2026-10-29)
    ## Platform: x86_64-pc-linux-gnu
    ## Running under: Ubuntu 26.04.1 LTS
    ## 
    ## Matrix products: default
    ## BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
    ## LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
    ## 
    ## locale:
    ##  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
    ##  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
    ##  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
    ## [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
    ## 
    ## time zone: UTC
    ## tzcode source: system (glibc)
    ## 
    ## attached base packages:
    ## [1] stats4    stats     graphics  grDevices utils     datasets  methods  
    ## [8] base     
    ## 
    ## other attached packages:
    ##  [1] magrittr_2.0.5              tidyr_1.3.2                
    ##  [3] splitstackshape_1.4.8.1     SingleCellExperiment_1.34.0
    ##  [5] janitor_2.2.1               HybridMTest_1.56.0         
    ##  [7] survival_3.8-12             MASS_7.3-66                
    ##  [9] ggrepel_0.9.8               ggplot2_4.0.5              
    ## [11] fdrtool_1.2.18              clusterProfiler_4.20.3     
    ## [13] dplyr_1.2.1                 DEP2_0.5.28.3              
    ## [15] R6_2.6.1                    limma_3.68.5               
    ## [17] MSnbase_2.38.1              ProtGenerics_1.44.0        
    ## [19] mzR_2.46.0                  Rcpp_1.1.2                 
    ## [21] MsCoreUtils_1.24.0          SummarizedExperiment_1.42.0
    ## [23] Biobase_2.72.0              GenomicRanges_1.64.0       
    ## [25] Seqinfo_1.2.0               IRanges_2.46.0             
    ## [27] S4Vectors_0.50.3            BiocGenerics_0.58.1        
    ## [29] generics_0.1.4              MatrixGenerics_1.24.0      
    ## [31] matrixStats_1.6.0           proteoSE_0.1.0             
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] vroom_1.7.1                 vsn_3.80.0                 
    ##   [3] DT_0.34.0                   Biostrings_2.80.2          
    ##   [5] vctrs_0.7.4                 ggtangle_0.1.6             
    ##   [7] digest_0.6.39               png_0.1-9                  
    ##   [9] shape_1.4.6.1               proxy_0.4-29               
    ##  [11] iSEE_2.24.0                 org.Mm.eg.db_3.23.0        
    ##  [13] fontLiberation_0.1.0        pkgdown_2.2.1              
    ##  [15] reshape2_1.4.5              httpuv_1.6.17              
    ##  [17] foreach_1.5.2               PhosR_1.22.0               
    ##  [19] qvalue_2.44.0               withr_3.0.3                
    ##  [21] xfun_0.63                   ggfun_0.2.3                
    ##  [23] ggpubr_1.0.0                MetaboCoreUtils_1.20.1     
    ##  [25] doRNG_1.8.6.3               memoise_2.0.1              
    ##  [27] hexbin_1.28.6               gmm_1.9-1                  
    ##  [29] gson_0.2.2                  systemfonts_1.3.6          
    ##  [31] zoo_1.9-1                   ragg_1.6.0                 
    ##  [33] tidytree_0.5.0              GlobalOptions_0.1.4        
    ##  [35] Formula_1.2-6               GGally_2.5.0               
    ##  [37] KEGGREST_1.52.2             promises_1.5.0             
    ##  [39] otel_0.3.0                  httr_1.4.9                 
    ##  [41] downloader_0.4.1            rstatix_1.1.0              
    ##  [43] ps_1.9.3                    shinyAce_0.4.4             
    ##  [45] ggVennDiagram_1.5.7         miniUI_0.1.2               
    ##  [47] DOSE_4.6.0                  missForest_1.6.1           
    ##  [49] processx_3.10.0             ncdf4_1.24                 
    ##  [51] polyclip_1.10-7             randomForest_4.7-1.2       
    ##  [53] SparseArray_1.12.3          xtable_1.8-8               
    ##  [55] stringr_1.6.0               desc_1.4.3                 
    ##  [57] doParallel_1.0.17           evaluate_1.0.5             
    ##  [59] S4Arrays_1.12.1             preprocessCore_1.74.0      
    ##  [61] glmnet_5.2                  colorspace_2.1-4           
    ##  [63] iSEEhex_1.14.0              reticulate_1.48.0          
    ##  [65] shinyWidgets_0.9.2          snakecase_0.11.1           
    ##  [67] later_1.4.8                 viridis_0.6.5              
    ##  [69] ggtree_4.2.1                lattice_0.23-1             
    ##  [71] XML_3.99-0.25               cowplot_1.2.0              
    ##  [73] TCseq_1.36.0                class_7.3-24               
    ##  [75] pillar_1.11.1               nlme_3.1-171               
    ##  [77] iterators_1.0.14            compiler_4.6.2             
    ##  [79] RSpectra_0.16-2             stringi_1.8.9              
    ##  [81] dendextend_1.19.1           lubridate_1.9.5            
    ##  [83] tmvtnorm_1.7                GenomicAlignments_1.48.0   
    ##  [85] plyr_1.8.9                  crayon_1.5.3               
    ##  [87] abind_1.4-8                 ggdendro_0.2.0             
    ##  [89] gridGraphics_0.5-1          locfit_1.5-9.12            
    ##  [91] org.Hs.eg.db_3.23.1         bit_4.6.0                  
    ##  [93] sandwich_3.1-3              pcaMethods_2.4.0           
    ##  [95] codetools_0.2-20            textshaping_1.1.0          
    ##  [97] openssl_3.0.0               uniprotREST_1.0.0          
    ##  [99] bslib_0.12.0                e1071_1.7-17               
    ## [101] GetoptLong_1.1.1            mime_0.13                  
    ## [103] MultiAssayExperiment_1.38.0 splines_4.6.2              
    ## [105] circlize_0.4.18             tidydr_0.0.7               
    ## [107] rbioapi_0.8.3               knitr_1.52                 
    ## [109] blob_1.3.0                  clue_0.3-68                
    ## [111] AnnotationFilter_1.36.0     itertools_0.1-3            
    ## [113] fs_2.1.0                    checkmate_2.3.4            
    ## [115] QFeatures_1.22.0            mzID_1.50.0                
    ## [117] Rdpack_2.6.6                ggsignif_0.6.4             
    ## [119] ggplotify_0.1.4             iSEEu_1.24.0               
    ## [121] tibble_3.3.1                Matrix_1.7-6               
    ## [123] callr_3.8.0                 statmod_1.5.3              
    ## [125] tzdb_0.5.0                  tweenr_2.0.3               
    ## [127] pkgconfig_2.0.3             pheatmap_1.0.13            
    ## [129] network_1.20.0              tools_4.6.2                
    ## [131] cachem_1.1.0                rbibutils_2.4.1            
    ## [133] cigarillo_1.2.1             RSQLite_3.54.1             
    ## [135] viridisLite_0.4.3           DBI_1.4.0                  
    ## [137] impute_1.86.0               fastmap_1.2.0              
    ## [139] rmarkdown_2.32              scales_1.4.0               
    ## [141] grid_4.6.2                  shinydashboard_0.7.3       
    ## [143] Rsamtools_2.28.0            broom_1.0.13               
    ## [145] sass_0.5.0                  patchwork_1.3.2            
    ## [147] coda_0.19-4.1               BiocManager_1.30.27        
    ## [149] ggstats_0.14.0              carData_3.0-6              
    ## [151] fontawesome_0.5.3           farver_2.1.2               
    ## [153] scatterpie_0.2.6            mgcv_1.9-4                 
    ## [155] yaml_2.3.12                 cli_3.6.6                  
    ## [157] purrr_1.3.0                 lifecycle_1.0.5            
    ## [159] askpass_1.2.1               mvtnorm_1.5-0              
    ## [161] backports_1.5.1             rintrojs_0.3.4             
    ## [163] BiocParallel_1.48.0.1       timechange_0.4.0           
    ## [165] gtable_0.3.6                rjson_0.2.23               
    ## [167] umap_0.2.10.0               parallel_4.6.2             
    ## [169] ape_5.8-1                   enrichit_0.2.8             
    ## [171] jsonlite_2.0.0              colourpicker_1.3.0         
    ## [173] edgeR_4.10.7                bitops_1.1-0               
    ## [175] bit64_4.8.6                 assertthat_0.2.1           
    ## [177] Rtsne_0.17                  yulab.utils_0.2.7          
    ## [179] PTMods_1.0.0                ranger_0.18.0              
    ## [181] aisdk_1.4.12                jquerylib_0.1.4            
    ## [183] GOSemSim_2.38.3             shinyjs_2.1.1              
    ## [185] imputeLCMD_2.1              lazyeval_0.2.3             
    ## [187] shiny_1.16.1                ruv_0.9.7.2                
    ## [189] htmltools_0.5.9             affy_1.90.0                
    ## [191] enrichplot_1.32.1           GO.db_3.23.1               
    ## [193] glue_1.8.1                  httr2_1.3.0                
    ## [195] XVector_0.52.0              gdtools_0.6.0              
    ## [197] treeio_1.36.1               MALDIquant_1.22.3          
    ## [199] gridExtra_2.3.1             igraph_2.3.4               
    ## [201] DESeq2_1.52.0               ggiraph_0.9.9              
    ## [203] labeling_0.4.3              forcats_1.0.1              
    ## [205] listviewer_4.0.0            cluster_2.1.8.3            
    ## [207] rngtools_1.5.2              Spectra_1.22.2             
    ## [209] aplot_0.3.2                 statnet.common_4.13.0      
    ## [211] DelayedArray_0.38.2         tidyselect_1.2.1           
    ## [213] vipor_0.4.7                 ggforce_0.6.0              
    ## [215] fontBitstreamVera_0.1.1     car_3.1-5                  
    ## [217] AnnotationDbi_1.74.0        S7_1.0.1                   
    ## [219] affyio_1.82.0               fontquiver_0.2.1           
    ## [221] data.table_1.18.6.1         htmlwidgets_1.6.4          
    ## [223] ComplexHeatmap_2.28.0       RColorBrewer_1.1-3         
    ## [225] rlang_1.3.0                 norm_1.0-11.1              
    ## [227] ggnewscale_0.5.2            PSMatch_1.16.0
