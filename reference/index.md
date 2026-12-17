# Package index

## Import

Read search-engine output (MaxQuant, Spectronaut, FragPipe) into a
SummarizedExperiment or PhosphoExperiment.

- [`se_read_in()`](https://adhutz.github.io/proteoSE/reference/se_read_in.md)
  : Create se from MaxQuant
- [`spectronaut_read_in()`](https://adhutz.github.io/proteoSE/reference/spectronaut_read_in.md)
  : Spectronaut to se
- [`fragpipe_read_in()`](https://adhutz.github.io/proteoSE/reference/fragpipe_read_in.md)
  : fragpipe to se
- [`spectronaut_to_se()`](https://adhutz.github.io/proteoSE/reference/spectronaut_to_se.md)
  : Read in Spectronaut Output
- [`optimized_spectronaut_to_se()`](https://adhutz.github.io/proteoSE/reference/optimized_spectronaut_to_se.md)
  : Create SummarizedExperiment object from Spectronaut reports
- [`fix_maxquant_pig_annotation()`](https://adhutz.github.io/proteoSE/reference/fix_maxquant_pig_annotation.md)
  : Handling of pig derived data
- [`phos_read_in_int()`](https://adhutz.github.io/proteoSE/reference/phos_read_in_int.md)
  : Read in Phosphoproteomics Data and Perform Initial Processing
- [`phos_read_in_occ()`](https://adhutz.github.io/proteoSE/reference/phos_read_in_occ.md)
  : Read in phosphoproteomics occupancy data and process it
- [`read_ptm_to_ppe()`](https://adhutz.github.io/proteoSE/reference/read_ptm_to_ppe.md)
  : Read a PTM / phospho report into a PhosphoExperiment
- [`aggregate_phospho()`](https://adhutz.github.io/proteoSE/reference/aggregate_phospho.md)
  : Aggregate phosphopeptide rows to unique phosphosites
- [`censor_by_peptide_count()`](https://adhutz.github.io/proteoSE/reference/censor_by_peptide_count.md)
  : Filter Proteins Based on Minimum Peptide Count

## SE construction and accessors

Build, extend, reshape and check the object everything else operates on.

- [`merge_se()`](https://adhutz.github.io/proteoSE/reference/merge_se.md)
  : merge_se
- [`add_assay()`](https://adhutz.github.io/proteoSE/reference/add_assay.md)
  : Add assay to se
- [`add_stats()`](https://adhutz.github.io/proteoSE/reference/add_stats.md)
  : Add statistical summaries to SummarizedExperiment
- [`add_significance()`](https://adhutz.github.io/proteoSE/reference/add_significance.md)
  : Add Significance Information to a SummarizedExperiment Object
- [`add_randna()`](https://adhutz.github.io/proteoSE/reference/add_randna.md)
  : Explore type of missingness
- [`log2fc_to_fc()`](https://adhutz.github.io/proteoSE/reference/log2fc_to_fc.md)
  : Convert Log2 Differences to Fold Change in SummarizedExperiment
  Object
- [`get_coldata()`](https://adhutz.github.io/proteoSE/reference/get_coldata.md)
  : Get column data from a SummarizedExperiment object
- [`get_rowdata()`](https://adhutz.github.io/proteoSE/reference/get_rowdata.md)
  : Get row data from a SummarizedExperiment object
- [`get_df_wide_append_assay()`](https://adhutz.github.io/proteoSE/reference/get_df_wide_append_assay.md)
  : Get Data in Wide Format with Specified/Available Assays Information
  from summarized experiment
- [`se_modify()`](https://adhutz.github.io/proteoSE/reference/se_modify.md)
  : Modify rowData or colData of a SummarizedExperiment object
- [`se_to_long()`](https://adhutz.github.io/proteoSE/reference/se_to_long.md)
  : Convert a SummarizedExperiment object to a long format data frame
- [`validate_se()`](https://adhutz.github.io/proteoSE/reference/validate_se.md)
  : Check that a SummarizedExperiment carries what a function needs

## Filtering and imputation

- [`filter_perseus()`](https://adhutz.github.io/proteoSE/reference/filter_perseus.md)
  : Filter on occurence
- [`condition_impute()`](https://adhutz.github.io/proteoSE/reference/condition_impute.md)
  : Condition-wise Imputation for Proteomics Data
- [`impute_DEP2()`](https://adhutz.github.io/proteoSE/reference/impute_DEP2.md)
  : Imputation via DEP2 while keeping original data
- [`impute_perseus()`](https://adhutz.github.io/proteoSE/reference/impute_perseus.md)
  : Impute as with perseus
- [`impute_seeded()`](https://adhutz.github.io/proteoSE/reference/impute_seeded.md)
  : Impute missing values with a reproducible, content-derived seed

## Differential testing

- [`test_diff_limma()`](https://adhutz.github.io/proteoSE/reference/test_diff_limma.md)
  : test_diff_limma
- [`test_diff_long()`](https://adhutz.github.io/proteoSE/reference/test_diff_long.md)
  : Long Test
- [`combine_limma_outputs()`](https://adhutz.github.io/proteoSE/reference/combine_limma_outputs.md)
  : Extract and Combine LIMMA Results from a List of
  SummarizedExperiments
- [`rm_batch()`](https://adhutz.github.io/proteoSE/reference/rm_batch.md)
  : Remove Batch Effects for Visualisation
- [`subset_results()`](https://adhutz.github.io/proteoSE/reference/subset_results.md)
  : Subset a Dataframe Based on Conditions, Contrasts, and Additional
  Columns

## Enrichment

GO over-representation and GSEA, plus the term wrangling around them.

- [`enrich_go_se()`](https://adhutz.github.io/proteoSE/reference/enrich_go_se.md)
  : GO term enrichment
- [`phospho_ora()`](https://adhutz.github.io/proteoSE/reference/phospho_ora.md)
  : Perform Over-representation Analysis (ORA) on Phosphoproteomics Data
- [`build_go_terms()`](https://adhutz.github.io/proteoSE/reference/build_go_terms.md)
  : Build a GO Term Parent-Offspring Relationship Table
- [`get_go_terms()`](https://adhutz.github.io/proteoSE/reference/get_go_terms.md)
  : Search GO Terms by Keyword
- [`genes_from_kegg()`](https://adhutz.github.io/proteoSE/reference/genes_from_kegg.md)
  : Retrieve Gene Data from a Specified KEGG Pathway
- [`shorten_terms()`](https://adhutz.github.io/proteoSE/reference/shorten_terms.md)
  : Shorten biological keywords or GO terms
- [`prep_gse()`](https://adhutz.github.io/proteoSE/reference/prep_gse.md)
  : Prepare ranked gene lists from a SummarizedExperiment for GSEA
- [`gse_filt()`](https://adhutz.github.io/proteoSE/reference/gse_filt.md)
  : Pre-filter GSEA Results Across Clusters
- [`reduce_terms()`](https://adhutz.github.io/proteoSE/reference/reduce_terms.md)
  : Reduce GO Term Redundancy by Removing Ancestral Terms
- [`select_diverse_terms()`](https://adhutz.github.io/proteoSE/reference/select_diverse_terms.md)
  : Select a Diverse and Balanced Set of GO Terms
- [`prep_ksea()`](https://adhutz.github.io/proteoSE/reference/prep_ksea.md)
  : Prepare KSEA input data from SummarizedExperiment object
- [`prep_ssgsea2()`](https://adhutz.github.io/proteoSE/reference/prep_ssgsea2.md)
  : Prepare Data for Single Sample Gene Set Enrichment Analysis (ssGSEA)
- [`gct_to_long()`](https://adhutz.github.io/proteoSE/reference/gct_to_long.md)
  : Convert a GCT object to a long format data frame

## Phosphoproteomics

Kinase-substrate scoring and signalome analysis via PhosR.

- [`prep_phosR()`](https://adhutz.github.io/proteoSE/reference/prep_phosR.md)
  : Prepares Phosphorylation Data for Analysis
- [`prep_phosR_from_ppe()`](https://adhutz.github.io/proteoSE/reference/prep_phosR_from_ppe.md)
  : Prepares phosphoproteomics data for PhosR analysis
- [`norm_ptm()`](https://adhutz.github.io/proteoSE/reference/norm_ptm.md)
  : Normalize PTM Intensities Against Background Protein Abundance
- [`aov_scale_phosR()`](https://adhutz.github.io/proteoSE/reference/aov_scale_phosR.md)
  : AOV Scale PhosR Function
- [`test_diff_phosR()`](https://adhutz.github.io/proteoSE/reference/test_diff_phosR.md)
  : Test Differential Phosphorylation
- [`plot_signalome_map()`](https://adhutz.github.io/proteoSE/reference/plot_signalome_map.md)
  : Plot Signalome Map
- [`module_barplot()`](https://adhutz.github.io/proteoSE/reference/module_barplot.md)
  : Create a bar plot with error bars for the given data

## Networks and literature

- [`get_network()`](https://adhutz.github.io/proteoSE/reference/get_network.md)
  : Strind-db network for goi
- [`find_kws()`](https://adhutz.github.io/proteoSE/reference/find_kws.md)
  : Retrieve UniProt Keywords by Search Term
- [`fetch_kw_accessions()`](https://adhutz.github.io/proteoSE/reference/fetch_kw_accessions.md)
  : Fetch UniProt Accessions for a Set of Keywords
- [`pubmed_query()`](https://adhutz.github.io/proteoSE/reference/pubmed_query.md)
  : Construct a PubMed Query String
- [`scopus_query()`](https://adhutz.github.io/proteoSE/reference/scopus_query.md)
  : Construct a Scopus Query String

## Plotting

- [`plot_volcano()`](https://adhutz.github.io/proteoSE/reference/plot_volcano.md)
  : Volcano Plot for Proteomics and Phosphoproteomics
- [`plot_heatmap_clustered()`](https://adhutz.github.io/proteoSE/reference/plot_heatmap_clustered.md)
  : Create a clustered heatmap from a given SummarizedExperiment object
- [`plot_correlation()`](https://adhutz.github.io/proteoSE/reference/plot_correlation.md)
  : Create a correlation plot with different conditions and labels
- [`plot_scatter()`](https://adhutz.github.io/proteoSE/reference/plot_scatter.md)
  : Create a 2D plot_scatter
- [`plot_2D_scatter()`](https://adhutz.github.io/proteoSE/reference/plot_2D_scatter.md)
  : 2-D Scatter Plot Comparing Two Differential Expression Results
- [`plot_antigen()`](https://adhutz.github.io/proteoSE/reference/plot_antigen.md)
  : Plot Antigen Intensities and Differences
- [`plot_antigen_missing()`](https://adhutz.github.io/proteoSE/reference/plot_antigen_missing.md)
  : Plot Antigen Missing Data Visualization
- [`plot_individuals()`](https://adhutz.github.io/proteoSE/reference/plot_individuals.md)
  : Plot Individual Antigen Differences
- [`plot_overlap()`](https://adhutz.github.io/proteoSE/reference/plot_overlap.md)
  : Plot Overlap of Antigen Intensity Differences
- [`theme_proteoSE()`](https://adhutz.github.io/proteoSE/reference/theme_proteoSE.md)
  : Custom theme for ggplot2
- [`to_pdf()`](https://adhutz.github.io/proteoSE/reference/to_pdf.md) :
  Plot to pdf
- [`flatten_plot_points()`](https://adhutz.github.io/proteoSE/reference/flatten_plot_points.md)
  : Flatten point layers of a ggplot for lightweight vector export
- [`save_flattened_plot()`](https://adhutz.github.io/proteoSE/reference/save_flattened_plot.md)
  : Flatten and save a ggplot as an Illustrator-friendly PDF

## Reproducible pipelines

Record an analysis as a recipe, replay it, and draft its methods
paragraph.

- [`proteoSE_pipeline()`](https://adhutz.github.io/proteoSE/reference/proteoSE_pipeline.md)
  [`print(`*`<proteoSE_pipeline>`*`)`](https://adhutz.github.io/proteoSE/reference/proteoSE_pipeline.md)
  : Build a reproducible analysis pipeline
- [`add_step()`](https://adhutz.github.io/proteoSE/reference/add_step.md)
  : Add a step to a pipeline
- [`run_pipeline()`](https://adhutz.github.io/proteoSE/reference/run_pipeline.md)
  : Run a pipeline
- [`pipeline_result()`](https://adhutz.github.io/proteoSE/reference/pipeline_result.md)
  : The object a pipeline produced
- [`write_methods()`](https://adhutz.github.io/proteoSE/reference/write_methods.md)
  : Draft the methods paragraph for a pipeline

## Reports and export

- [`qc_report()`](https://adhutz.github.io/proteoSE/reference/qc_report.md)
  : Render a quality-control report to a self-contained HTML file
- [`write_prot()`](https://adhutz.github.io/proteoSE/reference/write_prot.md)
  : Write proteomics data to a file
- [`write_phos()`](https://adhutz.github.io/proteoSE/reference/write_phos.md)
  : Write phosphoproteomics data to a file
- [`prep_ipath3()`](https://adhutz.github.io/proteoSE/reference/prep_ipath3.md)
  : Prepare iPATH3 annotation tables from proteomics results

## Experiment design

- [`plan_experiment()`](https://adhutz.github.io/proteoSE/reference/plan_experiment.md)
  : Plan Experimental Design with Flexible Batching
- [`block_randomize()`](https://adhutz.github.io/proteoSE/reference/block_randomize.md)
  : Evenly spread/randomize samples into manageable blocks for
  batch-processing

## Interactive browsing

- [`se_to_isee()`](https://adhutz.github.io/proteoSE/reference/se_to_isee.md)
  : Make se compatible to iSEE
- [`isee_mini()`](https://adhutz.github.io/proteoSE/reference/isee_mini.md)
  : Create iSEE app with all custom panels
- [`make_mini()`](https://adhutz.github.io/proteoSE/reference/make_mini.md)
  : Minimize results
- [`run_dep_lfq_app()`](https://adhutz.github.io/proteoSE/reference/run_dep_lfq_app.md)
  : Launch the DEP2 LFQ Shiny application

## Options and cache

- [`proteoSE_verbose()`](https://adhutz.github.io/proteoSE/reference/proteoSE_verbose.md)
  : Turn proteoSE progress messages on or off
- [`proteoSE_cache_info()`](https://adhutz.github.io/proteoSE/reference/proteoSE_cache_info.md)
  : Inspect the proteoSE API cache
- [`proteoSE_cache_clear()`](https://adhutz.github.io/proteoSE/reference/proteoSE_cache_clear.md)
  : Empty the proteoSE API cache

## Utilities

- [`split_genes()`](https://adhutz.github.io/proteoSE/reference/split_genes.md)
  : Handling of columns with multiple entries
- [`extract_by_protein_id()`](https://adhutz.github.io/proteoSE/reference/extract_by_protein_id.md)
  : Extract values by protein ID position within semicolon-separated
  columns
- [`clean_values_colwise()`](https://adhutz.github.io/proteoSE/reference/clean_values_colwise.md)
  : Clean String Values Column-Wise
- [`center_substring()`](https://adhutz.github.io/proteoSE/reference/center_substring.md)
  : Extract the centered substring of a given length from an input
  string
- [`compare_dataframes_full()`](https://adhutz.github.io/proteoSE/reference/compare_dataframes_full.md)
  : Compare two data frames and report differences column by column
- [`save_session_report()`](https://adhutz.github.io/proteoSE/reference/save_session_report.md)
  : Save R Session Info and Package Usage Report
