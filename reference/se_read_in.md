# Create se from MaxQuant

Reads in MaxQuant or other output and creates a summarized experiment.

## Usage

``` r
se_read_in(
  file,
  gene_column = "gene_names",
  protein_column = "protein_ids",
  sep = "_rep_",
  filt = c("reverse", "only_identified_by_site", "potential_contaminant"),
  keep_all_proteins = F,
  keep_all_genes = F,
  experimental_design = ""
)
```

## Arguments

- file:

  path to proteinGroups or similar file

- gene_column:

  name of gene_name column after janitor

- protein_column:

  name of protein column after janitor

- sep:

  character describing the separator between sample name and replicate
  number (e.g. "*rep*", "\_r")

- filt:

  character vector of column names used for filtering. Genes with a "+"
  will be dropped.

- keep_all_proteins:

  if FALSE, only first protein per protein-group is kept. If TRUE,
  entries are split in multiple rows

- keep_all_genes:

  if FALSE, only first gene per protein-group is kept. If TRUE, entries
  are split in multiple rows

- experimental_design:

  dataframe with information regarding samples. If not specified, sample
  names and groups are read automatically (start with "lfq_intensity"),
  end with "\_r" followed by replicate number.

## Value

summarized experiment

## Details

Mandatory columns: sample (sample name), condition (treatment),
replicate
