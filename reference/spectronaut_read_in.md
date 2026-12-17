# Spectronaut to se

Reads in spectronaut or other output and creates a summarized
experiment.

## Usage

``` r
spectronaut_read_in(
  file,
  gene_column = "genes",
  protein_column = "uni_prot_ids",
  sep = "_rep_",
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

- keep_all_proteins:

  if FALSE, only first protein per protein-group is kept. If TRUE,
  entries are split in multiple rows

- keep_all_genes:

  if FALSE, only first gene per protein-group is kept. If TRUE, entries
  are split in multiple rows

- experimental_design:

  dataframe with information regarding samples. If not specified, sample
  names and groups are read automatically (start with "log2quantity\_"),
  end with "\_r" followed by replicate number.

## Value

summarized experiment

## Details

Mandatory columns: sample (sample name), condition (treatment),
replicate
