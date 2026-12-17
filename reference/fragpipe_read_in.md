# fragpipe to se

Reads in fragpipe or other output and creates a summarized experiment.

## Usage

``` r
fragpipe_read_in(
  file,
  gene_column = "gene",
  protein_column = "protein_id",
  sep = "_rep_",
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

- experimental_design:

  dataframe with information regarding samples. If not specified, sample
  names and groups are read automatically (start with "log2quantity\_"),
  end with "\_r" followed by replicate number.

## Value

summarized experiment

## Details

Mandatory columns: sample (sample name), condition (treatment),
replicate
