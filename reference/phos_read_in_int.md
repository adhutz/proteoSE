# Read in Phosphoproteomics Data and Perform Initial Processing

This function reads in phosphoproteomics data from the "Phospho
(STY)Sites.txt" MaxQuant output, processes it by splitting protein
groups, filtering low-quality hits, and expanding the site table. It
also creates site IDs and makes gene names unique. In the end, it
returns a SummarizedExperiment. Experimental design can be provided or
generated automatically if not provided.

## Usage

``` r
phos_read_in_int(
  file,
  gene_column = "gene_names",
  protein_column = "proteins",
  sep = "_rep_",
  filt = c("reverse", "potential_contaminant"),
  keep_all_proteins = F,
  keep_all_genes = F,
  experimental_design = ""
)
```

## Arguments

- file:

  A string representing the file path of the tab-delimited
  phosphoproteomics data.

- gene_column:

  A string representing the name of the gene column in the input data.
  Default is "gene_names".

- protein_column:

  A string representing the name of the protein column in the input
  data. Default is "proteins".

- sep:

  A string used as the separator for intensity columns in the input
  data. Default is "*rep*".

- filt:

  A character vector containing the filters to apply for false and
  low-quality hits. Default is c("reverse", "potential_contaminant").

- keep_all_proteins:

  A boolean indicating whether to keep all proteins when splitting
  protein groups. Default is FALSE.

- keep_all_genes:

  A boolean indicating whether to keep all genes when splitting protein
  groups. Default is FALSE.

- experimental_design:

  A data.frame containing the experimental design information. Default
  is an empty string.

## Value

A summarizedExperiment containing the phosphoproteomics data.

## Examples

``` r
if (FALSE) { # \dontrun{
# Assuming "Phospho (STY)Sites.txt" is a valid MaxQuant phosphoproteomics data file
processed_data <- phos_read_in_int("Phospho (STY)Sites.txt")
} # }
```
