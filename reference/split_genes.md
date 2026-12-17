# Handling of columns with multiple entries

Split columns with multiple entries (need to be separated by a
semicolon) into multiple rows with one entry each.

## Usage

``` r
split_genes(table, colname = "gene_names", keep_all = FALSE, sep = ";")
```

## Arguments

- table:

  dataframe

- colname:

  column that needs to be split (e.g., gene_names, protein_ids)

- keep_all:

  if TRUE, all entries are retained in additional rows. If FALSE, only
  the first name/id is kept.

- sep:

  separator

## Value

table with split entries
