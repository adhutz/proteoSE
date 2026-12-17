# Extract values by protein ID position within semicolon-separated columns

For each row, finds the position of `protein_id` within the
semicolon-separated `protein_accessions` column and extracts the value
at that same position from every other character column that shares the
same split-length structure. This converts group-level (multi-entry)
columns into single-entry columns aligned to the focal protein.

## Usage

``` r
extract_by_protein_id(
  df,
  protein_col = "protein_id",
  match_col = "protein_accessions",
  sep = ";"
)
```

## Arguments

- df:

  A data frame containing at least the columns specified by
  `protein_col` and `match_col`.

- protein_col:

  Character scalar. Name of the column holding the single protein
  identifier to locate (default: `"protein_id"`).

- match_col:

  Character scalar. Name of the column whose semicolon-separated entries
  are searched for `protein_col` (default: `"protein_accessions"`).

- sep:

  Character scalar. Separator used to split multi-value columns
  (default: `";"`).

## Value

A data frame with the same dimensions as `df`. All character columns
whose entry counts (after splitting by `sep`) match those of `match_col`
are updated so that each cell contains only the value at the position of
the focal protein. Rows where the protein ID cannot be found in
`match_col` receive `NA` in all updated columns; a message reports the
number of such unmatched rows.

## Details

The function:

1.  Splits `match_col` on `sep` to obtain per-row entry vectors and
    records their lengths.

2.  Uses [`match()`](https://rdrr.io/r/base/match.html) to find the
    1-based position of each `protein_col` value within the
    corresponding entry vector.

3.  Identifies candidate columns (all columns except `protein_col`) that
    are (a) of type character and (b) have the same per-row split-length
    as `match_col`.

4.  Replaces each such column's cell with the value at the matched
    position (or `NA_character_` when no match or position is out of
    bounds).

## Examples

``` r
if (FALSE) { # \dontrun{
df <- data.frame(
  protein_id          = c("P001", "P003"),
  protein_accessions  = c("P001;P002", "P003;P004"),
  genes               = c("GeneA;GeneB", "GeneC;GeneD"),
  stringsAsFactors    = FALSE
)
extract_by_protein_id(df)
} # }
```
