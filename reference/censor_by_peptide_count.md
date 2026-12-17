# Filter Proteins Based on Minimum Peptide Count

Sets protein quantifications to `NA` when fewer than the minimum number
of stripped peptide sequences were used for quantification in a given
sample. Optionally removes proteins that become all-`NA` across all
filtered assays after filtering.

## Usage

``` r
censor_by_peptide_count(
  se,
  min_pep = 2,
  peptide_count_pattern = "Nr_Of_Stripped_Sequences_Used_For_Quantification$",
  remove_all_na = TRUE,
  assays_to_filter = NULL,
  verbose = TRUE
)
```

## Arguments

- se:

  A `SummarizedExperiment` object.

- min_pep:

  Integer. Minimum number of peptides required for a quantification to
  be retained. Values below this threshold are set to `NA`. Default `2`.

- peptide_count_pattern:

  Character. Regular expression used to identify columns in the
  wide-format data that contain peptide counts. Default matches
  Spectronaut output
  (`"Nr_Of_Stripped_Sequences_Used_For_Quantification$"`).

- remove_all_na:

  Logical. If `TRUE`, removes proteins that are all-`NA` across *all*
  filtered assays after the masking step. Proteins with data surviving
  in at least one filtered assay are retained. Default `TRUE`.

- assays_to_filter:

  Character vector of assay names to apply filtering to. If `NULL`, all
  assays in `se` are filtered. Default `NULL`.

- verbose:

  Logical. If `TRUE`, prints filtering statistics at each step including
  the number of new `NA`s introduced per assay and proteins removed.
  Default `TRUE`.

## Value

A `SummarizedExperiment` object with assay values below the peptide
threshold replaced by `NA` in place. No new assays are created. If
`remove_all_na = TRUE`, rows that are entirely `NA` across all filtered
assays are dropped.

## Details

Sample-to-peptide-column matching tolerates a `_rep` infix in column
names (e.g. `ko_ang2_rep1_raw_...` is normalised to `ko_ang2_1_raw_...`
before matching against sample names). If multiple peptide count columns
match a sample, the first match is used with a warning. `NA` peptide
counts are treated conservatively as failing the threshold.

Requires the helper function `get_df_wide` to be available in the
session; the function checks for this and stops with an informative
message if it is not found.

## See also

[`assay`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html),
[`assayNames`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)

## Examples

``` r
if (FALSE) { # \dontrun{
# Filter using default settings (min 2 peptides, all assays)
se_filtered <- censor_by_peptide_count(se)

# Require at least 3 peptides, only applied to the log2 assay
se_filtered <- censor_by_peptide_count(
  se,
  min_pep          = 3,
  assays_to_filter = "log2_intensity",
  remove_all_na    = FALSE
)
} # }
```
