# Normalize PTM Intensities Against Background Protein Abundance

Normalizes post-translational modification (PTM) intensities against
their corresponding background protein abundances using a ratio-median
approach. For each PTM feature \\i\\ and sample \\j\\, the normalized
value is:

\$\$ \hat{x}\_{ij} = \frac{PTM\_{ij} / BKG\_{ij}}{median(PTM_i) /
median(BKG_i)} \times median(PTM_i) \$\$

which simplifies to \\PTM\_{ij} / BKG\_{ij} \times median(BKG_i)\\,
correcting each PTM measurement for the abundance of its parent protein
while rescaling to a biologically interpretable range.

Column alignment between PTM and background assays is performed on the
alphabetically sorted intersection of shared sample names, then restored
to the original PTM sample order before output.

## Usage

``` r
norm_ptm(
  bkg_se,
  ptm_se,
  id_bkg,
  id_ptm,
  assay_bkg,
  assay_ptm,
  bkg_na = c("set_as_na", "use_ptm"),
  return_unmatched = TRUE
)
```

## Arguments

- bkg_se:

  A `SummarizedExperiment` containing the background (protein-level)
  abundance data. Rows are proteins; columns are samples.

- ptm_se:

  A `SummarizedExperiment` containing PTM-level abundance data. Rows are
  PTM features; columns are samples.

- id_bkg:

  Character scalar. Name of the `rowData` column in `bkg_se` that holds
  the gene/protein identifiers used for matching (e.g., `"gene_name"`).

- id_ptm:

  Character scalar. Name of the `rowData` column in `ptm_se` that holds
  the gene/protein identifiers used to look up each PTM's parent protein
  in `bkg_se` (e.g., `"gene_name"`).

- assay_bkg:

  Character scalar. Name of the assay in `bkg_se` to use as background
  (e.g., `"spectronaut_assay_prot"`).

- assay_ptm:

  Character scalar. Name of the assay in `ptm_se` to normalize (e.g.,
  `"spectronaut_assay_ptm"`).

- bkg_na:

  Character scalar. Strategy for PTM rows whose parent protein has no
  match in `bkg_se`. One of:

  `"set_as_na"`

  :   (default) Leave unmatched rows as `NA` in the normalized assay.
      Safe and explicit – downstream analyses will see these rows as
      missing.

  `"use_ptm"`

  :   Copy the raw (uncorrected) PTM values into the normalized assay
      for unmatched rows. Use with caution: these values are not
      background-corrected and will be on a different scale.

- return_unmatched:

  Logical. If `TRUE` (default), the function returns a named list with
  components `norm_se` (the normalized `SummarizedExperiment`) and
  `unmatched_ptm` (a `SummarizedExperiment` of PTM rows for which no
  background protein was found). If `FALSE`, returns only `norm_se`
  directly.

## Value

If `return_unmatched = TRUE`: a named `list` with:

- `norm_se`:

  A `SummarizedExperiment` with two assays: `norm_spectronaut_assay_ptm`
  (normalized values) and `spectronaut_assay_ptm` (original PTM values),
  plus a `bkg_match_found` logical column appended to `rowData`.

- `unmatched_ptm`:

  A `SummarizedExperiment` containing the subset of `ptm_se` rows with
  no background match.

If `return_unmatched = FALSE`: the `norm_se` `SummarizedExperiment`
directly.

## Details

**Matching logic.** Each PTM row is matched to its parent protein by
comparing `rowData(ptm_se)[[id_ptm]]` against
`rowData(bkg_se)[[id_bkg]]` using
[`match()`](https://rdrr.io/r/base/match.html), which returns the first
hit. If a gene appears multiple times in `bkg_se`, only the first row is
used as the background reference.

**Column alignment.** Only columns (samples) present in both `bkg_se`
and `ptm_se` are used. Samples exclusive to either input are dropped
with a warning. Alignment is performed on alphabetically sorted column
names; the original PTM column order is restored in the output.

**Background medians of zero.** If the median background abundance for
any row is zero, division will produce `Inf` values. A warning is
issued, but computation proceeds. Consider filtering such rows upstream.

**`bkg_match_found` flag.** A logical column is appended to `rowData` of
the output `SummarizedExperiment` indicating whether a background
protein was found for each PTM row (`TRUE`) or not (`FALSE`).

## Normalization formula

For matched PTM row \\i\\ and sample column \\j\\: \$\$ \hat{x}\_{ij} =
\frac{PTM\_{ij}}{BKG\_{ij}} \div \frac{median_i(PTM)}{median_i(BKG)}
\times median_i(PTM) \$\$ Medians are computed across samples ignoring
`NA`s.

## References

Tuechler N, Burtscher ML, et al. (2025). Dynamic multi-omics and
mechanistic modeling approach uncovers novel mechanisms of kidney
fibrosis progression. *Molecular Systems Biology*, 21(8):1030-1065.
[doi:10.1038/s44320-025-00116-2](https://doi.org/10.1038/s44320-025-00116-2)

GitHub:
<https://github.com/saezlab/kidneyfibrosis_multiomicsmodel_paper>

## See also

[`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html),
[`assay`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html),
[`rowData`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)

## Examples

``` r
if (FALSE) { # \dontrun{
result <- norm_ptm(
  bkg_se    = my_protein_se,
  ptm_se    = my_ptm_se,
  id_bkg    = "gene_name",
  id_ptm    = "gene_name",
  assay_bkg = "spectronaut_assay_prot",
  assay_ptm = "spectronaut_assay_ptm",
  bkg_na    = "set_as_na",
  return_unmatched = TRUE
)

norm_se       <- result$norm_se
unmatched_se  <- result$unmatched_ptm
} # }
```
