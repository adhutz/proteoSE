# Prepares phosphoproteomics data for PhosR analysis

This function processes phosphoproteomics data, calculates
kinase-substrate scores, and generates predictions for the given data.
It also generates color palettes for visualization.

## Usage

``` r
prep_phosR_from_ppe(
  ppe,
  species = "human",
  numMotif = 5,
  numSub = 1,
  top = 30,
  assay = "z_scored"
)
```

## Arguments

- ppe:

  Phosphoproteomics data object

- species:

  Species of the data, one of "human", "mouse", or "rat" (default:
  "human")

- numMotif:

  Number of motifs to use (default: 5)

- numSub:

  Number of substrates to use (default: 1)

- top:

  Number of top kinases to consider (default: 30)

- assay:

  Type of assay data to use (default: "z_scored")

## Value

A list containing kinaseSubstrateScore, kinaseSubstratePred, mat,
kinase_all_color, kinase_signalome_color, and seq
