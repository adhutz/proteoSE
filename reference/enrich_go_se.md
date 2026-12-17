# GO term enrichment

Performs GO-term enrichment via clusterprofiler for all contrasts of a
summarized experiment. Results are added to the metadata.

## Usage

``` r
enrich_go_se(
  se,
  col_names = c(),
  simplify = TRUE,
  ont = "all",
  keyType = "SYMBOL",
  OrgDb = "org.Hs.eg.db",
  pvalueCutoff = 1
)
```

## Arguments

- se:

  with t-test results (e.g. via DEP2 test_diff())

- col_names:

  name of columns on that enrichment is performed. If left empty, all
  columns ending with "\_diff" are selected.

- simplify:

  Should similar terms be merged (sim \> 0.7)

- ont:

  ontology

- keyType:

  Type of identifier

- OrgDb:

  Organism

- pvalueCutoff:

  significance threshold

## Value

se with GO-term enrichment in metadata
