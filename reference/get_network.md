# Strind-db network for goi

Creates a network with known protein-protein interactions and maps
expression values to nodes.

## Usage

``` r
get_network(
  genes,
  species = 9606,
  expression_data = NA,
  expand = FALSE,
  add_nodes = NA,
  network_type = "functional",
  score = 900,
  common_legend = FALSE,
  node_deg_above = NA
)
```

## Arguments

- genes:

  List or vector of gene symbols

- species:

  ID of species (human = 9606)

- expression_data:

  dataframe containing a column "gene_names" and additional columns
  containing numeric values

- expand:

  if TRUE, the network is expanded with additional known interactors

- add_nodes:

  Number of additional interactor nodes to add when expanding the
  network (passed to the STRING query); `NA` to add none.

- network_type:

  either "functional" or "physical". If "physical", only genes with a
  physical interaction are connected (e.g. complexes)

- score:

  minimal score for a drawn interaction.

- common_legend:

  If TRUE, minimal and maximal values for the legend are calculated
  across all columns

- node_deg_above:

  Number specifiying which genes should be deleted from the network
  (e.g. if 0, all genes with zero interaction partners are removed)

## Value

string network with integrated numeric values (fold-changes, lfq-values,
...)
