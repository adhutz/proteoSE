# Minimize results

Reduces the columns of rowData to the minimum. Names and IDs of genes
and proteins are retained together with t-test results including fold
change, p-value, adjusted p-value and if the result is significant (adj.
p-value \<0.05).

## Usage

``` r
make_mini(se)
```

## Arguments

- se:

  summarized Experiment

## Value

se summarized Experiment with reduced rowData
