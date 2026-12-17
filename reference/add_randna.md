# Explore type of missingness

Add column to rowData that specifies for each row if values are missing
at random or not (MAR vs MNAR). The method is very rudimentary:

1.  Missing values are replaced by zeros, measured values by 1.

2.  ANOVA between conditions is performed to determine significant
    differences of the mean.

3.  Rows with p-values \< 0.05 are termed missing not at random.

## Usage

``` r
add_randna(se)
```

## Arguments

- se:

  A SummarizedExperiment object.

## Value

se with added rowData column
