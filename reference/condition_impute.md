# Condition-wise Imputation for Proteomics Data

`condition_impute` imputes missing values in a proteomics dataset on a
condition-wise basis. It supports various imputation methods and allows
filtering rows based on the percentage of measured or missing values,
with customizable logical operators.

## Usage

``` r
condition_impute(
  se,
  fun = c("QRILC", "bpca", "knn", "MLE", "MinDet", "MinProb", "man", "min", "zero",
    "mixed", "nbavg", "RF", "GSimp"),
  percent = 0.3,
  percent_type = c("measured", "NA"),
  logical_operator = ">",
  ...
)
```

## Arguments

- se:

  SummarizedExperiment Proteomics data in a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object.

- fun:

  Character Imputation method to use. Available options include:
  `"QRILC"`, `"bpca"`, `"knn"`, `"MLE"`, `"MinDet"`, `"MinProb"`,
  `"man"`, `"min"`, `"zero"`, `"mixed"`, `"nbavg"`, `"RF"`, `"GSimp"`.
  See
  [`impute,MSnSet-method`](https://lgatto.github.io/MSnbase/reference/impute.html),
  [`manual_impute`](https://rdrr.io/pkg/DEP2/man/manual_impute.html),
  and [`missForest`](https://rdrr.io/pkg/missForest/man/missForest.html)
  for details.

- percent:

  Numeric A value between 0 and 1 specifying the percentage threshold
  for filtering rows based on measured or missing values.

- percent_type:

  Character Specifies whether to filter rows based on the percentage of
  measured (`"measured"`) or missing (`"NA"`) values.

- logical_operator:

  Character Logical operator to apply for filtering rows. Options are:
  `">"`, `"<"`, `">="`, `"<="`, `"=="`, `"!="`.

- ...:

  Additional arguments for specific imputation methods. For example:

  - `man`:
    [`manual_impute`](https://rdrr.io/pkg/DEP2/man/manual_impute.html)
    supports `shift` and `scale`.

  - `RF`:
    [`missForest`](https://rdrr.io/pkg/missForest/man/missForest.html)
    supports `ntree` and `parallelize`.

  - Other methods: See
    [`impute,MSnSet-method`](https://lgatto.github.io/MSnbase/reference/impute.html).

## Value

A
[`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
object with imputed values.

## Examples

``` r
if (FALSE) { # \dontrun{
# Example usage with SummarizedExperiment data
# Impute NA in rows where more than 30% of values are measured
imputed_se <- condition_impute(se, 
                               fun = "man", 
                               percent = 0.3, 
                               percent_type = "measured", 
                               logical_operator = ">",
                               shift = 1.8, scale = 0.3)

# Impute NA in rows where more than 70% of values are missing
imputed_se <- condition_impute(se, 
                               fun = "knn", 
                               percent = 0.7, 
                               percent_type = "NA", 
                               logical_operator = ">",
                               k = 5, rowmax = 0.8)

# Impute NA in rows where missing values are <=50%
imputed_se <- condition_impute(se, 
                               fun = "QRILC", 
                               percent = 0.5, 
                               percent_type = "NA", 
                               logical_operator = "<=")

} # }
```
