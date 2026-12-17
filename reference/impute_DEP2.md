# Imputation via DEP2 while keeping original data

Utilizes the DEP2::impute() function to replace missing values. In
addition, original raw data is retained in an additional assay.

## Usage

``` r
impute_DEP2(
  se,
  fun = c("bpca", "knn", "QRILC", "MLE", "MinDet", "MinProb", "man", "min", "zero",
    "mixed", "nbavg"),
  ...
)
```

## Arguments

- se:

  with missing data

- fun:

  Imputation function/method passed to `DEP2::impute()`; one of the
  methods in the default vector (e.g. `"bpca"`, `"knn"`, `"QRILC"`,
  `"MinProb"`). The first element is used by default.

- ...:

  parameters for DEP2::impute()

## Value

se with imputed data in the main assay and raw data in another assay
