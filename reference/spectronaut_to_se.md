# Read in Spectronaut Output

This function reads in data from Spectronaut output, cleans and formats
the data and finally returns the data as a summarized experiment.

## Usage

``` r
spectronaut_to_se(
  candidates = NULL,
  report = NULL,
  contrasts = NULL,
  conditionSetup = NULL,
  quant_col = "log2quantity"
)
```

## Arguments

- candidates:

  Character string representing the path to the candidates file.
  Alternatively, a data frame can be passed.

- report:

  Character string representing the path to the report file.
  Alternatively, a data frame can be passed.

- contrasts:

  Character vector representing the contrasts.

- conditionSetup:

  Character string representing the path to the condition setup file.
  Alternatively, a data frame can be passed.

- quant_col:

  Character string representing the column name for the quantification
  data (default: "log2quantity"). If other than "log2quantiy", data is
  log2 transformed in the process!

## Value

A data frame with the processed and merged data.
