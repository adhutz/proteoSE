# Clean String Values Column-Wise

This function cleans string values by:

- Converting to lowercase.

- Replacing all whitespace with underscores.

- Replacing non-alphanumeric characters (except underscores) with
  underscores.

- Collapsing multiple underscores into a single underscore.

- Removing leading and trailing underscores.

- Replacing the micro sign (Unicode U+00B5) with `u`, and notifying the
  user if replacements occur.

## Usage

``` r
clean_values_colwise(x)
```

## Arguments

- x:

  A character vector to be cleaned.

## Value

A character vector with cleaned values.

## Examples

``` r
library(dplyr)
#> 
#> Attaching package: ‘dplyr’
#> The following objects are masked from ‘package:stats’:
#> 
#>     filter, lag
#> The following objects are masked from ‘package:base’:
#> 
#>     intersect, setdiff, setequal, union
library(stringr)

data <- data.frame(
  raw_column = c("10\u00b5g", "\u00b5mol/L", "Hello \u00b5World")
)

data_clean <- data %>%
  mutate(cleaned_column = clean_values_colwise(raw_column))
#> Note: Replaced 'µ' with 'u' in the input.
```
