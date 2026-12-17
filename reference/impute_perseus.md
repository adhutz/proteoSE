# Impute as with perseus

Imputes missing values in a summarized experiment similar to Perseus.
Missing values are replaced by drawing from a left shifted gaussian
distribution that is calculated based on either individual samples or
all measurements.

## Usage

``` r
impute_perseus(se, width = 0.3, downshift = 1.8, per_col = T)
```

## Arguments

- se:

  summarized experiment

- width:

  width of gaussian distribution

- downshift:

  shift of gaussian distribution

- per_col:

  if distribution should be calculated per column (sample) or accross
  all samples

## Value

summarized experiment without missing values
