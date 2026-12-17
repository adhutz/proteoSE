# Filter on occurence

Filters proteins with too many missing values. Parameters mimic the
options given by Perseus.

## Usage

``` r
filter_perseus(se, perc_na = 0.33, filter_mode = "each_group")
```

## Arguments

- se:

  summarized experiment

- perc_na:

  fraction of missing values that is tolerated

- filter_mode:

  "each_group": perc_na in every group; "one_group": perc_na in at least
  one group; "total": perc_na across all samples.

## Value

summarized experiment without entries with too many missing values
