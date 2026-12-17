# Compare two data frames and report differences column by column

Produces a structured comparison report between two data frames,
including dimension checks, column name alignment, per-column match
statistics, and a detailed diff via
[`waldo::compare()`](https://waldo.r-lib.org/reference/compare.html).
Only columns present in both data frames are compared.

## Usage

``` r
compare_dataframes_full(df1, df2, max_diffs = Inf)
```

## Arguments

- df1:

  A data frame. Used as the reference (left-hand side) frame.

- df2:

  A data frame. Compared against `df1` (right-hand side).

- max_diffs:

  Integer or `Inf`. Maximum number of differences shown by
  [`waldo::compare()`](https://waldo.r-lib.org/reference/compare.html).
  Defaults to `Inf` (show all).

## Value

A data frame (invisibly) with one row per common column and the
following columns:

- column:

  Column name.

- all_match:

  Logical. `TRUE` if `identical(df1[[col]], df2[[col]])`, meaning all
  values *and* NA positions are identical.

- matching_rows:

  Integer. Number of rows where values are equal, counting NA-vs-NA as a
  match.

- na_in_df1:

  Integer. Number of `NA` values in `df1[[col]]`.

- na_in_df2:

  Integer. Number of `NA` values in `df2[[col]]`.

- na_both:

  Integer. Number of rows where both `df1[[col]]` and `df2[[col]]` are
  `NA` (these are counted as matches).

- total_rows:

  Integer. Total number of rows (from `df1`).

- match_pct:

  Numeric. Percentage of matching rows (including NA-vs-NA) out of
  `total_rows`, rounded to one decimal. Meaningful only when
  `nrow(df1) == nrow(df2)`.

## Details

The function prints a human-readable report to the console via
[`cat()`](https://rdrr.io/r/base/cat.html) and
[`print()`](https://rdrr.io/r/base/print.html), covering:

- Row and column dimensions of each data frame.

- Whether column names are identical.

- A warning if the two frames have different columns, listing columns
  exclusive to each.

- A per-column summary table (see **Value**).

- Lists of fully matched and mismatched columns.

- A detailed diff from
  [`compare`](https://waldo.r-lib.org/reference/compare.html).

Note: `matching_rows` and `match_pct` treat NA-vs-NA as a match,
consistent with [`identical`](https://rdrr.io/r/base/identical.html).
Use `na_both` to see how many of those matches are NA pairs rather than
equal values.

## See also

[`compare`](https://waldo.r-lib.org/reference/compare.html) for the
underlying diff engine.

## Examples

``` r
df1 <- data.frame(id = 1:3, val = c("a", NA, "c"))
df2 <- data.frame(id = 1:3, val = c("a", NA, "c"))
result <- compare_dataframes_full(df1, df2)
#> === DATAFRAME COMPARISON REPORT ===
#> 
#> Dimensions:
#>   df1: 3 rows, 2 columns
#>   df2: 3 rows, 2 columns
#> 
#> Column names match: TRUE 
#> 
#> === COLUMN-BY-COLUMN ===
#> 
#>     column all_match matching_rows na_in_df1 na_in_df2 na_both total_rows
#> id      id      TRUE             3         0         0       0          3
#> val    val      TRUE             3         1         1       1          3
#>     match_pct
#> id        100
#> val       100
#> 
#> === FULLY MATCHED COLUMNS (100%) ===
#>  id, val 
#> 
#> === COLUMNS WITH DIFFERENCES ===
#> None - all common columns are identical!
#> 
#> === DETAILED DIFFERENCES (waldo) ===
#> 
#> ✔ No differences
```
