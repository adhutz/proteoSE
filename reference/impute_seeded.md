# Impute missing values with a reproducible, content-derived seed

Generates a deterministic seed by hashing the input object, ensuring
identical objects always produce identical imputation results regardless
of processing order. The seed combines a user-supplied base seed with an
xxhash64 hash of the object, keeping results distinct across different
datasets while remaining fully reproducible.

## Usage

``` r
impute_seeded(x, impute_fun, base_seed = 42, ...)
```

## Arguments

- x:

  A `SummarizedExperiment` object (or any R object) containing missing
  values to impute.

- impute_fun:

  Function. The imputation function to apply to `x`. Must accept `x` as
  its first argument.

- base_seed:

  Integer. Base value added to the object-derived hash seed. Default
  `42`. Change this to shift all seeds systematically (e.g. for
  sensitivity analysis).

- ...:

  Additional arguments passed to `impute_fun`.

## Value

The result of `impute_fun(x, ...)`, with missing values imputed.

## Details

The seed is computed as:

1.  Hash `x` using
    [`digest`](https://eddelbuettel.github.io/digest/man/digest.html)
    with `algo = "xxhash64"`.

2.  Convert the first 7 hex characters to an integer via
    `strtoi(..., base = 16)`.

3.  Add `base_seed` to ensure the result stays well within
    `.Machine$integer.max`.

[`set.seed()`](https://rdrr.io/r/base/Random.html) is called immediately
before `impute_fun`, so any random state set elsewhere in the session
does not affect the result.

## See also

[`digest`](https://eddelbuettel.github.io/digest/man/digest.html)

## Examples

``` r
if (FALSE) { # \dontrun{
library(SummarizedExperiment)
library(imputeLCMD)

# Using QRILC imputation
se_imputed <- impute_seeded(se, impute_fun = impute.QRILC)

# With a different base seed for sensitivity analysis
se_imputed_alt <- impute_seeded(se, impute_fun = impute.QRILC, base_seed = 100)

# Passing extra arguments to the imputation function
se_imputed <- impute_seeded(se, impute_fun = impute.QRILC, tune.sigma = 0.5)
} # }
```
