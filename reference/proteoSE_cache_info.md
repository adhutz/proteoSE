# Inspect the proteoSE API cache

Reports where the on-disk cache of external API responses lives and what
it currently holds. See the "Caching" section of
[proteoSE-package](https://adhutz.github.io/proteoSE/reference/proteoSE-package.md).

## Usage

``` r
proteoSE_cache_info()
```

## Value

Invisibly, a list with elements `dir`, `n` (number of entries), `size`
(total bytes), `oldest` and `newest` (entry modification times, or `NA`
when the cache is empty). The same information is printed as a message.

## See also

[`proteoSE_cache_clear()`](https://adhutz.github.io/proteoSE/reference/proteoSE_cache_clear.md)

## Examples

``` r
proteoSE_cache_info()
#> proteoSE cache: 0 entries, 0 bytes
#>   /home/runner/.cache/R/proteoSE
```
