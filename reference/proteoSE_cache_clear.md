# Empty the proteoSE API cache

Deletes every cached API response. The next call to a network function
fetches fresh data.

## Usage

``` r
proteoSE_cache_clear()
```

## Value

Invisibly, the number of bytes freed.

## See also

[`proteoSE_cache_info()`](https://adhutz.github.io/proteoSE/reference/proteoSE_cache_info.md)

## Examples

``` r
if (FALSE) { # \dontrun{
proteoSE_cache_clear()
} # }
```
