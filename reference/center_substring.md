# Extract the centered substring of a given length from an input string

This function extracts a substring of length `n` from the center of the
input string. If `n` is greater than the length of the input string, the
entire input string is returned.

## Usage

``` r
center_substring(input_string, n)
```

## Arguments

- input_string:

  A character string from which the centered substring will be
  extracted.

- n:

  An integer specifying the length of the substring to be extracted.

## Value

A character string representing the centered substring of the input
string.

## Examples

``` r
center_substring("hello", 3) # returns "ell"
#> [1] "ell"
center_substring("world", 2) # returns "or"
#> [1] "rl"
center_substring("example", 7) # returns "example"
#> [1] "example"
```
