# Convert a GCT object to a long format data frame

This function takes a GCT object (or a file containing GCT data) and
converts it to a long format data frame.

## Usage

``` r
gct_to_long(gct, file = "")
```

## Arguments

- gct:

  A GCT object. If the file parameter is provided, this parameter will
  be ignored.

- file:

  A file path to a GCT file. If provided, the function will parse the
  GCT data from the file. Default is an empty string.

## Value

A long format data frame with columns for id.y, id.x, and metadata.

## Examples

``` r
if (FALSE) { # \dontrun{
# Use an example GCT object from cmapR package
example_gct <- cmapR::example_gct
long_format_data <- gct_to_long(example_gct)
head(long_format_data)
} # }
```
