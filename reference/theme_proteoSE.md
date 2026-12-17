# Custom theme for ggplot2

This function applies a custom theme to a plot by combining the
DEP2::theme_DEP1() function with additional theme elements.

## Usage

``` r
theme_proteoSE()
```

## Value

A ggplot2 theme object.

## Examples

``` r
library(ggplot2)
p <- ggplot(mtcars, aes(x = wt, y = mpg)) + geom_point()
p + theme_proteoSE()
```
