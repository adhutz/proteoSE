# 0 · R in 30 minutes

You don’t need to learn R before doing proteomics in R. You need about
eight ideas. This chapter covers them, and everything else you’ll pick
up from the recipes.

## Setup (once)

1.  Install **R** (<https://cran.r-project.org>) and **RStudio**
    (<https://posit.co/download/rstudio-desktop/>).
2.  In RStudio: *File → New Project → New Directory*, one project per
    experiment. Put your Spectronaut files inside that folder. Now every
    path is short (`"report.tsv"` instead of
    `"C:/Users/.../report.tsv"`).
3.  Install proteoSE (it pulls in everything else; this takes a while):

``` r

install.packages(c("BiocManager", "remotes"))
BiocManager::install("adhutz/proteoSE")
```

**Where to type:** the *Console* (bottom left) runs one line now and
forgets it. A *script* or *R Markdown* file (top left) is where you
write code you want to keep. Put your cursor on a line and press
**Ctrl + Enter** to run it. Always work in a file, so tomorrow you can
rerun everything.

## 1. Objects: giving things names

`<-` stores a value under a name. Type the name to look at it.

``` r

n_samples <- 15
n_samples * 2
#> [1] 30
conditions <- c("Ctrl", "TreatA", "TreatB")   # c() combines values into a vector
conditions
#> [1] "Ctrl"   "TreatA" "TreatB"
```

Names are case-sensitive: `Conditions` is not `conditions`.

## 2. Functions and arguments

A function takes inputs (**arguments**) and returns an output. You call
it with round brackets:

``` r

intensities <- c(20.1, 19.8, NA, 21.3)
mean(intensities)
#> [1] NA
mean(intensities, na.rm = TRUE)
#> [1] 20.4
```

`na.rm = TRUE` is a *named argument*. It changes how
[`mean()`](https://rdrr.io/r/base/mean.html) behaves (here: ignore
missing values). Every argument has a name. Some have a default value,
so you can leave them out. The help page lists them all:

``` r

?mean
```

Read a help page from the bottom up. **Examples** (copy-paste them) come
first, then **Arguments** (what you can change), then **Value** (what
you get back). The **Description** at the top is often the least useful
part.

Every step of this cookbook is one function call with a few arguments.
For example:

``` r

se_filt <- filter_perseus(se, perc_na = 0.33, filter_mode = "each_group")
#  ^ result  ^ function    ^ input  ^ argument     ^ argument
```

## 3. Packages and `::`

A package is a bundle of functions.
[`library(proteoSE)`](https://github.com/adhutz/proteoSE) makes its
functions available for this session. Run it at the top of every script.

Sometimes two packages have a function with the same name. DEP2 and
proteoSE both have
[`plot_volcano()`](https://adhutz.github.io/proteoSE/reference/plot_volcano.md),
and whichever was loaded last wins. Writing `package::function()`
removes the doubt:

``` r

proteoSE::plot_volcano(se, contrast = "TreatA_vs_Ctrl")
```

You’ll see a few lines like
`The following object is masked from 'package:...'` when loading. That
message is normal.

## 4. Tables: data frames

A data frame is a table: columns have names, every column has one type
(numbers, text, TRUE/FALSE).

``` r

df <- data.frame(gene = c("HSP90AB1", "ACTB", "MRPL3"),
                 log2fc = c(2.1, 0.05, -1.7))
df
#>       gene log2fc
#> 1 HSP90AB1   2.10
#> 2     ACTB   0.05
#> 3    MRPL3  -1.70
df$log2fc               # one column, with $
#> [1]  2.10  0.05 -1.70
df[df$log2fc > 1, ]     # rows where the condition is TRUE  [rows, columns]
#>       gene log2fc
#> 1 HSP90AB1    2.1
nrow(df)
#> [1] 3
```

## 5. The pipe `|>`

`x |> f()` means `f(x)`. It lets you write steps in reading order
instead of nesting brackets:

``` r

df |> nrow()
#> [1] 3
# the same as nrow(df)
```

You’ll also see `%>%`, which does the same thing; it comes from older
code.

## 6. Messages, warnings, errors: read them

R talks back in three ways. **Do not scroll past them.**

- A **message** is information. Nothing is wrong.
- A **warning** means it ran, but something looks odd. Read it and
  decide whether it matters.
- An **error** means it did not run, and nothing was created.

``` r

log(-1)            # warning: it ran, the result is NaN (not a number)
#> Warning in log(-1): NaNs produced
#> [1] NaN
mean(not_defined)  # error: there is no object with that name
#> Error:
#> ! object 'not_defined' not found
```

Most errors are one of these:

| Error says | Usually means |
|----|----|
| `object 'x' not found` | typo in a name, or you didn’t run the line that creates it |
| `could not find function "f"` | typo, or you forgot [`library(...)`](https://rdrr.io/r/base/library.html) |
| `unexpected ')'` / `unexpected symbol` | a missing comma, bracket or quote on that line |
| `cannot open file` | wrong path; check [`getwd()`](https://rdrr.io/r/base/getwd.html) and the file name |
| `subscript out of bounds` / `undefined columns` | a column or sample name you used does not exist |

proteoSE tries to tell you what it needed and what it found instead.
Read the whole message. The fix is usually in it.

## 7. Look at your data, constantly

Most mistakes are caught by looking, not by thinking. After every step:

``` r

se                  # print it: how many proteins, how many samples?
head(df)            # first 6 rows
str(df)             # column names and types
summary(df$log2fc)  # range, median, number of NAs
View(df)            # spreadsheet view in RStudio
```

## Getting help

Go down this list until something works:

1.  **Read the error message** (see above).

2.  **Help page:** `?function_name`, and run its examples.

3.  **This site:** search box at the top right; the *Reference* tab
    lists every proteoSE function.

4.  **Ask Claude.** You’ll get far better answers if you paste all of
    this:

    > I’m analysing Spectronaut proteomics data in R with the proteoSE
    > package (github.com/adhutz/proteoSE, built on SummarizedExperiment
    > and DEP2). I ran:
    >
    >     <the exact code, from library() to the failing line>
    >
    > and got:
    >
    >     <the complete error message, not a summary>
    >
    > My object looks like this:
    >
    >     <output of printing `se`, or head() of the table>
    >
    > I expected .

    Ask it to **explain** the fix, not just give it: you want to be able
    to solve it alone next time. Check that any function it suggests
    actually exists (`?thatfunction`). Claude sometimes makes up
    arguments.

5.  **Ask Arvid.** Bring the same information as in 4 and say what you
    already tried. That turns an hour-long call into a five-minute one.

## Next

[1 · Import Spectronaut data
→](https://adhutz.github.io/proteoSE/articles/cookbook_01_import.md)
