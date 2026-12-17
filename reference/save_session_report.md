# Save R Session Info and Package Usage Report

Save R Session Info and Package Usage Report

## Usage

``` r
save_session_report(
  root = getwd(),
  output_subdir = "r_session_info",
  overwrite = TRUE
)
```

## Arguments

- root:

  Character. Root directory to scan for package dependencies. Defaults
  to current working directory.

- output_subdir:

  Character. Subdirectory under root for output files. Default
  "r_version_updates".

- overwrite:

  Logical. Overwrite existing files? Default TRUE.

## Value

Invisibly returns a list of output file paths.

## Examples

``` r
if (FALSE) { # \dontrun{
save_session_report()
save_session_report(root = "C:/projects/my_project/")
} # }
```
