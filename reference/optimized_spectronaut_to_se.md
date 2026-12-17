# Create SummarizedExperiment object from Spectronaut reports

This function processes Spectronaut reports and returns a
SummarizedExperiment object. It allows for optional transformations like
collapsing extra underscores in the condition column and converting
condition values to lowercase.

## Usage

``` r
optimized_spectronaut_to_se(
  candidates = NULL,
  report = NULL,
  contrasts = NULL,
  conditionSetup = NULL,
  quant_col = "log2quantity",
  suggest_contrasts = TRUE,
  collapse_conditions = FALSE,
  conditions_tolower = FALSE
)
```

## Arguments

- candidates:

  Character or dataframe. Path to the candidates file or a dataframe.

- report:

  Character or dataframe. Path to the Spectronaut report file or a
  dataframe.

- contrasts:

  Character vector. Optional. Specify contrasts for differential
  analysis. If NULL, default diff calculations will be used.

- conditionSetup:

  Character or dataframe. Path to the condition setup file or a
  dataframe.

- quant_col:

  Character. Column name indicating the quantity column. Default is
  "log2quantity".

- suggest_contrasts:

  Logical. If TRUE, the function will suggest possible contrasts based
  on conditions. Default is TRUE.

- collapse_conditions:

  Logical. If TRUE, extra underscores in the condition column are
  collapsed to the minimum number of underscores. Default is FALSE.

- conditions_tolower:

  Logical. If TRUE, the condition column is converted to lowercase.
  Default is FALSE.

## Value

A SummarizedExperiment object containing the processed data.

## Details

The function processes Spectronaut reports, condition setups, and
contrasts (if provided) to create a SummarizedExperiment object for
downstream analysis. It allows for condition-specific transformations
such as collapsing underscores and converting conditions to lowercase.

If `collapse_conditions` is TRUE, any extra underscores in the condition
column will be collapsed to the minimum number of underscores found in
the column.

If `cond_tolower` is TRUE, the values in the condition column will be
converted to lowercase.

## Examples

``` r
if (FALSE) { # \dontrun{
# Example with custom arguments
se <- spectronaut_to_se(candidates = "path_to_candidates.txt", 
                        report = "path_to_report.txt", 
                        conditionSetup = "path_to_conditions.txt", 
                        quant_col = "log2quantity", 
                        collapse_conditions = TRUE, 
                        cond_tolower = TRUE)
                        
# Example with defaults
se <- spectronaut_to_se()

} # }
```
