# Plan Experimental Design with Flexible Batching

This function generates a full factorial experimental design from
specified conditions (e.g., cell type, treatment, timepoint, replicates)
and supports optional batching. Replicates are always kept intact across
batches. Batch summaries and exports to CSV/XLSX are available as
built-in helpers.

## Usage

``` r
plan_experiment(
  type,
  treatment,
  timepoint,
  replicates,
  batched = FALSE,
  batch_list = NULL,
  batch_size = NULL,
  summarize_batches = TRUE,
  export_csv = TRUE,
  export_xlsx = TRUE,
  csv_name = "experiment_design.csv",
  xlsx_name = "experiment_design.xlsx"
)
```

## Arguments

- type:

  A character vector of experimental types (e.g. `"cell_line1"`,
  `"kidney"`, `"organoid"`).

- treatment:

  A character vector of treatments (e.g. `"control"`, `"tnfa"`,
  `"lps"`).

- timepoint:

  A character vector of timepoints (e.g. `"0h"`, `"24h"`, `"48h"`).

- replicates:

  Integer. Number of replicates (e.g. `5`).

- batched:

  Logical. Whether to assign rows to batches. e.g. batch1 = reps 1:3,
  batch2 = reps 4:6 or similar (`TRUE`/`FALSE`).

- batch_list:

  Named list of replicate indices for manual batching, e.g.
  `list(batch1 = 1:3, batch2 = 4:6)`.

- batch_size:

  Approximate maximum number of rows per batch for automatic batching
  (mutually exclusive with `batch_list`).

- summarize_batches:

  Logical. Print a summary of batches to console. Default is `TRUE`.

- export_csv:

  Logical. Export design to CSV. Default is `TRUE`.

- export_xlsx:

  Logical. Export design to XLSX. Default is `TRUE`.

- csv_name:

  File name for CSV export. Default is `"experiment_design.csv"`.

- xlsx_name:

  File name for XLSX export. Default is `"experiment_design.xlsx"`.

## Value

A `data.frame` containing the full design with columns: `type`,
`treatment`, `timepoint`, `rep`, `group`, and optionally `batch`.

## Examples

``` r
if (FALSE) { # \dontrun{
# Basic full factorial design without batching
plan_experiment(
  type = c("cell_line1", "kidney"),
  treatment = c("control", "tnfa"),
  timepoint = c("0h", "24h"),
  replicates = 3,
  batched = FALSE
)

# With automatic batching (replicates are grouped together)
plan_experiment(
  type = c("cell_line1", "kidney", "organoid"),
  treatment = c("control", "tnfa", "lps"),
  timepoint = c("0h", "24h", "48h"),
  replicates = 6,
  batched = TRUE,
  batch_size = 50
)

# With manual batching
plan_experiment(
  type = c("cell_line1", "kidney"),
  treatment = c("control", "tnfa"),
  timepoint = c("0h", "24h"),
  replicates = 6,
  batched = TRUE,
  batch_list = list(batch1 = 1:3, batch2 = 4:6)
)

} # }
```
