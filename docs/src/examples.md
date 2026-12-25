# Examples

```@meta
CurrentModule = MSC
```

Runnable scripts live in the repository's `examples/` directory. These mirror
the package vignettes and are useful when you want a plain Julia script instead
of a documentation page.

## Matrix Workflow

```bash
julia --project=. examples/01_matrix_workflow.jl
```

Suppose all the treated units start at the same time. How closely can we fit each of them
before treatment? We simulate a panel, fit MSC to the matrix and print the answer along with
the ATT and the estimates for the individual treated units.

Source:
[`examples/01_matrix_workflow.jl`](https://github.com/xiangao/MSC.jl/blob/main/examples/01_matrix_workflow.jl)

## DataFrame Workflow

```bash
julia --project=. examples/02_dataframe_workflow.jl
```

This script converts a long `DataFrame` with `unit`, `time`, `y`, and
`treated` columns into the MSC panel format, estimates the ATT, and prints the
largest nonzero control-treated weights.

Source:
[`examples/02_dataframe_workflow.jl`](https://github.com/xiangao/MSC.jl/blob/main/examples/02_dataframe_workflow.jl)

## Paper Application

```bash
julia --project=. examples/03_covid_sah_orders.jl
```

This is the runnable replication script for Shen, Song, and Abadie's
stay-at-home-orders application. It expects a local BLS LAUS county flat file
at `data/la.data.64.County`, or an explicit `BLS_LAUS_COUNTY_FILE`.

The script reports the paper comparison in the terminal:

```text
quantity                             MSC.jl          paper
control counties                        438            438
treated counties                       2674          2,674
pre-treatment months                    147            147
April 2020 ATT, pp                   4.9552           5.06
```

Source:
[`examples/03_covid_sah_orders.jl`](https://github.com/xiangao/MSC.jl/blob/main/examples/03_covid_sah_orders.jl)
