# IncSignFeas.jl

[![Build Status](https://github.com/BP-J/IncSignFeas.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/BP-J/IncSignFeas.jl/actions/workflows/CI.yml?query=branch%3Amain)

IncSignFeas (abbreviated as `isf`) is a `julia` code aimed at identifying the chambers of an hyperplane arrangement (knowing the sign vectors of the chambers).

This package uses a tree structure introduced by [Rada and Černý](https://epubs.siam.org/doi/10.1137/15M1027930). 
Several variants of this tree algorithms are proposed, some relying on linear optimization and some on stem vectors (related to signed circuits of matroids).
For additional details, see [here](https://inria.hal.science/hal-05002249) and [here](https://bp-j.github.io/research/documentation_ISFjl.pdf). 

To output the __tables relevant in these articles__, see the very end of this introduction. 

## Package presentation

The package can be loaded in `julia` by

```
]
add IncSignfeas
using IncSignFeas
```
or 
```
using Pkg; Pkg.add("IncSignFeas")
using IncSignFeas
```

The main tools used require the `julia` packages [HiGHS](https://github.com/jump-dev/HiGHS.jl) ([Gurobi](https://github.com/jump-dev/Gurobi.jl) was used by the authors, though any linear optimization solver such as [GLPK](https://github.com/jump-dev/GLPK.jl) works too), [JuMP](https://github.com/jump-dev/JuMP.jl), though some algorithms can work without these. 

## Main principle

An arrangement is defined by a matrix `V` of size **n x p** and a vector `t` of size **p**, and must be grouped as `[V ; t']`.
The arrangement contains **p** hyperplanes defined by **{x : V[:,i]'x = t[i]}**.

The code IncSignFeas (often abbreviated ISF or isf) contains a few different parameters defined as `options`, 
the main one being the algorithm that will be used. We give a few examples. The instructions
```
Vt = [1 0 1 1 ; 0 1 1 -1 ; 0 0 1 0];
options = options_from_algo(13, false); # overall best algorithm
info = isf(Vt, options);
info.ns
info.s
```
generate an arrangement, the options (`false` indicates the arrangement is not central), and launches the code. 
Then, the number of sign vectors and the set of sign vectors are displayed, which should be 10 and 
`[[+1,+1,+1,+1], [+1,+1,+1,-1], [+1,+1,-1,+1], [+1,+1,-1,-1], [+1,-1,-1,+1], [+1,-1,+1,+1], [-1,+1,-1,-1], [-1,+1,+1,-1], [-1,-1,-1,+1], [-1,-1,-1,-1]]`.

The main algorithms are obtained with the instructions (then use `info = isf(Vt, options);` for each)
```
options = options_from_algo(5, false);
options = options_from_algo(0, false); # the initial tree algorithm of Rada and Cerny
options = options_from_algo(3, false);
options = options_from_algo(11, false);
options = options_from_algo(7, false);
options = options_from_algo(15, false);
```
which change some parameters of `info` and mostly the order in which `info.s` is displayed.

To treat linear arrangements, input `V` (without a line of zeros for `t`) and replace `false` to `true` when defining the options. 

In this case, only half the arrangement is generated (the whole arrangement is obtained by adding the opposite of each sign vector).

## Output "result" tables

To install `julia`, see [the official Julia page](https://julialang.org/downloads/). 

Once installed, the following instructions in a `julia` REPL (environment) will enable the package.

(Loading the various used packages may take some time.)

```
using Pkg; Pkg.add("IncSignFeas")
using IncSignFeas
```

Now, the following command(s) will display graphs related to those in the article.
(Remove the `# ` in the last two lines to output larger tables with more instances, but those commands may be time-consuming.)
```
table_72, table_A1, table_A2, table_A3, table_A4 = tables_affine(list_small, "not_detailed", "DF");  # short, only  three  of the instances
# table_72, table_A1, table_A2, table_A3, table_A4 = tables_affine(list_short, "not_detailed", "DF"); # long,  only a third of the instances
# table_72, table_A1, table_A2, table_A3, table_A4 = tables_affine(list_total, "not_detailed", "DF); # quite long,     all of the instances
```

The following command(s) will display more graphs, as well as tables 
(under two different formats, as DataFrames (DF, sorts of arrays with named columns) or in ascii (with _|-+)).

```
table_72, table_A1, table_A2, table_A3, table_A4 = tables_affine(list_small, "detailed", "DF");  # short, only  three  of the instances
table_72, table_A1, table_A2, table_A3, table_A4 = tables_affine(list_small, "detailed", "ascii");  # short, only  three  of the instances
# table_72, table_A1, table_A2, table_A3, table_A4 = tables_affine(list_short, "detailed", "DF"); # long,  only a third of the instances
# table_72, table_A1, table_A2, table_A3, table_A4 = tables_affine(list_short, "detailed", "ascii"); # long,  only a third of the instances
# table_72, table_A1, table_A2, table_A3, table_A4 = tables_affine(list_total, "detailed", "DF"); # quite long,     all of the instances
# table_72, table_A1, table_A2, table_A3, table_A4 = tables_affine(list_total, "detailed", "ascii"); # quite long,     all of the instances
```

The tables are based on the file `test\isf_tables.jl` (and `test\isf_benchmark_launches_aff.jl`).
(The table_A3 is large and likely will not be fully displayed at first).