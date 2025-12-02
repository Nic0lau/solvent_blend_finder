![demo](./demo.png)

# Introduction

This program uses ***Hansen Solubility Parameters*** to analyze blends of a list of solvents and find the best to dissolve a list of polymers. It can also create the image of a 3D space with the mixture and polymers plotted in.

# Requirements

If you want to generate the graph with `src/py/graph.py`:
* numpy
* matplotlib

# Use

-h, --help              Prints this text
-f, --full              Enables full mode
-p, --polymers <file>   CSV file with polymers info
-s, --solvents <file>   CSV file with solvents info
-n, --number <int>      Maximum amount of solvents
-o, --output <file>     Output file
--step <float>          Step size

The default polymers info file is `../ex/polymers.csv`
The default solvents info file is `../ex/solvents.csv`
The default output file is `results.csv`
The default maximum amount of solvents is the biggest possible
The default step size is 1
In full mode, the output file will contain all approved blends

There's a C99 version in the `src/c/` directory which is easily compiled with `make` and is configured with the CLI arguments above. Alternatively, it's possible to use a python version in the `src/py/` directory that will do the same thing the C version does on full mode, and whose configuration is done by modifying the constants in the `config.py` file. To generate the graph, use `src/py/graph.py`. The `ex/` directory has some examples of lists of polymers and solvents.

***All the code was tested only on GNU/Linux and probably works only on \*nix systems.***

# Benchmarks

All the benchmarks below were done on an ***Intel i3 550*** with ***6GB of RAM***. The python code was tested with ***python3.14***.

`hsp_calc.py`:

| File | Step  | Number  | Full mode?   | Time |
|:----:|:-----:|:-------:|:------------:|:----:|
| solvents.csv | 1 | 5 | Yes | 56,292s |
| solvents.csv | 0.5 | 3 | Yes | 1m21,604s |

`C99 code`:

| File | Step  | Number  | Full mode?   | Time |
|:----:|:-----:|:-------:|:------------:|:----:|
| solvents2.csv | 0.5 | 2 | No  | 0,447s |
| solvents2.csv | 0.5 | 2 | Yes | 1,147s |
| solvents2.csv | 4 | 3 | No | 1m2,117s |
| solvents2.csv | 4 | 3 | Yes | 1m3,606s |

# TODO

* Add support to multithreading
* Optimize the full mode, which currently uses too much memory
