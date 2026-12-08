# Energetic Variational Formulation for Electrohydrodynamics of Surfactant-Laden Droplets

This repository contains the MATLAB codes and simulation data accompanying the manuscript:

> **Energetic Variational Formulation for Electrohydrodynamics of Surfactant-Laden Droplets**
> 
> by Jian-Guo Liu and Hangjie Ji

The repository provides the numerical implementation of the proposed energetic variational formulation and reproduces the simulation results presented in the manuscript.

## Requirements

- MATLAB R2025a or later
- Partial Differential Equation Toolbox

## Run the manuscript simulations

In MATLAB, run:

```matlab
run_all_figures
```

The default output directories are:

| Figure | Script | Output directory |
|---|---|---:|---|
| 2 | `graph/Fig2.m` | `graph/data/Fig2` |
| 3 | `graph/Fig3.m` | `graph/data/Fig3` |
| 4a | `graph/Fig4a.m` | `graph/data/Fig4a` |
| 4b | `graph/Fig4b.m` | `graph/data/Fig4b` |
| 5 | `graph/Fig5.m` |`graph/data/Fig5` |

Figure 4b reads the results of Figures 3 and 4a, which the root driver
computes first. To run a single case, change to its solver directory and
run its figure script. For example:

```matlab
cd graph
Fig2
```

An optional argument overrides the final time of every simulation:

```matlab
run_all_figures(0.002)
```

## Parameters and outputs

Physical settings are selected in the figure scripts. Default numerical
parameters are defined in `graph/system_param.m`. 


## Transport checks

The graph directory includes algebraic checks of conservative ALE
surfactant transport. 

Alternatively, each figure can be generated individually by executing the corresponding script (`Fig2.m`, ..., `Fig5.m`).
