# Supporting data for molecular simulations of Cubuk *et al.* (2026)

#### Last updated 2026-12-09

#### Associated Zenodo: <to be addeD>

This directory contains code, data and figures for the computational panels of:

> Jasmine Cubuk, Lina Greenberg, Akiva E. Greenberg, Ella I. Mozier, Artur Meller, Ryan J. Emenecker, Melissa D. Stuchell-Brereton, Alex S. Holehouse, Andrea Soranno*, Michael J. Greenberg 
> *Structural dynamics of the intrinsically disordered linker region of cardiac troponin T.* 
> **Proceedings of the National Academy of Sciences** (in press) doi:[10.1073/pnas.2627749123](https://doi.org/10.1073/pnas.2627749123)

## Contents

Each figure has its own directory, holding the code, the small input files (`data/`, with a README describing the files and where they came from) and the output (`figures/`).

| Panel | Location | Contents |
| --- | --- | --- |
| Fig. 1B | `figure_1/figure_1B.ipynb` | Predicted disorder along human cardiac troponin T (metapredict V3). |
| Fig. 2C | `figure_2/figure_2C.ipynb` | Distance across the linker in coarse-grained simulations of isolated troponin T, compared with smFRET. |
| Fig. 5C | `figure_5/figure_5C.vmd` | VMD saved state and renders of the coarse-grained thin filament simulation. |
| Fig. 5D | `figure_5/figure_5D.ipynb` | Distance across the linker for the two troponin T copies in the thin filament simulation, compared with smFRET. |

The experimental panels (smFRET, nsFCS and the functional assays) are not covered here. Their data are in the repository named in the paper's Data Availability statement.

## Simulation trajectories

The simulation trajectories are too large for git. They belong in `data/`, which is empty in the repository apart from its README, and are distributed through the Zenodo record above. `data/README.md` describes every file and how the simulations were run.

The notebooks do not need the trajectories to redraw the figures. Each figure directory keeps the per-frame distances that its panel is drawn from. With the trajectories in place, the notebooks recalculate those distances from scratch.

## Running the notebooks

Open a notebook from its own figure directory and run all cells. Each one writes a PDF to `figures/`. The notebooks need Python 3 with numpy, matplotlib, [metapredict](https://github.com/idptools/metapredict), [protfasta](https://github.com/holehouse-lab/protfasta) and [soursop](https://github.com/holehouse-lab/soursop).
