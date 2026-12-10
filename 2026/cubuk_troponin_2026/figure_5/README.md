# Figure 5 — TnT linker conformations on the thin filament

| Panel | File | Contents |
| --- | --- | --- |
| C | `figure_5C.vmd` | VMD saved state that draws the thin filament simulation, with the TnT linker shown as an overlay of frames. The two renders used in the panel are `figures/figure_5C_overview.png` and `figures/figure_5C_zoom.png`. |
| D | `figure_5D.ipynb` | Box plot of the distance across the TnT linker for the two TnT copies in the simulation, with the smFRET distances overlaid. |

Panels A and B are smFRET measurements and have no code here.

**Running**

- D: open `figure_5D.ipynb` from this directory and run all cells. It writes `figures/figure_5D.pdf`. Requires soursop, numpy and matplotlib. With the trajectory in `../data/thin_filament/` (see `../data/README.md`), the distances are calculated with SOURSOP and the two files in `data/` are rewritten. Without it, the panel is drawn from the stored copies of those files.
- C: needs VMD and the trajectory. The state file loads `lammps_fixed_traj.pdb` and `lammps_fixed_traj.xtc` from the directory VMD is started in, so run `vmd -e ../../figure_5/figure_5C.vmd` from `../data/thin_filament/`.

**Notebook output vs. the assembled figure.** For D, the axis label and legend were added in Illustrator. For C, the renders are rotated by 90°, and the labels and zoom box were added in Illustrator.
