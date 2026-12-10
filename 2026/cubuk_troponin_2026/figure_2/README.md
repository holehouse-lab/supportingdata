# Figure 2 — the troponin T linker in isolation

| Panel | File | Contents |
| --- | --- | --- |
| C | `figure_2C.ipynb` | Distribution of the distance across the TnT linker in coarse-grained simulations of isolated full-length TnT, with the smFRET distance overlaid. |

Panels A, B, D and E are smFRET and nsFCS measurements and have no code here.

**Running:** open `figure_2C.ipynb` from this directory and run all cells. It writes `figures/figure_2C.pdf`. Requires soursop, numpy and matplotlib.

- With the simulated ensemble in `../data/tnt_isolated/combined_ensemble/` (see `../data/README.md`), the distances are calculated with SOURSOP and `data/tnt_resid_153_213_distance_angstrom.txt` is rewritten.
- Without it, the panel is drawn from the stored copy of that file.

**Notebook output vs. the assembled figure.** The notebook labels the y-axis as a probability density with tick labels, runs the distance axis out to 141 Å so that every conformer is shown, and prints the mean simulated distance instead of drawing it on the panel.
