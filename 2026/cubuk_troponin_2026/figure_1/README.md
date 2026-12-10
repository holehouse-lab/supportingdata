# Figure 1 — TnT sequence and linker

| Panel | File | Contents |
| --- | --- | --- |
| B | `figure_1B.ipynb` | Predicted disorder along human cardiac troponin T (metapredict V3), with the predicted IDRs shaded. |

Panel A (the thin filament structure) and the cartoon, ClinVar markers and linker sequence above the plot in panel B were drawn by hand and have no code here.

**Running:** open `figure_1B.ipynb` from this directory and run all cells. It reads `data/TNNT2_HUMAN_P45379-6.fasta` and writes `figures/figure_1B.pdf`. Requires metapredict 3.x, protfasta, numpy and matplotlib.

**Notebook output vs. the assembled figure.** The shaded regions are the IDRs metapredict calls: residues 1–84, 123–202 and 270–288. The notebook adds tick labels to the disorder axis.
