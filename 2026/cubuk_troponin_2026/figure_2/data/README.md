# Data for Figure 2C

## `tnt_resid_153_213_distance_angstrom.txt`

The distance across the troponin T linker in every conformer of the simulated ensemble of isolated full-length TnT.

- **Format.** Plain text, one number per line with three decimal places, written by `numpy.savetxt`. Each line is one conformer, in the order of the ensemble. 85,504 lines.
- **Units.** Angstroms.
- **Summary.** Mean 43.9 Å, root-mean-square 47.4 Å, standard deviation 17.8 Å, range 5.5–134.9 Å.

Every residue in the model is one bead at its alpha carbon, so each distance is between two alpha-carbon positions. No dyes or dye linkers are modelled.

## How the file is made

`../figure_2C.ipynb` calculates it with SOURSOP from the combined ensemble in `../../data/tnt_isolated/combined_ensemble/`, and rewrites it every time it is run with the ensemble present. The call is `SSProtein.get_inter_residue_COM_distance(153, 213)` on the single TnT chain, where 153 and 213 are SOURSOP resids.

## The simulations

The ensemble is 85,504 conformers of a single TnT chain (UniProt P45379-6, 288 residues, wild type) from coarse-grained simulations with the Mpipi-GG force field in LAMMPS (150 mM implicit salt, 300 K). It mixes simulations with and without the second helix folded, in a 30:70 ratio. The trajectories, the LAMMPS inputs and the full description of how the ensemble was built are in `../../data/` and its README.

## References

- Lalmansingh, J. M., Keeley, A. T., Ruff, K. M., Pappu, R. V. & Holehouse, A. S. SOURSOP: A Python Package for the Analysis of Simulations of Intrinsically Disordered Proteins. *J. Chem. Theory Comput.* **19**, 5609–5620 (2023).
- Lotthammer, J. M., Ginell, G. M., Griffith, D., Emenecker, R. J. & Holehouse, A. S. Direct prediction of intrinsically disordered protein conformational properties from sequence. *Nat. Methods* **21**, 465–476 (2024).
