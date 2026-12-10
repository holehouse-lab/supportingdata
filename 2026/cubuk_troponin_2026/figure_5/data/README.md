# Data for Figure 5C and 5D

## `tnt_chain_T_resid_153_213_distance_angstrom.txt` and `tnt_chain_a_resid_153_213_distance_angstrom.txt`

The distance across the troponin T linker in each frame of a coarse-grained simulation of the regulated thin filament, for each of the two TnT copies in the model.

- **Format.** Plain text, one number per line with three decimal places, written by `numpy.savetxt`. Each line is one trajectory frame, in trajectory order. Both files have 3,853 lines.
- **Units.** Angstroms.
- **`tnt_chain_T_...`** is the TnT copy built from chain T of PDB 6KN7. This is the extended copy: mean 74.2 Å. It is "Pop. 2" in Fig. 5D.
- **`tnt_chain_a_...`** is the TnT copy built from chain a of PDB 6KN7. This is the compact copy: mean 52.8 Å. It is "Pop. 1" in Fig. 5D.

Every residue in the model is one bead at its alpha carbon, so each distance is between two alpha-carbon positions. No dyes or dye linkers are modelled.

## How the files are made

`../figure_5D.ipynb` calculates them with SOURSOP from the trajectory in `../../data/thin_filament/`, and rewrites them every time it is run with the trajectory present.

SOURSOP splits the model into its 29 chains. The two TnT chains are chains 19 (chain T) and 26 (chain a), counting from 0 in the order they appear in the topology. For each one the call is `SSProtein.get_inter_residue_COM_distance(153, 213)`, where 153 and 213 are SOURSOP resids within that chain.

## The simulation

The model is a full regulated thin filament built from the Ca<sup>2+</sup>-free cryo-EM structure PDB 6KN7: 15 actin subunits, 8 tropomyosin chains, 2 troponin T chains, 2 troponin I chains and 2 troponin C chains, 8,161 beads in total. Everything resolved in the structure is held rigid, and the regions missing from it (in TnT, residues 1–86, 151–198 and 273–288) are free to move. It was run with the Mpipi force field in LAMMPS (150 mM implicit salt, 300 K). The trajectory, the chain layout and the full simulation settings are in `../../data/` and its README.

## `figure_5C.vmd` and the renders

`../figure_5C.vmd` is the VMD saved state used for Fig. 5C. It loads `lammps_fixed_traj.pdb` and `lammps_fixed_traj.xtc` from the directory VMD is started in. Actin is drawn as a white surface (with the two subunits at the end of the filament, chains N and O, in orange), the four long tropomyosin chains in ice blue, the four short tropomyosin segments in white, troponin I in red, troponin C in green and troponin T in yellow. The TnT chains are drawn once as thick tubes for the current frame, and again as thin tubes for every 50th frame, which gives the cloud of linker and N-terminal conformations.

`../figures/figure_5C_overview.png` (3000 × 3000 pixels) and `../figures/figure_5C_zoom.png` (2000 × 2000 pixels) are the two renders used in the panel, converted from VMD's TGA output to PNG without resampling.

## References

- Yamada, Y., Namba, K. & Fujii, T. Cardiac muscle thin filament structures reveal calcium regulatory mechanism. *Nat. Commun.* **11**, 153 (2020).
- Joseph, J. A. *et al.* Physics-driven coarse-grained model for biomolecular phase separation with near-quantitative accuracy. *Nat. Comput. Sci.* **1**, 732–743 (2021).
- Lalmansingh, J. M., Keeley, A. T., Ruff, K. M., Pappu, R. V. & Holehouse, A. S. SOURSOP: A Python Package for the Analysis of Simulations of Intrinsically Disordered Proteins. *J. Chem. Theory Comput.* **19**, 5609–5620 (2023).
- Humphrey, W., Dalke, A. & Schulten, K. VMD: Visual molecular dynamics. *J. Mol. Graph.* **14**, 33–38 (1996).
