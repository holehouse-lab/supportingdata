# Simulation data

The coarse-grained simulations behind Fig. 2C, Fig. 5C and Fig. 5D. The trajectories are too large for git, so everything in this directory except this README is left out of the repository and is distributed through the Zenodo record named in the top-level `readme.md`.

The figure notebooks look for this directory at `../data` relative to the figure directory. Set the environment variable `CUBUK_TROPONIN_DATA_DIR` to point them somewhere else. If a trajectory is missing, the notebooks say so and fall back to the small per-frame distance files kept in each figure's own `data/` directory.

In all of these simulations every residue is a single bead at its alpha carbon, so the PDB files hold one `CA` atom per residue. Coordinates are in angstroms in the PDB files and in nanometres in the XTC files, as usual for those formats.

## `tnt_isolated/` — isolated full-length TnT (Fig. 2C)

Simulations of a single chain of human cardiac troponin T (UniProt P45379-6, 288 residues, wild type).

| Path | Contents |
| --- | --- |
| `combined_ensemble/full.pdb`, `full.xtc` | The ensemble analysed in the paper: 85,504 conformers. This is what `figure_2/figure_2C.ipynb` reads. |
| `no_second_helix/1`, `2`, `3` | Three independent simulations in which the second helix is disordered. |
| `no_second_helix/FULL/lammps_fixed_traj.pdb`, `.xtc` | The three simulations joined end to end, with the chain made whole across the periodic boundaries (59,853 frames). |
| `no_second_helix/TnT_domains.csv` | Which residues were flexible and which were rigid in these simulations. |
| `with_second_helix/1`, `2`, `3` | Three independent simulations in which the second helix is held folded. |
| `with_second_helix/FULL/lammps_fixed_traj.pdb`, `.xtc` | The three simulations joined end to end, with the chain made whole (48,241 frames). |

Each numbered simulation directory holds:

| File | Contents |
| --- | --- |
| `seq.in` | The sequence that was simulated. |
| `__START.pdb` | Starting coordinates. |
| `seq.dat` | LAMMPS data file (bead types, charges, bonds, starting coordinates). |
| `lammps_Mpipi.in` | LAMMPS input script, including every force field parameter. |
| `lammps.log` | LAMMPS log of the run. |
| `__traj.xtc` | The trajectory as written by LAMMPS, one frame every 0.1 ns, starting after the 5 ns of equilibration. |

### How the simulations were run

- Force field: Mpipi-GG (Lotthammer *et al.*, 2024), a retuned version of Mpipi (Joseph *et al.*, 2021).
- Engine: LAMMPS (Thompson *et al.*, 2022).
- Ensemble: NVT at 300 K with a Langevin thermostat.
- Implicit salt: 150 mM (Debye-Hückel screening).
- Time step: 10 fs.
- Box: cubic, 500 Å on a side, periodic.
- Minimization: up to 1,000 iterations, with a force tolerance of 1 × 10<sup>−8</sup> kcal mol<sup>−1</sup> Å<sup>−1</sup>.
- Length: 2 µs per simulation, with coordinates saved every 0.1 ns. The first 5 ns are not written out, which leaves 19,951 frames per simulation. The third `with_second_helix` simulation stops at 0.84 µs (8,339 frames).

Helices were held as rigid bodies and the rest of the chain was free. Residues 87–150 (the first helix) and 204–216 are rigid in every simulation. Residues 227–268 (the second helix) are rigid in the `with_second_helix` simulations and flexible in the `no_second_helix` ones.

### How the combined ensemble was built

Circular dichroism and earlier biophysical work suggest that the first helix is folded and that the second is folded about 30% of the time. The combined ensemble matches this by mixing the two sets of simulations so that 30% of the conformers have the second helix:

- all 59,853 frames of `no_second_helix/FULL/lammps_fixed_traj.xtc` (70.0%), and
- the first 25,651 frames of `with_second_helix/FULL/lammps_fixed_traj.xtc` (30.0%).

The second-helix frames come first in `combined_ensemble/full.xtc`. In MDTraj:

```python
import mdtraj

no_helix = mdtraj.load_xtc(
    "no_second_helix/FULL/lammps_fixed_traj.xtc",
    top="no_second_helix/FULL/lammps_fixed_traj.pdb",
)
with_helix = mdtraj.load_xtc(
    "with_second_helix/FULL/lammps_fixed_traj.xtc",
    top="with_second_helix/FULL/lammps_fixed_traj.pdb",
)

# 30% of the combined ensemble should carry the second helix.
total_frame_count = len(no_helix) / 0.7
with_helix_frame_count = int(total_frame_count - len(no_helix))

combined = with_helix[:with_helix_frame_count] + no_helix
```

## `thin_filament/` — regulated thin filament (Fig. 5C, 5D)

A simulation of the full regulated thin filament with wild-type troponin T.

| File | Contents |
| --- | --- |
| `lammps_fixed_traj.pdb`, `lammps_fixed_traj.xtc` | The trajectory: 8,161 beads, 3,853 frames, with every chain made whole across the periodic boundaries. This is what `figure_5/figure_5D.ipynb` and `figure_5/figure_5C.vmd` read. |
| `chain_ID_to_seq.fasta` | The sequence of every chain in the model, keyed by chain ID. |
| `info_on_complex.txt` | Notes on which protein each chain is, and which residues were fixed or flexible. |

Residue numbers in `lammps_fixed_traj.pdb` run from 1 to 8,161 across the whole model rather than restarting in each chain. Chain T is residues 6,236–6,523 and chain a is residues 7,504–7,791, so residue N of troponin T is residue 6,235 + N in chain T and 7,503 + N in chain a.

### The model

The model is built from the Ca<sup>2+</sup>-free cryo-EM structure of the human cardiac thin filament, PDB 6KN7 (Yamada *et al.*, 2020), and keeps its chain IDs:

| Chains | Protein | Residues per chain |
| --- | --- | --- |
| A–O | actin (UniProt P68133) | 375 |
| P, Q, W, X | tropomyosin (UniProt P09493) | 274 |
| R, S, Y, Z | tropomyosin segment | 31 |
| T, a | troponin T (UniProt P45379-6) | 288 |
| U, b | troponin I (UniProt P19429) | 210 |
| V, c | troponin C | 160 |

Everything resolved in the cryo-EM structure was held fixed as a rigid body. Only the regions missing from the structure, which were taken to be disordered, were free to move: residues 1–86, 151–198 and 273–288 of each troponin T, and residues 1–40 of each troponin I. Their starting coordinates were built bead by bead as a random walk with a 3.81 Å step that avoids clashes with the rest of the filament. For the troponin T linker (151–198), which is anchored at both ends, the walk was also confined to a shrinking sphere so that it closes onto residue 199.

### How the simulation was run

As reported in the Supplementary Methods:

- Force field: Mpipi (Joseph *et al.*, 2021).
- Engine: LAMMPS (Thompson *et al.*, 2022).
- Ensemble: NVT at 300 K with a Langevin thermostat.
- Implicit salt: 150 mM.
- Time step: 5 fs.
- Box: cubic, 800 Å on a side, periodic.
- Minimization: up to 1,000 iterations, with a force tolerance of 1 × 10<sup>−8</sup> kcal mol<sup>−1</sup> Å<sup>−1</sup>.
- The first 5 ns were discarded as equilibration.

## References

- Yamada, Y., Namba, K. & Fujii, T. Cardiac muscle thin filament structures reveal calcium regulatory mechanism. *Nat. Commun.* **11**, 153 (2020).
- Joseph, J. A. *et al.* Physics-driven coarse-grained model for biomolecular phase separation with near-quantitative accuracy. *Nat. Comput. Sci.* **1**, 732–743 (2021).
- Lotthammer, J. M., Ginell, G. M., Griffith, D., Emenecker, R. J. & Holehouse, A. S. Direct prediction of intrinsically disordered protein conformational properties from sequence. *Nat. Methods* **21**, 465–476 (2024).
- Thompson, A. P. *et al.* LAMMPS - a flexible simulation tool for particle-based materials modeling at the atomic, meso, and continuum scales. *Comput. Phys. Commun.* **271**, 108171 (2022).
