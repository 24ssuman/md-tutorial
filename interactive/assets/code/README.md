# ASE scripts behind the water modules

Python files (and one small C++ program) that were run to produce the code cells, printed outputs and numbers on the course pages. They need `numpy`, `scipy` and `ase` (tested with ASE 3.26; the MBX scripts with ASE 3.27).

| File | Used in | What it does |
|---|---|---|
| `water_ase.py` | Modules 9, 11 | `Water3Site`, an ASE `Calculator` for SPC, SPC/E (rigid) and SPC/Fw (flexible) water with Ewald electrostatics; `RigidWater`, a vectorised SHAKE/RATTLE constraint; `water_box`, a lattice builder. Import it from the other scripts (keep the files in one folder). |
| `rahman_ase.py` | Module 8, Lesson 5 | Recreation of Rahman's 1964 liquid-argon MD: 864 atoms, 94.4 K, 1.374 g/cm³, NVE; g(r), VACF, MSD, diffusion constant. About 12 minutes on a laptop. |
| `m9_monomer.py` | Module 9 | Vibrational modes of one SPC/Fw molecule with `ase.vibrations.Vibrations`. |
| `m9_boxes.py` | Module 9 | A box of liquid water: `python m9_boxes.py spce 64 2.0 1500 150` (model, molecules, time step in fs, steps, log interval). |
| `m12_production.py` | Module 11 | 125 SPC/E molecules: equilibration, 16 ps of NVE, and sampling of the energy, oxygen positions, box dipole, pressure and hydrogen bonds into `m12_out.npz`. About 15 to 20 minutes. |
| `m12_analyse.py` | Module 11 | Turns `m12_out.npz` into heat of vaporisation, g_OO, diffusion constant (with finite-size correction), dielectric constant and pressure. |
| `mbx_ase_water.py` | Module 12.6 | MB-pol through MBX and its ASE plugin: `check`, `dimer`, `scan`, `trimer` and `md` tasks. Needs MBX (not a pip package) and `ase_mbx`. Run with a 1.4.2 development build of MBX. |
| `mbx_analyse.py` | Module 12.6 | Energy conservation, temperature, heat of vaporisation, g_OO peaks and diffusion from the `md` task: `python mbx_analyse.py nve.traj md.out`. |
| `mbx_reference.py` | Modules 12.1 to 12.4, 12.6 | Recomputes the course's MB-pol numbers with MBX (dimer and cluster energies, charges, the scans stored in `mbpol.js`). Imports `mbx_ase_water.py`. |
| `mbx_poly2b.cpp` | Module 12.3 | The two-body polynomial with and without its switch, linked to the installed MBX; used by `mbx_reference.py`. Build commands are in the file. |

The `m12_` prefix and the page file names keep the older numbering, in which the water-properties module was number 12.

The scripts write their data files into the current directory. See `interactive/README.md` for the rest of the site.
