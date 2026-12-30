"""MB-pol water with ASE and MBX (course module 12.6).

Needs: MBX built with --enable-shared, its ASE plugin (package ase_mbx), ase, numpy,
and the environment variable MBX_HOME.  See https://github.com/paesanilab/MBX

    python mbx_ase_water.py check                 one molecule against the reference in the MBX documentation
    python mbx_ase_water.py dimer                 energy terms of the MB-pol dimer minimum
    python mbx_ase_water.py scan                  dimer energy against the O...O distance
    python mbx_ase_water.py trimer                many-body decomposition of a cyclic trimer
    python mbx_ase_water.py md initial.extxyz     periodic liquid: NVT equilibration, then NVE
"""
import argparse
import json

import numpy as np
from ase import Atoms, io, units

KCAL = units.kcal / units.mol          # 1 kcal/mol in eV

# MB-pol dimer minimum and a cyclic trimer (O...O = 2.80 A), order O H H per molecule, in Angstrom
DIMER = np.array([
    [ 0.068734,  0.006163, -0.102246],
    [ 1.014443,  0.005286,  0.084680],
    [-0.351305,  0.006169,  0.757475],
    [ 2.975485,  0.004340,  0.174119],
    [ 3.344754,  0.763855, -0.279241],
    [ 3.344623, -0.755217, -0.279265],
])
TRIMER = np.array([
    [ 1.618919, -0.034615,  0.104815],
    [ 1.006324,  0.711133,  0.014672],
    [ 2.254447,  0.231388,  0.768511],
    [-0.774103,  1.404243, -0.091174],
    [-1.117305,  0.498539, -0.054338],
    [-1.162037,  1.794661, -0.874359],
    [-0.837889, -1.386841,  0.066004],
    [ 0.113539, -1.244888,  0.179289],
    [-1.101364, -1.974559,  0.773610],
])

# Expected values in kcal/mol, from an independent Python evaluation of the published MB-pol equations
EXPECT_DIMER = dict(one_body=0.029, two_body=4.116, dispersion=-2.197, permanent=-5.702, induced=-1.210, total=-4.963)


def write_json(name, periodic, no_2b=False, no_3b=False):
    """Write the MBX settings file. Ewald must be off (0.0) for clusters and on for periodic boxes."""
    alpha = 0.6 if periodic else 0.0
    settings = {
        "box": [],                                   # the cell is passed by ASE
        "realspace_cutoff": 9.0 if periodic else 100.0,
        "twobody_cutoff": 6.5, "threebody_cutoff": 4.5,          # where MB-pol switches its polynomials off
        "dipole_method": "cg", "dipole_tolerance": 1e-8, "dipole_max_it": 100,
        "alpha_ewald_elec": alpha, "grid_density_elec": 2.5, "spline_order_elec": 6,
        "alpha_ewald_disp": alpha, "grid_density_disp": 2.5, "spline_order_disp": 6,
        "ignore_2b_poly": [["h2o", "h2o"]] if no_2b else [],
        "ignore_3b_poly": [["h2o", "h2o", "h2o"]] if no_3b else [],
    }
    with open(name, "w") as f:
        json.dump({"Note": "MB-pol water", "MBX": settings}, f, indent=2)
    return name


def attach_mbx(atoms, periodic=False, **options):
    """Give an O,H,H,O,H,H,... Atoms object an MB-pol calculator."""
    from ase_mbx import MBXCalculator
    n = len(atoms) // 3
    if atoms.get_chemical_symbols() != ["O", "H", "H"] * n:
        raise ValueError("MBX needs the atoms molecule by molecule in the order O, H, H")
    atoms.pbc = periodic
    name = write_json("mbx_periodic.json" if periodic else "mbx_cluster.json", periodic, **options)
    atoms.calc = MBXCalculator(json_file=name, nat_monomers=[3] * n, monomer_names=["h2o"] * n)
    return atoms


def cluster(positions):
    return attach_mbx(Atoms("OH2" * (len(positions) // 3), positions=positions))


def release(atoms):
    """MBX holds one system per process: release it before building the next calculator."""
    atoms.calc.mbx.finalize()


def energy(positions):
    """Energy of a cluster in kcal/mol."""
    atoms = cluster(positions)
    e = atoms.get_potential_energy() / KCAL
    release(atoms)
    return e


def check():
    atoms = cluster([[0, 0, 0], [0, 0, 1], [1, 0, 0]])
    e, f = atoms.get_potential_energy(), atoms.get_forces()
    ref_f = [[2.516989500971, 0, 2.516989500971], [-1.058504812470, 0, -1.458484688502], [-1.458484688502, 0, -1.058504812470]]
    print(f"energy {e:.9f} eV   (MBX documentation: 0.196946434)")
    print(f"largest force difference {np.abs(f - ref_f).max():.1e} eV/A")
    print("PASS" if abs(e - 0.196946434111) < 1e-6 and np.allclose(f, ref_f, atol=1e-5) else "FAIL")


def dimer():
    atoms = cluster(DIMER)
    total = atoms.get_potential_energy() / KCAL
    parts, elec = atoms.calc.get_energy_component_breakdown(atoms), atoms.calc.get_electrostatic_energy_breakdown(atoms)
    found = dict(one_body=parts.one_body, two_body=parts.two_body, dispersion=parts.dispersion, permanent=elec.permanent, induced=elec.induced)
    found = {k: v / KCAL for k, v in found.items()} | dict(total=total)
    print("term           MBX   expected  (kcal/mol)")
    for k, v in EXPECT_DIMER.items():
        print(f"{k:<11}{found[k]:8.3f} {v:9.3f}")


def scan():
    a, b = DIMER[:3], DIMER[3:]
    axis = b[0] - a[0]
    r0 = np.linalg.norm(axis)
    e_far = energy(a) + energy(b)
    print("R_OO (A)   interaction energy (kcal/mol)")
    for r in np.arange(2.4, 8.01, 0.2):
        moved = b + (r - r0) * axis / r0
        print(f"{r:7.2f} {energy(np.vstack([a, moved])) - e_far:12.3f}")


def trimer():
    from itertools import combinations
    w = TRIMER.reshape(3, 3, 3)
    e = {s: energy(np.vstack([w[i] for i in s])) for k in (1, 2, 3) for s in combinations(range(3), k)}
    e2 = {s: e[s] - e[s[:1]] - e[s[1:]] for s in combinations(range(3), 2)}
    e3 = e[0, 1, 2] - sum(e2.values()) - sum(e[i,] for i in range(3))
    print(f"one-body {sum(e[i,] for i in range(3)):8.3f}\ntwo-body {sum(e2.values()):8.3f}\nthree-body {e3:6.3f}   kcal/mol")


def md(args):
    from ase.md.langevin import Langevin
    from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
    from ase.md.verlet import VelocityVerlet
    atoms = attach_mbx(io.read(args.init), periodic=True)
    if min(atoms.cell.lengths()) < 2 * 9.0:
        raise ValueError("the box must be at least twice the real-space cutoff (9 A)")
    rng = np.random.default_rng(1)
    MaxwellBoltzmannDistribution(atoms, temperature_K=args.temp, rng=rng)
    Stationary(atoms)
    n, dt = len(atoms) // 3, args.dt * units.fs

    def log(dyn):
        ep, ek = atoms.get_potential_energy() / n / KCAL, atoms.get_kinetic_energy() / n / KCAL
        print(f"{dyn.get_time() / units.fs / 1000:8.3f} ps  T {atoms.get_temperature():6.1f} K  Epot {ep:9.4f}  Etot {ep + ek:9.4f} kcal/mol per molecule", flush=True)

    print("NVT")
    nvt = Langevin(atoms, dt, temperature_K=args.temp, friction=0.01 / units.fs, rng=rng)
    nvt.attach(log, args.every, nvt)
    nvt.run(args.nvt)
    print("NVE: Etot must stay constant")
    nve = VelocityVerlet(atoms, dt, trajectory="nve.traj", loginterval=args.every)
    nve.attach(log, args.every, nve)
    nve.run(args.nve)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="task", required=True)
    for name in ("check", "dimer", "scan", "trimer"):
        sub.add_parser(name)
    q = sub.add_parser("md")
    q.add_argument("init", help="starting box, e.g. plugins/ase/examples/water/initial.extxyz of MBX")
    q.add_argument("--temp", type=float, default=298.15, help="temperature in K")
    q.add_argument("--dt", type=float, default=0.5, help="time step in fs")
    q.add_argument("--nvt", type=int, default=2000, help="equilibration steps")
    q.add_argument("--nve", type=int, default=2000, help="production steps")
    q.add_argument("--every", type=int, default=20, help="print interval in steps")
    a = p.parse_args()
    md(a) if a.task == "md" else globals()[a.task]()
