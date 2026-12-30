"""Analyse a liquid run of mbx_ase_water.py (Module 12.6).

    python mbx_ase_water.py md initial.extxyz --nvt 10000 --nve 20000 --every 100 > md.out
    python mbx_analyse.py nve.traj md.out

Prints energy conservation, temperature, potential energy, heat of vaporisation, the peaks of
g_OO(r) and a diffusion coefficient, all from the constant-energy (NVE) part.
"""
import argparse
import re

import numpy as np
from ase import units
from ase.io import read

KCAL = units.kcal / units.mol
# Average potential energy of one isolated MB-pol molecule at 298.15 K (classical Langevin MD, 100 ps, this MBX)
V_GAS = 0.912                              # kcal/mol; the harmonic estimate 1.5 RT is 0.889


def nve_log(path):
    """Columns time/ps, T/K, Epot, Etot (kcal/mol per molecule) of the NVE part of the output."""
    text = open(path).read().split("NVE: Etot must stay constant")[1]
    pattern = r"([\d.]+) ps\s+T\s+([\d.]+) K\s+Epot\s+(\S+)\s+Etot\s+(\S+)"
    return np.array(re.findall(pattern, text), float).T


def rdf_oo(frames, rmax=9.0, width=0.05):
    edges = np.arange(0.0, rmax + width / 2, width)
    hist = np.zeros(len(edges) - 1)
    for atoms in frames:
        oxygen = atoms[atoms.numbers == 8]
        d = oxygen.get_all_distances(mic=True)[np.triu_indices(len(oxygen), 1)]
        hist += np.histogram(d, edges)[0]
    n = len(frames[0]) // 3
    ideal = 4 / 3 * np.pi * np.diff(edges**3) * n * (n - 1) / 2 / frames[0].get_volume()
    return edges[:-1] + width / 2, hist / len(frames) / ideal


def peak(r, g, lo, hi, sign=1):
    """Position and height of the maximum (sign=1) or minimum (sign=-1) from a parabola near it."""
    window = np.where((r >= lo) & (r <= hi))[0]
    i = window[np.argmax(sign * g[window])]
    near = slice(i - 3, i + 4)
    a, b, c = np.polyfit(r[near], g[near], 2)
    x = -b / (2 * a)
    return x, a * x * x + b * x + c


def diffusion(frames, dt_ps, fit=(1.0, 4.0)):
    """Einstein relation for the oxygen atoms, all time origins, centre-of-mass motion removed."""
    pos = np.array([a.positions[a.numbers == 8] - a.get_center_of_mass() for a in frames])
    lags = np.arange(1, int(round(fit[1] / dt_ps)) + 1)
    msd = np.array([((pos[k:] - pos[:-k]) ** 2).sum(axis=2).mean() for k in lags])
    use = lags * dt_ps >= fit[0]
    return np.polyfit(lags[use] * dt_ps, msd[use], 1)[0] / 6


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("traj")
    p.add_argument("log")
    args = p.parse_args()

    t, temp, epot, etot = nve_log(args.log)
    frames = read(args.traj, index=":")
    n = len(frames[0]) // 3
    interval = t[1] - t[0]
    print(f"molecules {n}, NVE length {t[-1]:.2f} ps, {len(frames)} frames every {interval * 1000:.0f} fs")
    print(f"temperature        {temp.mean():.1f} +- {temp.std():.1f} K")
    print(f"total energy       mean {etot.mean():.4f}, std {etot.std():.4f}, drift {np.polyfit(t, etot, 1)[0]:+.5f} kcal/mol per molecule per ps")

    blocks = [b.mean() for b in np.array_split(epot, 5)]
    err = np.std(blocks, ddof=1) / np.sqrt(5)
    dh = V_GAS - epot.mean() + units.kB * temp.mean() / KCAL
    print(f"potential energy   {epot.mean():.3f} +- {err:.3f} kcal/mol per molecule")
    print(f"heat of vaporisation  <V_gas> - U/N + RT = {dh:.2f} kcal/mol")

    r, g = rdf_oo(frames)
    for name, lo, hi, sign in (("first peak", 2.5, 3.2, 1), ("first minimum", 3.0, 4.0, -1), ("second peak", 4.0, 5.2, 1)):
        x, y = peak(r, g, lo, hi, sign)
        print(f"g_OO {name:<14} r = {x:.2f} A, g = {y:.2f}")
    print(f"diffusion coefficient  {diffusion(frames, interval):.3f} A^2/ps")


if __name__ == "__main__":
    main()
