"""Recompute the course's MB-pol numbers with MBX (Modules 12.1 to 12.4 and 12.6).

Needs what mbx_ase_water.py needs (MBX, its ASE plugin, MBX_HOME) and the program built from
mbx_poly2b.cpp, which gives the two-body polynomial without its switch.  Run it in an empty folder:

    python /path/to/mbx_reference.py --poly2b ./poly2b

It prints the numbers quoted on the pages and writes results.json.  Where ../js/mbpol.js already
holds a stored curve, the largest difference from the new values is printed as well.
"""
import argparse
import json
import re
import subprocess
from itertools import combinations
from pathlib import Path

import numpy as np
from ase import Atoms, units
from ase.optimize import BFGS

import mbx_ase_water as course                           # the script printed in Module 12.6

HERE = Path(__file__).resolve().parent
MBPOL_JS = HERE.parent / "js/mbpol.js"
KCAL = units.kcal / units.mol
TERMS = ("one_body", "two_body", "three_body", "dispersion")


def evaluate(pos, physics=False):
    """One MBX call, energies in kcal/mol. physics=True switches the 2B and 3B polynomials off."""
    atoms = Atoms("OH2" * (len(pos) // 3), positions=pos)
    course.attach_mbx(atoms, no_2b=physics, no_3b=physics)
    out = {"total": atoms.get_potential_energy() / KCAL}
    parts = atoms.calc.get_energy_component_breakdown(atoms)
    elec = atoms.calc.get_electrostatic_energy_breakdown(atoms)
    out |= {k: getattr(parts, k) / KCAL for k in TERMS}
    out |= {"permanent": elec.permanent / KCAL, "induced": elec.induced / KCAL}
    course.release(atoms)
    return out


def body_orders(pos, physics=False):
    """Total k-body energies of a cluster by inclusion-exclusion over all its subsets."""
    w = np.asarray(pos).reshape(-1, 3, 3)
    delta, by_k = {}, {}
    for k in range(1, len(w) + 1):
        for s in combinations(range(len(w)), k):
            d = evaluate(np.vstack([w[i] for i in s]), physics)["total"]
            d -= sum(v for t, v in delta.items() if set(t) < set(s))
            delta[s] = d
            by_k[k] = by_k.get(k, 0.0) + d
    return by_k


def optimise(pos, fmax=1e-4):
    """Relax on the MB-pol surface. Returns energy (kcal/mol), positions and the largest force (eV/A)."""
    atoms = course.cluster(pos)
    BFGS(atoms, logfile=None).run(fmax=fmax, steps=2000)
    e, x = atoms.get_potential_energy() / KCAL, atoms.get_positions()
    fm = float(np.linalg.norm(atoms.get_forces(), axis=1).max())
    course.release(atoms)
    return e, x, fm


def oo_distances(pos):
    return [float(np.linalg.norm(a - b)) for a, b in combinations(np.asarray(pos)[::3], 2)]


def tetramer_guess(roo=2.75):
    """Cyclic tetramer: each molecule donates to the next; the free H alternate up and down."""
    corners = np.array([[0, 0, 0], [roo, 0, 0], [roo, roo, 0], [0, roo, 0]], float)
    pos = []
    for i, o in enumerate(corners):
        u = corners[(i + 1) % 4] - o
        u /= np.linalg.norm(u)
        c, s = np.cos(np.radians(104.5)), np.sin(np.radians(104.5)) * (1 if i % 2 == 0 else -1)
        pos += [o, o + 0.97 * u, o + 0.96 * (c * u + s * np.array([0, 0, 1.0]))]
    return np.array(pos)


def polynomials(exe, dimers):
    """(switched, unswitched) two-body polynomial of each dimer, from the mbx_poly2b program."""
    text = "\n".join(" ".join(f"{v:.10f}" for v in d.ravel()) for d in dimers)
    out = subprocess.run([exe], input=text, capture_output=True, text=True, check=True).stdout
    return [tuple(map(float, line.split())) for line in out.splitlines() if line.strip()]


def difference(new, old):
    """Largest difference per column, absolute and relative to max(|value|, 1)."""
    new, old = np.array(new, float), np.array(old, float)
    diff = np.abs(new - old)
    return dict(max_abs=diff.max(axis=0).tolist(), max_rel=(diff / np.maximum(np.abs(old), 1.0)).max(axis=0).tolist())


def main():
    args = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    args.add_argument("--poly2b", required=True, help="program built from mbx_poly2b.cpp")
    exe = str(Path(args.parse_args().poly2b).resolve())
    data = json.loads(re.search(r"const DATA = (\{.*?\});\n", MBPOL_JS.read_text(), re.S).group(1))
    res = {}

    # monomer at its MB-pol minimum: geometry, charges, dipole moment
    e, x, fm = optimise([[0, 0, 0], [0.9572, 0, 0], [-0.24, 0.9266, 0]], fmax=1e-6)
    atoms = course.cluster(x)
    atoms.get_potential_energy()
    q = np.asarray(atoms.calc.get_electrostatic_site_charges(atoms))
    sites = np.asarray(atoms.calc.get_electrostatic_site_coordinates(atoms)).reshape(-1, 3)
    course.release(atoms)
    r1, r2 = x[1] - x[0], x[2] - x[0]
    res["monomer"] = dict(energy=e, fmax=fm, r1=float(np.linalg.norm(r1)), r2=float(np.linalg.norm(r2)),
                          theta=float(np.degrees(np.arccos(r1 @ r2 / np.linalg.norm(r1) / np.linalg.norm(r2)))),
                          charges=q.tolist(), dipole_debye=float(np.linalg.norm(q @ sites) / 0.20819434))

    # dimer and trimer at the script's geometries; minima of dimer, trimer and tetramer
    res["dimer"] = evaluate(course.DIMER) | {"roo": oo_distances(course.DIMER)}
    e, x, fm = optimise(course.DIMER)
    res["dimer_min"] = dict(energy=e, fmax=fm, roo=oo_distances(x))
    for name, start in (("trimer", course.TRIMER), ("tetramer", tetramer_guess())):
        e, x, fm = optimise(start)
        geom = course.TRIMER if name == "trimer" else x
        res[name] = dict(min_energy=e, fmax=fm, roo_min=oo_distances(x), pos=np.asarray(geom).tolist(),
                         total=evaluate(geom), full=body_orders(geom), physics=body_orders(geom, physics=True))

    # dimer scan: molecule B moved along the O-O line (same geometries as dimerAt() in mbpol.js)
    a, b = np.array(data["dimer"]["a"]), np.array(data["dimer"]["b"])
    u0 = b[0] - a[0]
    r0 = np.linalg.norm(u0)
    move = lambda r: b + u0 * (r - r0) / r0
    R = [row[0] for row in data["dimer"]["scan"]]
    poly = polynomials(exe, [np.vstack([a, move(r)]) for r in R])
    res["dimer_scan"] = [[r, sw, raw] for r, (sw, raw) in zip(R, poly)]
    terms, mismatch = [], 0.0
    for r, (sw, _) in zip(R, poly):
        if r >= 1.8:
            v = evaluate(np.vstack([a, move(r)]))
            mismatch = max(mismatch, abs(v["two_body"] - sw))
            inter = v["total"] - evaluate(a)["total"] - evaluate(move(r))["total"]
            terms.append([r, v["permanent"], v["induced"], v["dispersion"], v["two_body"], inter])
    res["poly2b_vs_mbx_max_difference"] = mismatch
    res["dimer_scan_terms"] = terms                  # [R, permanent, induced, dispersion, 2B poly, interaction]

    # cyclic trimer expanded uniformly (same geometries as trimerAt()): total 2B, 3B induction, 3B polynomial
    W = np.array(data["trimer"]["W"])
    centre, RT = W[:, 0].mean(axis=0), 2.79994
    res["trimer_scan"] = []
    for row in data["trimer"]["scan"]:
        pos = np.vstack([w + (w[0] - centre) * (row[0] / RT - 1) for w in W])
        full, phys = body_orders(pos), body_orders(pos, physics=True)
        res["trimer_scan"].append([row[0], full[2], phys[3], full[3] - phys[3]])

    # the hole: the donor H of molecule A moved along its O-H bond towards molecule B
    h = 1 + int(np.argmin([np.linalg.norm(a[i] - b[0]) for i in (1, 2)]))
    bond = (a[h] - a[0]) / np.linalg.norm(a[h] - a[0])
    res["hole"] = []
    for row in data["hole"]:
        pos = np.vstack([a, b])
        pos[h] += row[0] * bond
        v = evaluate(pos)
        res["hole"].append([row[0], float(np.linalg.norm(pos[h] - b[0])), v["one_body"], v["two_body"],
                            v["dispersion"], v["permanent"] + v["induced"]])

    res["difference_from_stored"] = dict(dimer_scan=difference(res["dimer_scan"], data["dimer"]["scan"]),
                                         trimer_scan=difference(res["trimer_scan"], data["trimer"]["scan"]),
                                         hole=difference(res["hole"], data["hole"]))
    Path("results.json").write_text(json.dumps(res, indent=1))

    for k in ("monomer", "dimer", "dimer_min", "poly2b_vs_mbx_max_difference", "difference_from_stored"):
        print(k, json.dumps(res[k]))
    for k in ("trimer", "tetramer"):
        print(k, json.dumps({n: v for n, v in res[k].items() if n != "pos"}))


if __name__ == "__main__":
    main()
