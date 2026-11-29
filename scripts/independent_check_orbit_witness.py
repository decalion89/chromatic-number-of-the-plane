"""Independent check of data/W_moser_orbit_9_33.json, written without any code from hn/.

Claim checked: the 187-point graph with edges at distance 1 and at the Galois orbit d^2 = (9 -+ sqrt33)/6 has no
proper 5-colouring, while its unit-distance edges alone are 5-colourable.

What is independent of the repository's own pipeline:
  * the arithmetic: elements of Q(sqrt3, sqrt11) are 4-tuples of Fractions over the basis (1, sqrt3, sqrt11, sqrt33)
    with the explicit multiplication table below (not hn.field);
  * the edge search: every one of the n(n-1)/2 pairs is decided exactly (no floating-point prefilter);
  * the solver: any DRAT-producing solver can be passed (the recorded run used CaDiCaL, the repository's used kissat).
The formula follows the encoding stated in certificates/W_moser_orbit_9_33_drat_trim_verification.txt (5 variables
per vertex, X(v, c) = 1 + 5v + c, one at-least-one clause per vertex, 5 conflict clauses per edge, unit edges first,
then each distance of the orbit, each in lexicographic order, no colour pinned), so its sha256 can be compared.

usage: python3 scripts/independent_check_orbit_witness.py [graph.json] [--solver PATH] [--drat-trim PATH] [--workdir DIR]
Without --solver only the exact geometry and the formula are checked.
"""
import argparse
import hashlib
import itertools
import json
import os
import subprocess
import sys
import time
from fractions import Fraction as Fr

# ---------------------------------------------------------------- Q(sqrt3, sqrt11), basis (1, s3, s11, s33)
# s3*s3 = 3, s11*s11 = 11, s33*s33 = 33, s3*s11 = s33, s3*s33 = 3*s11, s11*s33 = 11*s3


def mul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (a0 * b0 + 3 * a1 * b1 + 11 * a2 * b2 + 33 * a3 * b3,
            a0 * b1 + a1 * b0 + 11 * (a2 * b3 + a3 * b2),
            a0 * b2 + a2 * b0 + 3 * (a1 * b3 + a3 * b1),
            a0 * b3 + a3 * b0 + a1 * b2 + a2 * b1)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def to_float(a):
    return float(a[0]) + float(a[1]) * 3 ** 0.5 + float(a[2]) * 11 ** 0.5 + float(a[3]) * 33 ** 0.5


ONE = (Fr(1), Fr(0), Fr(0), Fr(0))
D2_LO = (Fr(3, 2), Fr(0), Fr(0), Fr(-1, 6))   # (9 - sqrt33)/6
D2_HI = (Fr(3, 2), Fr(0), Fr(0), Fr(1, 6))    # (9 + sqrt33)/6


def load(path):
    d = json.load(open(path))
    if list(d["field_generators"]) != [3, 11]:
        raise SystemExit("this checker handles Q(sqrt3, sqrt11) only")
    pts = []
    for x, y in d["points"]:
        # the file's basis is indexed by bitmask: 0 -> 1, 1 -> sqrt3, 2 -> sqrt11, 3 -> sqrt33
        pts.append((tuple(Fr(p, q) for p, q in x), tuple(Fr(p, q) for p, q in y)))
    return pts


def edges_at(pts):
    out = {"unit": [], "lo": [], "hi": []}
    for i, j in itertools.combinations(range(len(pts)), 2):
        dx, dy = sub(pts[i][0], pts[j][0]), sub(pts[i][1], pts[j][1])
        d2 = add(mul(dx, dx), mul(dy, dy))
        if d2 == ONE:
            out["unit"].append((i, j))
        elif d2 == D2_LO:
            out["lo"].append((i, j))
        elif d2 == D2_HI:
            out["hi"].append((i, j))
    return out


def formula(n, edges, k=5):
    X = lambda v, c: 1 + k * v + c  # noqa: E731
    cl = [[X(v, c) for c in range(k)] for v in range(n)]
    cl += [[-X(i, c), -X(j, c)] for i, j in edges for c in range(k)]
    return f"p cnf {n * k} {len(cl)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in cl)


def run(cmd, timeout):
    t = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    return p, time.time() - t


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("graph", nargs="?", default=os.path.join(here, "..", "data", "W_moser_orbit_9_33.json"))
    ap.add_argument("--solver"); ap.add_argument("--drat-trim"); ap.add_argument("--workdir", default="/tmp/hn_indep")
    ap.add_argument("--timeout", type=int, default=3600)
    a = ap.parse_args()
    pts = load(a.graph)
    n = len(pts)
    assert len(set(pts)) == n, "repeated point"
    E = edges_at(pts)
    print(f"{os.path.basename(a.graph)}: {n} distinct points; exact distances over Q(sqrt3, sqrt11)")
    print(f"  {len(E['unit'])} edges at d^2 = 1, {len(E['lo'])} at (9 - sqrt33)/6, {len(E['hi'])} at (9 + sqrt33)/6")
    full = formula(n, E["unit"] + E["lo"] + E["hi"])
    head = full.split("\n", 1)[0]
    print(f"  5-colouring formula: {head[6:].replace(' ', ' variables, ', 1)} clauses, "
          f"sha256 {hashlib.sha256(full.encode()).hexdigest()}")
    if not a.solver:
        return
    os.makedirs(a.workdir, exist_ok=True)
    unit = formula(n, E["unit"])
    pu = os.path.join(a.workdir, "unit_k5.cnf")
    open(pu, "w").write(unit)
    p, dt = run([a.solver, pu], a.timeout)
    if p.returncode != 10:
        raise SystemExit(f"unit edges alone: solver exit {p.returncode}, expected SAT (10)")
    lits = {int(t) for line in p.stdout.splitlines() if line.startswith("v") for t in line.split()[1:]}
    col = [next(c for c in range(5) if 1 + 5 * v + c in lits) for v in range(n)]
    assert all(col[i] != col[j] for i, j in E["unit"]), "solver colouring is not proper"
    bad = sum(col[i] == col[j] for i, j in E["lo"] + E["hi"])
    print(f"  unit edges alone: SAT [{dt:.1f}s]; the colouring found is proper (checked) and gives "
          f"{bad} orbit pair(s) one colour")
    pf, proof = os.path.join(a.workdir, "full_k5.cnf"), os.path.join(a.workdir, "full_k5.drat")
    open(pf, "w").write(full)
    p, dt = run([a.solver, pf, proof], a.timeout)
    verdict = {10: "SATISFIABLE", 20: "UNSATISFIABLE"}.get(p.returncode, f"UNKNOWN (exit {p.returncode})")
    print(f"  {os.path.basename(a.solver)}: s {verdict} [{dt:.1f}s]")
    if p.returncode == 20 and a.drat_trim:
        q, dt = run([a.drat_trim, pf, proof], 4 * a.timeout)
        for line in q.stdout.splitlines():
            if line.startswith("s ") or "lemmas in core" in line:
                print(f"  drat-trim: {line} [{dt:.1f}s]")
        os.remove(proof)
        if "s VERIFIED" not in q.stdout:
            sys.exit(1)


if __name__ == "__main__":
    main()
