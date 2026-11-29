"""The independent checker of the 187-point witness (scripts/independent_check_orbit_witness.py): its own arithmetic in
Q(sqrt3, sqrt11), the exact edge counts, and a formula byte-identical to the one in
certificates/W_moser_orbit_9_33_drat_trim_verification.txt.  No solver is run here."""
import hashlib
import importlib.util
import os
import random
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "independent_check_orbit_witness", os.path.join(HERE, "..", "scripts", "independent_check_orbit_witness.py"))
ic = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ic)

DATA = os.path.join(HERE, "..", "data", "W_moser_orbit_9_33.json")
RECORDED_SHA256 = "1c4572e3cce339b8d3e3253740bf1a2f90054ff2beb8a07fd0817b59bf9cc89a"


def test_multiplication_table_agrees_with_floats():
    rng = random.Random(1)
    for _ in range(200):
        a = tuple(Fr(rng.randint(-9, 9), rng.randint(1, 7)) for _ in range(4))
        b = tuple(Fr(rng.randint(-9, 9), rng.randint(1, 7)) for _ in range(4))
        assert abs(ic.to_float(ic.mul(a, b)) - ic.to_float(a) * ic.to_float(b)) < 1e-9


def test_orbit_distances_are_conjugate_roots():
    # d^2 = (9 -+ sqrt33)/6 are the roots of 3X^2 - 9X + 4
    for t in (ic.D2_LO, ic.D2_HI):
        val = ic.add(ic.sub(ic.mul((Fr(3), Fr(0), Fr(0), Fr(0)), ic.mul(t, t)),
                            ic.mul((Fr(9), Fr(0), Fr(0), Fr(0)), t)), (Fr(4), Fr(0), Fr(0), Fr(0)))
        assert val == (0, 0, 0, 0)


def test_edges_and_formula_match_the_recorded_run():
    pts = ic.load(DATA)
    assert len(pts) == len(set(pts)) == 187
    E = ic.edges_at(pts)
    assert (len(E["unit"]), len(E["lo"]), len(E["hi"])) == (508, 243, 252)
    full = ic.formula(len(pts), E["unit"] + E["lo"] + E["hi"])
    assert full.startswith("p cnf 935 5202\n")
    assert hashlib.sha256(full.encode()).hexdigest() == RECORDED_SHA256
