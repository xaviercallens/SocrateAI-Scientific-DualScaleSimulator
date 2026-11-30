"""VF-J5 -- the flux layer for smooth Weierstrass elliptic fourfolds over the generated toric bases. FORMAL LAYER ONLY; tier B (exact
arithmetic, with controls) on tier L inputs (LITERATURE_PINS.md section 6).

Inputs (literature, read; see section 6):
  * the total Chern class of Y (Collinucci-Savelli eq. (9)): c(Y) = c(B)(1+2F)(1+3F)(1+F-c1)/(1+6F), the zero section being S = F - c1;
  * S.S = -c1.S and S.pi*(a b c) = int_B a b c, pulled-back quartics vanish (CS (10)-(11); Krause-Mayrhofer-Weigand (B.4), (B.5));
  * Sethi-Vafa-Witten: chi = 12 int_B c1 (c2 + 30 c1^2), chi/24 = 12 + 15 c1^3 (with c1 c2 = 24), and int c2^2 = 480 + chi/3;
  * Collinucci-Savelli: G4 integral for a smooth Weierstrass CY4 with section, because c2 - c1^2 of the base is even;
  * the tadpole N_D3 + (1/2) int G4^2 = chi/24 and the Lorentz-invariance conditions (KMW (4.4), (4.12)).

What is computed, for every generated fan whose Weierstrass model can be smooth (no stratum with forced orders (>= 1, >= 2)):
  (a) c1(Y) = 0 and c2(Y) = c2(B) + 11 c1^2 + 12 S c1, from the Chern class above with the rule S.S = -c1.S;
  (b) chi(Y) = int c4(Y) from that Chern class equals SVW's 12 (24 + 30 c1^3): an independent route to the pinned formula;
  (c) int c2(Y)^2 = 576 + 120 c1^3 = 480 + chi/3;
  (d) chi/24 = 12 + 15 c1^3 is a positive integer: the D3 charge when G4 = 0;
  (e) on every generated fan (smooth or not), c2(B).D_i - c1(B)^2.D_i is even for every toric divisor: Collinucci-Savelli's proposition, so
      int c2(Y).x is even on the vertical classes x = S.D_i (and trivially on D_i D_j), the evenness of c2(Y) on the vertical lattice.
  Vertical flux: for G = a^i S.D_i + b^{ij} D_i D_j the Lorentz conditions of KMW (4.4) are the pairings of G with the generators, so
  int G^2 = a^i (G.S.D_i) + b^{ij} (G.D_i.D_j) = 0 for every vertical flux satisfying them (an identity, not a computation here): the vertical
  sector contributes nothing to the tadpole, and N_D3 = chi/24.

    python3 vacua_filter/generators/toric_flux.py [--emit]
    python3 vacua_filter/generators/toric_flux.py --selftest
"""
import json
import pathlib
import sys
from fractions import Fraction

VF = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(VF))
from generators import toric_intersections as TI    # noqa: E402

SURVEY = VF / "data" / "toric_survey_rays_le_8.json"
RESOLVED = VF / "data" / "toric_survey_refused_resolved.json"
OUT = VF / "data" / "toric_flux.json"
MAXDEG = 4


# ---- the algebra of classes on Y: polynomials in c1, c2, c3 (base Chern classes) and S, with S.S = -c1.S, truncated at degree 4
def deg(m):
    return m[0] + 2 * m[1] + 3 * m[2] + m[3]


def norm(p, rule=-1):
    out = {}
    for m, c in p.items():
        if deg(m) > MAXDEG or c == 0:
            continue
        a1, a2, a3, s = m
        if s >= 2:                                   # S^s = rule^(s-1) c1^(s-1) S
            c = c * rule ** (s - 1)
            a1, s = a1 + s - 1, 1
        out[(a1, a2, a3, s)] = out.get((a1, a2, a3, s), 0) + c
    return {m: c for m, c in out.items() if c != 0}


def add(p, q):
    r = dict(p)
    for m, c in q.items():
        r[m] = r.get(m, 0) + c
    return {m: c for m, c in r.items() if c != 0}


def mul(p, q, rule=-1):
    r = {}
    for m1, c1 in p.items():
        for m2, c2 in q.items():
            m = tuple(a + b for a, b in zip(m1, m2))
            if deg(m) <= MAXDEG + 3:
                r[m] = r.get(m, 0) + c1 * c2
    return norm(r, rule)


def scal(k, p):
    return {m: k * c for m, c in p.items()}


ONE = {(0, 0, 0, 0): Fraction(1)}
C1, C2, C3, S = {(1, 0, 0, 0): Fraction(1)}, {(0, 1, 0, 0): Fraction(1)}, {(0, 0, 1, 0): Fraction(1)}, {(0, 0, 0, 1): Fraction(1)}


def total_chern(rule=-1, shift=1):
    """c(Y) = c(B) (1+2F)(1+3F)(1+F-c1) / (1+6F) with F = S + c1; `shift` is the coefficient of c1 in F - c1's complement (control)."""
    F = add(S, scal(shift, C1))
    cB = add(add(add(ONE, C1), C2), C3)
    num = mul(mul(mul(cB, add(ONE, scal(2, F)), rule), add(ONE, scal(3, F)), rule), add(ONE, add(F, scal(-1, C1))), rule)
    inv, powF = dict(ONE), dict(ONE)
    for k in range(1, MAXDEG + 1):                   # 1/(1+6F) = sum (-6F)^k
        powF = mul(powF, scal(-6, F), rule)
        inv = add(inv, powF)
    return mul(num, inv, rule)


def graded(p, d):
    return {m: c for m, c in p.items() if deg(m) == d}


def integrate(p4, c1cube, c1c2, c3):
    """int_Y of a degree-4 class: only terms linear in S survive, int_Y S.alpha = int_B alpha."""
    val = {(3, 0, 0): c1cube, (1, 1, 0): c1c2, (0, 0, 1): c3}
    total = Fraction(0)
    for (a1, a2, a3, s), c in p4.items():
        if s == 1:
            total += c * val[(a1, a2, a3)]
    return total


def checks(c1cube, c3, rule=-1, shift=1, c1c2=24):
    cY = total_chern(rule, shift)
    res = {"c1_of_Y_is_zero": not graded(cY, 1)}
    c2Y = graded(cY, 2)
    res["c2_of_Y"] = c2Y
    res["c2_formula"] = c2Y == add(add(C2, scal(11, mul(C1, C1))), scal(12, mul(S, C1)))
    chi = integrate(graded(cY, 4), c1cube, c1c2, c3)
    res["chi_from_c4"] = chi
    res["chi_SVW"] = 12 * (24 + 30 * c1cube)
    res["chi_agrees_with_SVW"] = chi == res["chi_SVW"]
    c2sq = integrate(mul(c2Y, c2Y, rule), c1cube, c1c2, c3)
    res["c2_squared"] = c2sq
    res["c2_squared_agrees"] = c2sq == 576 + 120 * c1cube == 480 + Fraction(res["chi_SVW"], 3)
    return res


def parity_ok(t, n, extra=None):
    """For every divisor i: int_B D_i (c2 - c1^2) is even, with c2 = sum_{j<k} D_j D_k. `extra[i]` (control only) is added to that pairing."""
    for i in range(n):
        c2D = sum(t[i][j][k] for j in range(n) for k in range(j + 1, n))
        c1sqD = sum(t[i][j][k] for j in range(n) for k in range(n))
        if (c2D - c1sqD + (0 if extra is None else extra[i])) % 2:
            return False
    return True


def fans():
    for path in (SURVEY, RESOLVED):
        for r in json.loads(path.read_text())["fans"]:
            if r["status"] != "REFUSED":
                yield r


def run():
    rows, parity, n_total, smooth, bad = [], 0, 0, [], []
    for r in fans():
        rays, cones = [tuple(v) for v in r["rays"]], [tuple(c) for c in r["cones"]]
        n = len(rays)
        t = TI.kappa(rays, cones)
        n_total += 1
        parity += 1 if parity_ok(t, n) else 0
        if not r["smooth"]:
            continue
        c1cube = sum(t[i][j][k] for i in range(n) for j in range(n) for k in range(n))
        res = checks(Fraction(c1cube), Fraction(len(cones)))
        ok = res["c1_of_Y_is_zero"] and res["c2_formula"] and res["chi_agrees_with_SVW"] and res["c2_squared_agrees"]
        nd3 = 12 + 15 * c1cube
        ok = ok and res["chi_SVW"] == 24 * nd3 and nd3 > 0
        if not ok:
            bad.append(r["rays"])
        rows.append({"n_rays": n, "n_cones": len(cones), "c1_cubed": c1cube, "n_D3_if_G4_is_zero": nd3, "euler_number": int(res["chi_SVW"]),
                     "int_c2_squared": int(res["c2_squared"])})
    return rows, parity, n_total, bad


def selftest():
    """The checks must be able to fail: a wrong rule, a wrong Chern class and an odd class are each rejected."""
    good = checks(Fraction(64), Fraction(4))                      # P^3: c1^3 = 64, four cones
    ok = good["c1_of_Y_is_zero"] and good["c2_formula"] and good["chi_agrees_with_SVW"] and good["c2_squared_agrees"]
    print("clean P^3:", ok, "| chi =", good["chi_from_c4"], "| int c2^2 =", good["c2_squared"])
    wrong_rule = checks(Fraction(64), Fraction(4), rule=+1)
    wrong_class = checks(Fraction(64), Fraction(4), shift=0)
    t = TI.kappa([(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1)], [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)])
    ctrl = {"S.S = +c1.S gives a chi different from SVW": not wrong_rule["chi_agrees_with_SVW"],
            "F = S (no c1 shift) breaks c1(Y) = 0 or c2(Y)": not (wrong_class["c1_of_Y_is_zero"] and wrong_class["c2_formula"]),
            "a wrong c1.c2 (23 instead of 24) changes chi": not checks(Fraction(64), Fraction(4), c1c2=23)["chi_agrees_with_SVW"],
            "chi does not depend on the third Chern number of B (SVW has no c3 term)": checks(Fraction(64), Fraction(9))["chi_agrees_with_SVW"],
            "adding an odd class to the pairing fails the parity check on P^3": not parity_ok(t, 4, extra=[1, 1, 1, 1]),
            "the unshifted parity check passes on P^3": parity_ok(t, 4)}
    for k, v in ctrl.items():
        print(("PASS" if v else "FAIL"), "CONTROL", k)
    return 0 if ok and all(ctrl.values()) else 1


def main(argv):
    if "--selftest" in argv:
        return selftest()
    rows, parity, n_total, bad = run()
    n3 = [r["n_D3_if_G4_is_zero"] for r in rows]
    summary = {"fans_examined_for_parity": n_total, "fans_with_c2_minus_c1sq_even_on_every_divisor": parity,
               "smooth_flagged_fans": len(rows), "failures": len(bad), "n_D3_range": [min(n3), max(n3)],
               "c1_cubed_range": [min(r["c1_cubed"] for r in rows), max(r["c1_cubed"] for r in rows)],
               "by_rays": {str(k): sum(1 for r in rows if r["n_rays"] == k) for k in sorted({r["n_rays"] for r in rows})}}
    print(json.dumps(summary, indent=1))
    if "--emit" in argv:
        OUT.write_text(json.dumps({"summary": summary, "fans": rows}) + "\n")
        print("wrote", OUT.relative_to(VF.parent))
    return 0 if not bad and parity == n_total else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
