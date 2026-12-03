"""VF-J7 -- the gauge algebras forced on the toric divisors of the generated bases (generic Weierstrass model). FORMAL LAYER ONLY;
tier B (exact integer arithmetic, with controls) on tier L inputs (LITERATURE_PINS.md section 7).

Inputs (literature, read; section 7 of the pins):
  * the type-to-algebra table and the monodromy conditions (Morrison-Taylor, arXiv:1412.6112v4, Table 1 p.5, p.12-13, App. A p.30;
    Grassi-Morrison, arXiv:1109.0042v2, Table 4 p.12): II none, III su2, IV su3 or su2, I0* so8 or so7 or g2, IV* e6 or f4, III* e7,
    II* e8; IV su3 iff (g/z^2)|_D is a perfect square; IV* e6 iff (g/z^4)|_D is a perfect square; I0* so8 if the cubic
    x^3 + (f/z^2)|_D x + (g/z^3)|_D splits completely, so7 if it has exactly one linear factor, g2 otherwise;
  * for generic coefficients on a toric divisor (Anderson-Taylor, arXiv:1405.2074v4, section 9, p.60-61): the leading coefficient
    is a perfect square only if it is a single even monomial; so8 needs single monomials f2, g3 with f2^3 proportional to g3^2;
    so7 needs g3 = 0 and f2 not a perfect square.
  Anderson-Taylor state this for P^1-bundles over toric surfaces; applying it to every generated toric base is this programme's
  reading (the argument is the same: a generic member of a linear system with two or more monomials is not a square or a cube).

Derived here (marked [D] in the report): a single monomial m, as a section on D_i, is a square (a cube) iff its order of vanishing
<m, v_j> + n along every curve D_i D_j (j adjacent to i) is even (divisible by 3) -- in each torus chart of D_i these orders are the
exponents of the two local coordinates; and for I0* with both f2 and g3 single monomials, f2^3 ~ g3^2 iff 3 ord_j(f2) = 2 ord_j(g3)
for every adjacent j.

Certificates (for Lean): for every leading coefficient that matters, either two distinct monomials of the slice
{<m, v_j> >= -n, <m, v_i> = c} (then it is not a single monomial), or one monomial m0 with six certificates bounding every coordinate
of every slice monomial by m0's (then it is the only one) -- the certificates of toric_bases.py, with the level -1 replaced by c.

    python3 vacua_filter/generators/toric_gauge.py [--emit]
    python3 vacua_filter/generators/toric_gauge.py --selftest
"""
import itertools
import json
import multiprocessing
import os
import pathlib
import sys
from collections import Counter
from fractions import Fraction
from math import lcm

VF = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(VF))
from generators import toric_bases as TB            # noqa: E402

SURVEY = VF / "data" / "toric_survey_rays_le_8.json"
RESOLVED = VF / "data" / "toric_survey_refused_resolved.json"
OUT = VF / "data" / "toric_gauge.json"

# Morrison-Taylor 1412.6112v4 section 5.1 (printed 15-16), the P^1-bundles over P^2 with twist n: the printed gauge algebra
PRINTED_MT = {4: "su2", 5: "g2", 6: "so8", 7: "f4", 8: "f4", 9: "e6", 10: "e7", 11: "e7", 12: "e7", 18: "e8"}


def slice_certificate(rays, i, n, c, m0, k, sign):
    """(mu, l, t): mu * sign * e_k = sum_{j != i} l_j v_j + t v_i, l >= 0, mu > 0, so that every m with <m, v_j> >= -n (j != i) and
    <m, v_i> = c has mu * sign * m_k >= -n * sum(l) + t * c; returned only if that excludes sign * m_k <= sign * m0_k - 1."""
    target = tuple(sign if a == k else 0 for a in range(3))
    cols = [(rays[j], n, j) for j in range(len(rays)) if j != i] + [(rays[i], -c, "+"), (tuple(-x for x in rays[i]), c, "-")]
    best = None
    for trip in itertools.combinations(range(len(cols)), 3):
        lam = TB.solve3(*(cols[a][0] for a in trip), target)
        if lam is None or any(x < 0 for x in lam):
            continue
        cost = sum(x * cols[a][1] for x, a in zip(lam, trip))          # the lower bound on sign * m_k is -cost
        if best is None or cost < best[0]:
            best = (cost, trip, lam)
    if best is None:
        return None
    _, trip, lam = best
    mu = lcm(*[x.denominator for x in lam])
    l, t = [0] * len(rays), 0
    for a, x in zip(trip, lam):
        tag = cols[a][2]
        if tag == "+":
            t += int(x * mu)
        elif tag == "-":
            t -= int(x * mu)
        else:
            l[tag] = int(x * mu)
    if not mu * (sign * m0[k] - 1) < -n * sum(l) + t * c:
        return None
    return [mu, l, t]


def check_slice_certificate(rays, i, n, c, m0, k, sign, cert):
    """The check Lean will make: the identity, l >= 0, mu > 0, and the strict inequality."""
    mu, l, t = cert
    lhs = [mu * (sign if a == k else 0) for a in range(3)]
    rhs = [sum(l[j] * rays[j][a] for j in range(len(rays)) if j != i) + t * rays[i][a] for a in range(3)]
    return mu > 0 and all(x >= 0 for x in l) and l[i] == 0 and lhs == rhs and mu * (sign * m0[k] - 1) < -n * sum(l) + t * c


def leading(rays, i, n, c, pts):
    """The monomials of the slice; a certificate that there is one, or two of them."""
    sl = sorted(m for m in pts if TB.dot(m, rays[i]) == c)
    if not sl:
        return {"n": n, "c": c, "count": 0}
    if len(sl) >= 2:
        return {"n": n, "c": c, "count": len(sl), "m0": list(sl[0]), "m1": list(sl[1]), "unique": False, "dirs": []}
    dirs = [slice_certificate(rays, i, n, c, sl[0], k, s) for k in range(3) for s in (1, -1)]
    if any(d is None for d in dirs):
        return None
    assert all(check_slice_certificate(rays, i, n, c, sl[0], k, s, d) for (k, s), d in zip([(k, s) for k in range(3) for s in (1, -1)], dirs))
    return {"n": n, "c": c, "count": 1, "m0": list(sl[0]), "unique": True, "dirs": dirs}


def adjacent(cones, i):
    return sorted({j for cone in cones if i in cone for j in cone if j != i})


def orders(rays, nbrs, m, n):
    return [TB.dot(m, rays[j]) + n for j in nbrs]


def algebra(rays, cones, i, a, b, pts, always_split=False):
    """(algebra, certificates) for divisor i with orders (a, b) of f, g. `always_split` (control only) treats every leading coefficient
    of IV and IV* as a perfect square."""
    t = TB.kodaira(a, b)
    nb = adjacent(cones, i)
    sq = 2
    if t in ("none", "II"):
        return t, "none", []
    if t == "III":
        return t, "su2", []
    if t == "IIIs":
        return t, "e7", []
    if t == "IIs":
        return t, "e8", []
    if t in ("IV", "IVs"):
        L = leading(rays, i, 6, b - 6, pts[6])
        split = always_split or (L["unique"] and all(o % sq == 0 for o in orders(rays, nb, L["m0"], 6)))
        return t, ({"IV": "su3", "IVs": "e6"}[t] if split else {"IV": "su2", "IVs": "f4"}[t]), [L]
    # I0*
    if a == 2 and b == 3:
        F, G = leading(rays, i, 4, -2, pts[4]), leading(rays, i, 6, -3, pts[6])
        so8 = F["unique"] and G["unique"] and all(3 * p == 2 * q for p, q in zip(orders(rays, nb, F["m0"], 4), orders(rays, nb, G["m0"], 6)))
        return t, ("so8" if so8 else "g2"), [F, G]
    if a == 2:                                              # g3 = 0: x (x^2 + f2)
        F = leading(rays, i, 4, -2, pts[4])
        sqr = F["unique"] and all(o % sq == 0 for o in orders(rays, nb, F["m0"], 4))
        return t, ("so8" if sqr else "so7"), [F]
    G = leading(rays, i, 6, -3, pts[6])                     # f2 = 0: x^3 + g3
    cube = G["unique"] and all(o % 3 == 0 for o in orders(rays, nb, G["m0"], 6))
    return t, ("so8" if cube else "g2"), [G]


def analyse(r, always_split=False):
    try:
        os.nice(10)
    except OSError:
        pass
    rays, cones = [tuple(v) for v in r["rays"]], [tuple(sorted(c)) for c in r["cones"]]
    pts = {4: TB.lattice_points(rays, 4), 6: TB.lattice_points(rays, 6)}
    divs = []
    for i, (a, b) in enumerate(r["orders"]):
        t, alg, certs = algebra(rays, cones, i, a, b, pts, always_split)
        if alg != "none":
            divs.append({"i": i, "type": t, "orders": [a, b], "algebra": alg, "certs": certs})
    return divs


def admitted():
    out = []
    for path, tag in ((SURVEY, "survey"), (RESOLVED, "resolved")):
        for k, r in enumerate(json.loads(path.read_text())["fans"]):
            if r["status"] == "ADMITTED":
                out.append({**r, "source": tag, "index": k})
    return out


def family_algebras(name):
    fam = {f[0]: f for f in TB.families()}[name]
    b = TB.analyse(*fam)
    if b["status"] != "ADMITTED":
        return b["status"], []
    return b["status"], [d["algebra"] for d in analyse({"rays": b["rays"], "cones": b["cones"], "orders": b["orders_on_divisors"]})]


def selftest():
    ok = True
    # 1. comparison with the printed list (tier B against tier L)
    for n, alg in PRINTED_MT.items():
        st, algs = family_algebras(f"P1_bundle_over_P2_n{n}")
        good = st == "ADMITTED" and algs == [alg]
        ok = ok and good
        print(("PASS" if good else "FAIL"), f"P1-bundle over P2, n = {n}: printed {alg}, computed {algs} ({st})")
    for n in (0, 1, 2, 3):
        st, algs = family_algebras(f"P1_bundle_over_P2_n{n}")
        good = algs == []
        ok = ok and good
        print(("PASS" if good else "FAIL"), f"P1-bundle over P2, n = {n}: no forced algebra, computed {algs}")
    # 2. controls that must change the answer
    st, algs6 = family_algebras("P1_bundle_over_P2_n6")
    fam = {f[0]: f for f in TB.families()}
    b7 = TB.analyse(*fam["P1_bundle_over_P2_n7"])
    wrong = analyse({"rays": b7["rays"], "cones": b7["cones"], "orders": b7["orders_on_divisors"]}, always_split=True)
    ctrl = {"treating every leading coefficient as a square turns f4 (n = 7) into e6, against the printed f4": [d["algebra"] for d in wrong] == ["e6"]}
    b6 = TB.analyse(*fam["P1_bundle_over_P2_n6"])
    rays6, cones6 = [tuple(v) for v in b6["rays"]], [tuple(c) for c in b6["cones"]]
    pts6 = {4: TB.lattice_points(rays6, 4), 6: TB.lattice_points(rays6, 6)}
    i6 = next(d["i"] for d in analyse({"rays": b6["rays"], "cones": b6["cones"], "orders": b6["orders_on_divisors"]}))
    G = leading(rays6, i6, 6, -3, pts6[6])
    cert = G["dirs"][0]
    bad = [cert[0], cert[1], cert[2] + 1]
    ctrl["a tampered uniqueness certificate (n = 6) is rejected by the check"] = not check_slice_certificate(rays6, i6, 6, -3, G["m0"], 0, 1, bad)
    ctrl["an extra monomial (pts of g plus one point of the slice shifted) breaks uniqueness"] = (
        leading(rays6, i6, 6, -3, pts6[6] + [tuple(x + y for x, y in zip(G["m0"], (1, 0, 0)))] if TB.dot((1, 0, 0), rays6[i6]) == 0
                else pts6[6] + [tuple(x + y for x, y in zip(G["m0"], (0, 1, 0)))])["count"] == 2)
    for k, v in ctrl.items():
        print(("PASS" if v else "FAIL"), "CONTROL", k)
    return 0 if ok and all(ctrl.values()) else 1


def main(argv):
    if "--selftest" in argv:
        return selftest()
    fans = admitted()
    with multiprocessing.Pool(4) as pool:
        res = pool.map(analyse, fans, chunksize=16)
    rows = []
    for r, divs in zip(fans, res):
        rows.append({"source": r["source"], "index": r["index"], "n_rays": r["n_rays"], "smooth": r.get("smooth"),
                     "algebras": sorted(d["algebra"] for d in divs), "divisors": divs})
    alg = Counter(d["algebra"] for row in rows for d in row["divisors"])
    combos = Counter(" + ".join(row["algebras"]) or "none" for row in rows)
    summary = {"admitted_fans": len(rows), "fans_with_a_forced_algebra": sum(1 for r in rows if r["algebras"]),
               "divisors_by_algebra": dict(sorted(alg.items())), "largest_rank_sum": None,
               "algebra_combinations_top": combos.most_common(15)}
    print(json.dumps(summary, indent=1))
    if "--emit" in argv:
        OUT.write_text(json.dumps({"summary": summary, "fans": rows}) + "\n")
        print("wrote", OUT.relative_to(VF.parent))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
