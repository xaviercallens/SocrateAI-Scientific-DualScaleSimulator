"""VF-J4 -- generator and oracle for family VF-E4: the generic elliptic fibration y^2 = x^3 + f x + g
over a smooth complete toric threefold B, f a section of -4K_B, g of -6K_B.  FORMAL LAYER ONLY:
nothing here is scored against data, and no flux is considered.

For a fan with rays v_i (rules: LITERATURE_PINS.md section 5):
  * monomials of f (g) are the lattice points m with <m, v_i> >= -4 (-6) for every ray;
  * a monomial vanishes to order <m, v_i> + 4 (+ 6) along the divisor D_i;
  * the multiplicity of a generic f (g) along a stratum S = D_i, D_i ^ D_j or D_i ^ D_j ^ D_k is the
    minimum over monomials of the sum of the orders along the divisors of S;
  * NON-MINIMAL: multiplicities (>= 4, >= 6) on a divisor or on a curve, (>= 8, >= 12) at a point.

What the oracle produces for every stratum, and what Lean then checks (no enumeration in Lean):
  upper bound  a witness monomial m with the stated multiplicity;
  lower bound  integers mu > 0, l_j >= 0 with  mu * sum_{i in S} v_i = sum_j l_j v_j.  Then for every
               monomial of f:  mu * <m, v_S> = sum_j l_j <m, v_j> >= -4 sum_j l_j,  so the multiplicity is
               at least 4|S| + ceil(-4 L / mu)  (and the same with 6).  The l_j are an optimal solution
               of a small linear programme, found exactly by enumerating its basic solutions.
If the two bounds do not meet, the base is REFUSED (certificate gap), never approximated.

Fan certificate: every cone has determinant +-1 (smooth); every wall lies in exactly two cones, on
opposite sides; a generic vector lies in exactly one cone.  These three facts imply that the fan is
complete and has no overlap (a fold-free map of a closed surface onto the sphere of degree one).

    python3 vacua_filter/generators/toric_bases.py [--emit]
    python3 vacua_filter/generators/toric_bases.py --check     exit 1 if ToricData.lean on disk differs
"""
import itertools
import json
import pathlib
import sys
from fractions import Fraction
from math import ceil, floor, lcm

VF = pathlib.Path(__file__).resolve().parents[1]
OUT_JSON = VF / "data" / "toric_bases.json"
OUT_LEAN = VF / "lean" / "VacuaFilter" / "ToricData.lean"
KOD = ["none", "II", "III", "IV", "I0s", "IVs", "IIIs", "IIs", "nonMinimal"]


def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]))


def dot(m, v):
    return m[0] * v[0] + m[1] * v[1] + m[2] * v[2]


def solve3(a, b, c, rhs):
    """x with x[0] a + x[1] b + x[2] c = rhs (Cramer), or None."""
    d = det3(a, b, c)
    if d == 0:
        return None
    return (Fraction(det3(rhs, b, c), d), Fraction(det3(a, rhs, c), d), Fraction(det3(a, b, rhs), d))


# ---------------------------------------------------------------- the candidate family
def families():
    out = [("P3", [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1)], [c for c in itertools.combinations(range(4), 3)]),
           ("P1xP1xP1", [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)],
            [tuple(sorted((a, b, c))) for a in (0, 1) for b in (2, 3) for c in (4, 5)])]
    for n in range(0, 21):                      # P^1 bundles over P^2: P(O + O(n))
        rays = [(1, 0, 0), (0, 1, 0), (-1, -1, n), (0, 0, 1), (0, 0, -1)]
        out.append((f"P1_bundle_over_P2_n{n}", rays, [(i, j, k) for i, j in itertools.combinations(range(3), 2) for k in (3, 4)]))
    for m in range(0, 14):                      # Hirzebruch surface F_m times P^1
        rays = [(1, 0, 0), (0, 1, 0), (-1, m, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
        out.append((f"F{m}_x_P1", rays, [tuple(sorted((a, b, k))) for a, b in ((0, 1), (1, 2), (2, 3), (3, 0)) for k in (4, 5)]))
    return out


# ---------------------------------------------------------------- fan
def walls_of(cones):
    return sorted({w for c in cones for w in itertools.combinations(c, 2)})


def cramer(rays, cone, w):
    a, b, c = (rays[i] for i in cone)
    d = det3(a, b, c)
    return [det3(w, b, c) * d, det3(a, w, c) * d, det3(a, b, w) * d]


def fan_certificate(rays, cones):
    if not all(det3(*(rays[i] for i in c)) in (1, -1) for c in cones):
        return None
    for wl in walls_of(cones):
        cs = [c for c in cones if set(wl) <= set(c)]
        if len(cs) != 2:
            return None
        t = [next(i for i in c if i not in wl) for c in cs]
        if det3(rays[wl[0]], rays[wl[1]], rays[t[0]]) * det3(rays[wl[0]], rays[wl[1]], rays[t[1]]) >= 0:
            return None
    for w in ((1, 2, 5), (2, 3, 7), (3, 5, 11), (5, 7, 13), (7, 11, 17)):
        co = [cramer(rays, c, w) for c in cones]
        if all(x != 0 for row in co for x in row) and sum(1 for row in co if all(x > 0 for x in row)) == 1:
            return w
    return None


# ---------------------------------------------------------------- monomials and multiplicities
def lattice_points(rays, n):
    verts = []
    for a, b, c in itertools.combinations(rays, 3):
        # <m, a> = <m, b> = <m, c> = -n : m solves the transposed system
        rows = (a, b, c)
        cols = [tuple(r[k] for r in rows) for k in range(3)]
        m = solve3(cols[0], cols[1], cols[2], (-n, -n, -n))
        if m is not None and all(dot(m, v) >= -n for v in rays):
            verts.append(m)
    lo = [floor(min(v[k] for v in verts)) for k in range(3)]
    hi = [ceil(max(v[k] for v in verts)) for k in range(3)]
    return [m for m in itertools.product(*(range(lo[k], hi[k] + 1) for k in range(3))) if all(dot(m, v) >= -n for v in rays)]


def lower_certificate(rays, S):
    """Optimal (mu, l): mu * v_S = sum l_j v_j, l >= 0, minimising sum(l) / mu. Exact, by basic solutions."""
    vS = tuple(sum(rays[i][k] for i in S) for k in range(3))
    best = None
    for trip in itertools.combinations(range(len(rays)), 3):
        lam = solve3(*(rays[i] for i in trip), vS)
        if lam is None or any(x < 0 for x in lam):
            continue
        if best is None or sum(lam) < best[0]:
            best = (sum(lam), trip, lam)
    total, trip, lam = best
    mu = lcm(*[x.denominator for x in lam])
    l = [0] * len(rays)
    for i, x in zip(trip, lam):
        l[i] = int(x * mu)
    assert all(mu * vS[k] == sum(l[j] * rays[j][k] for j in range(len(rays))) for k in range(3))
    return mu, l, total


def slice_certificate(rays, i, n, m0, k, sign):
    """(mu, l, t) with  mu * sign * e_k = sum_{j != i} l_j v_j + t v_i,  l >= 0, mu > 0, proving that every
    monomial m of the slice {<m, v_j> >= -n, <m, v_i> = -1} has sign * m_k >= sign * m0_k; None if no such proof."""
    target = tuple(sign if a == k else 0 for a in range(3))
    cols = [(rays[j], n, j) for j in range(len(rays)) if j != i] + [(rays[i], 1, "+"), (tuple(-x for x in rays[i]), -1, "-")]
    best = None
    for trip in itertools.combinations(range(len(cols)), 3):
        lam = solve3(*(cols[a][0] for a in trip), target)
        if lam is None or any(x < 0 for x in lam):
            continue
        cost = sum(x * cols[a][1] for x, a in zip(lam, trip))          # lower bound is -cost
        if best is None or cost < best[0]:
            best = (cost, trip, lam)
    if best is None:
        return None
    cost, trip, lam = best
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
    L = sum(l)
    if not mu * (sign * m0[k] - 1) < -n * L - t:                       # the integer just below must be infeasible
        return None
    return [mu, l, t]


def residual(rays, i, n, pts):
    """The leading coefficient of f (n = 4) or g (n = 6) on D_i when its order there is n - 1: the monomials
    with <m, v_i> = -1. Two of them: the coefficient is a section of a non-trivial bundle on D_i and vanishes
    on a curve. Exactly one: a certificate that it is the only one."""
    sl = sorted(m for m in pts[n] if dot(m, rays[i]) == -1)
    r = {"i": i, "n": n, "m0": list(sl[0]), "n_monomials": len(sl)}
    if len(sl) >= 2:
        r.update({"unique": False, "m1": list(sl[1]), "dirs": []})
        return r
    dirs = [slice_certificate(rays, i, n, sl[0], k, s) for k in range(3) for s in (1, -1)]
    if any(d is None for d in dirs):
        return None
    r.update({"unique": True, "m1": list(sl[0]), "dirs": dirs})
    return r


def kodaira(a, b):
    if a >= 4 and b >= 6:
        return "nonMinimal"
    if a == 0 or b == 0:
        return "none"
    if b == 1:
        return "II"
    if a == 1:
        return "III"
    if b == 2:
        return "IV"
    if a == 2 or b == 3:
        return "I0s"
    if b == 4:
        return "IVs"
    if a == 3:
        return "IIIs"
    return "IIs"


def analyse(name, rays, cones):
    cones = sorted(tuple(sorted(c)) for c in cones)
    w = fan_certificate(rays, cones)
    if w is None:
        return {"name": name, "status": "REFUSED", "reason": "no fan certificate"}
    pts = {4: lattice_points(rays, 4), 6: lattice_points(rays, 6)}
    strata = [(i,) for i in range(len(rays))] + walls_of(cones) + cones
    faces, gap = [], False
    for S in strata:
        mu, l, total = lower_certificate(rays, S)
        f = {"S": list(S), "mu": mu, "l": l}
        for n, key in ((4, "F"), (6, "G")):
            mult = lambda m: sum(dot(m, rays[i]) + n for i in S)       # noqa: E731
            up = min(mult(m) for m in pts[n])
            wit = min(m for m in pts[n] if mult(m) == up)
            low = n * len(S) + ceil(-n * total)
            f["mult" + key], f["m" + key] = up, list(wit)
            gap = gap or (up != low)
        f["non_minimal"] = (f["multF"] >= 8 and f["multG"] >= 12) if len(S) == 3 else (f["multF"] >= 4 and f["multG"] >= 6)
        faces.append(f)
    if gap:
        return {"name": name, "status": "REFUSED", "reason": "certificate gap: a lower bound does not meet its witness"}
    bad = [f["S"] for f in faces if f["non_minimal"]]
    labels = [kodaira(f["multF"], f["multG"]) for f in faces[:len(rays)]]
    # non-toric curves inside a divisor: where the leading coefficient vanishes, the orders reach (4, 6)
    resid = []
    for i, f in enumerate(faces[:len(rays)]):
        a, b = f["multF"], f["multG"]
        n = 6 if (a >= 4 and b == 5) else (4 if (a == 3 and b >= 6) else None)
        if n is None:
            continue
        r = residual(rays, i, n, pts)
        if r is None:
            return {"name": name, "status": "REFUSED", "reason": f"certificate gap: uniqueness of the leading monomial on divisor {i}"}
        resid.append(r)
    bad_resid = [r["i"] for r in resid if not r["unique"]]
    return {"name": name, "status": "ADMITTED" if not (bad or bad_resid) else "REJECTED", "non_minimal_strata": bad,
            "non_minimal_curves_inside_divisors": bad_resid, "resid": resid,
            "rays": [list(v) for v in rays], "cones": [list(c) for c in cones], "w": list(w), "faces": faces,
            "orders_on_divisors": [[f["multF"], f["multG"]] for f in faces[:len(rays)]], "labels": labels,
            "n_monomials": {"f": len(pts[4]), "g": len(pts[6])}}


def render_lean(bases):
    def ints(xs):
        return "[" + ", ".join(str(x) for x in xs) + "]"

    def face(f):
        return f"⟨{ints(f['S'])}, {f['multF']}, {f['multG']}, {ints(f['mF'])}, {ints(f['mG'])}, {f['mu']}, {ints(f['l'])}⟩"

    def resid(r):
        dirs = "[" + ", ".join(f"⟨{d[0]}, {ints(d[1])}, {d[2]}⟩" for d in r["dirs"]) + "]"
        return f"⟨{r['i']}, {r['n']}, {ints(r['m0'])}, {ints(r['m1'])}, {'true' if r['unique'] else 'false'}, {dirs}⟩"

    def base(b):
        rays = "[" + ", ".join(ints(v) for v in b["rays"]) + "]"
        cones = "[" + ", ".join(ints(c) for c in b["cones"]) + "]"
        faces = ",\n      ".join(face(f) for f in b["faces"])
        res = "[" + ", ".join(resid(r) for r in b["resid"]) + "]"
        return (f"⟨\"{b['name']}\", {rays},\n    {cones},\n    {ints(b['w'])}, {'true' if b['status'] == 'ADMITTED' else 'false'},\n"
                f"    [{faces}],\n    {res}⟩")
    labels = ",\n   ".join("[" + ", ".join("." + ("I0" if x == "none" else x) for x in b["labels"]) + "]" for b in bases)
    return ("/-\nGENERATED by vacua_filter/generators/toric_bases.py -- do not edit by hand.\n"
            "Smooth complete toric threefold bases with, for every stratum, the multiplicities of generic\n"
            "f and g, a witness monomial for each and a lower-bound certificate. The theorems of\n"
            "ToricProofs.lean check all of it again in the kernel.\n-/\n"
            "import VacuaFilter.ToricDefs\n\nnamespace VacuaFilter\n\n"
            "def toricBases : List Base :=\n  [" + ",\n   ".join(base(b) for b in bases) + "]\n\n"
            "def toricLabels : List (List Kod) :=\n  [" + labels + "]\n\nend VacuaFilter\n")


def main(argv):
    results = [analyse(*fam) for fam in families()]
    certified = [r for r in results if r["status"] in ("ADMITTED", "REJECTED")]
    refused = [r for r in results if r["status"] == "REFUSED"]
    for r in results:
        if r["status"] == "REFUSED":
            print(f"REFUSED   {r['name']}: {r['reason']}")
        else:
            extra = "" if r["status"] == "ADMITTED" else (f"  non-minimal on strata {r['non_minimal_strata']}, "
                                                          f"on a curve inside divisors {r['non_minimal_curves_inside_divisors']}")
            extra += "".join(f"  [divisor {x['i']}: {x['n_monomials']} leading monomial(s)]" for x in r["resid"])
            print(f"{r['status']:9s} {r['name']:24s} orders {r['orders_on_divisors']} labels {r['labels']}{extra}")
    n_adm = sum(1 for r in certified if r["status"] == "ADMITTED")
    print(f"{len(results)} bases: {n_adm} admitted, {len(certified) - n_adm} rejected, {len(refused)} refused")
    text_lean = render_lean(certified)
    if "--check" in argv:
        same = OUT_LEAN.exists() and OUT_LEAN.read_text(encoding="utf-8") == text_lean
        print("ToricData.lean:", "up to date" if same else "DIFFERS from the generator")
        return 0 if same else 1
    if "--emit" in argv:
        OUT_JSON.write_text(json.dumps({"n_bases": len(results), "n_admitted": n_adm, "n_rejected": len(certified) - n_adm,
                                        "n_refused": len(refused), "bases": results}, indent=1) + "\n")
        OUT_LEAN.write_text(text_lean, encoding="utf-8")
        print("wrote data/toric_bases.json and lean/VacuaFilter/ToricData.lean")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
