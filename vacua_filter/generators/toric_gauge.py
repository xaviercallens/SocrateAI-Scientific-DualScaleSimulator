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
    python3 vacua_filter/generators/toric_gauge.py --emit-lean | --check-lean     the Lean files of VF-J7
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


# ---------------------------------------------------------------- Lean (VF-J7 in the kernel)
LEAN = VF / "lean" / "VacuaFilter"
MARK = "-- toric_gauge.py: generated imports below\n"
HFLUX_MARK = "-- toric_hflux.py: generated imports below\n"
ALGS = ["su2", "su3", "g2", "so7", "so8", "f4", "e6", "e7", "e8"]
BUNDLES = [f"P1_bundle_over_P2_n{n}" for n in range(21)]


def lean_layout(datafile, base):
    """Names in order, blocks {block: names} and groups {group: blocks}, parsed from a generated Lean data file."""
    import re
    s = (LEAN / datafile).read_text(encoding="utf-8")
    names, blocks, groups = re.findall(r'⟨"([^"]+)"', s), {}, {}
    for d in re.split(r"\n(?=def )", s):
        m = re.match(rf"def ({base}_\d+) : List Base", d)
        if m:
            blocks[m.group(1)] = re.findall(r'⟨"([^"]+)"', d)
        m = re.match(rf"def ({base}_g\d+) :", d)
        if m:
            groups[m.group(1)] = re.findall(rf"\b{base}_\d+\b", d.split(":=", 1)[1])
    return names, blocks, groups


def lean_records():
    """Every fan of the Lean lists, in their order: (rays, cones, orders, admitted)."""
    out = {}
    fams = []
    for name, rays, cones in TB.families():
        b = TB.analyse(name, rays, cones)
        fams.append({"name": name, "rays": [list(v) for v in rays], "cones": [list(c) for c in cones],
                     "orders": b["orders_on_divisors"], "admitted": b["status"] == "ADMITTED"})
    out["toricBases"] = fams
    survey = json.loads(SURVEY.read_text())["fans"]
    resolved = json.loads(RESOLVED.read_text())["fans"]
    def rec(r):
        return {"rays": r["rays"], "cones": r["cones"], "orders": r["orders"], "admitted": r["status"] == "ADMITTED"}
    out["toricSmall"] = [rec(r) for r in survey if r["n_rays"] <= 6]
    out["toricRay7"] = [rec(r) for r in survey if r["n_rays"] == 7 and r["status"] != "REFUSED"]
    out["toricRay8"] = [rec(r) for r in survey if r["n_rays"] == 8 and r["status"] != "REFUSED"]
    out["toricTight"] = [rec(r) for r in resolved if r["n_rays"] == 7]
    out["toricTight8"] = [rec(r) for r in resolved if r["n_rays"] == 8]
    return out


def _gauge_one(r):
    return analyse(r) if r["admitted"] else []


def lit_ints(xs):
    return "[" + ", ".join(str(int(x)) for x in xs) + "]"


def lit_lead(L):
    if L["unique"]:
        dirs = ", ".join(f"⟨{d[0]}, {lit_ints(d[1])}, {d[2]}⟩" for d in L["dirs"])
        return f"⟨{L['n']}, {L['c']}, {lit_ints(L['m0'])}, [], true, [{dirs}]⟩"
    return f"⟨{L['n']}, {L['c']}, {lit_ints(L['m0'])}, {lit_ints(L['m1'])}, false, []⟩"


def lit_fan(divs):
    return "[" + ", ".join(f"⟨{d['i']}, .{d['algebra']}, [{', '.join(lit_lead(L) for L in d['certs'])}]⟩" for d in divs) + "]"


def counts(divs_list, adm):
    c = Counter(d["algebra"] for divs, a in zip(divs_list, adm) if a for d in divs)
    return [c.get(a, 0) for a in ALGS]


GAUGE_DEFS = """/-
Vacua filter, Layer F -- DEFINITIONS for the gauge algebra forced on a toric divisor (VF-J7; frozen with the statements).

A generic Weierstrass model over a toric base; on the toric divisor D_i the orders (a, b) of f, g are the certified ones (`Base.orders`,
VF-J4). The algebra is read from the Kodaira type and, for IV, I0* and IV*, from the leading coefficients (LITERATURE_PINS.md section 7:
Morrison-Taylor 1412.6112v4, Grassi-Morrison 1109.0042v2, Anderson-Taylor 1405.2074v4 section 9). `Base.gaugeRule` is the pinned table,
read for generic coefficients:
  IV: su3 iff the leading coefficient of g (monomials with <m, v_i> = b - 6) is a single monomial whose order <m, v_j> + 6 along every
      curve D_i D_j (j adjacent to i) is even, else su2; IV*: e6 or f4 by the same test;
  I0* (2, 3): so8 iff f2 and g3 are single monomials with 3 ord_j(f2) = 2 ord_j(g3) for every adjacent j, else g2;
  I0* (2, >= 4): so8 iff f2 is a single monomial with every ord_j even, else so7;
  I0* (>= 3, 3): so8 iff g3 is a single monomial with every ord_j divisible by 3, else g2;
  III su2, III* e7, II* e8; I0 and II none.
A `Lead` concerns one leading coefficient, the monomials m with <m, v_j> >= -n for every j and <m, v_i> = c. It carries either two
distinct such monomials (the coefficient is not a single monomial) or one monomial m0 and six one-sided bounds s m_k >= s (m0)_k (it is
the only one): mu s e_k = sum_{j != i} l_j v_j + t v_i with mu > 0, l >= 0, and mu (s (m0)_k - 1) < -n sum l + t c.
NOT proved here ([D] in the pins): that a generic section with two or more monomials is not a square or a cube; the evenness, cube and
proportionality tests on the adjacent curves; that Anderson-Taylor's reading applies beyond P^1-bundles. The table itself is tier L.
-/
import VacuaFilter.ToricInterDefs

namespace VacuaFilter

inductive Alg where
  | none | su2 | su3 | g2 | so7 | so8 | f4 | e6 | e7 | e8
deriving DecidableEq, Repr

structure Lead where
  n : Int
  c : Int
  m0 : List Int
  m1 : List Int
  unique : Bool
  dirs : List Dir
deriving DecidableEq, Repr

structure GDiv where
  i : Nat
  alg : Alg
  leads : List Lead
deriving DecidableEq, Repr

/-- On the slice {<m, v_j> >= -n, <m, v_i> = c}: s m_k >= s (m0)_k. -/
def Base.sliceDirOK (b : Base) (i : Nat) (L : Lead) (d : Dir) (k : Nat) (s : Int) : Bool :=
  let S : Int := d.l.foldl (· + ·) 0
  decide (0 < d.mu) && (d.l.length == b.rays.length) && d.l.all (fun x => decide (0 ≤ x))
    && (d.l.getD i 1 == 0)
    && (vscale d.mu (unitVec k s) == vadd (b.comb d.l) (vscale d.t (b.ray i)))
    && decide (d.mu * (s * comp L.m0 k - 1) < -(L.n * S) + d.t * L.c)

def noDir : Dir := ⟨0, [], 0⟩

/-- The certificate is about the coefficient (n, c) the rule asks for, and it is valid. -/
def Base.leadOK (b : Base) (i : Nat) (n c : Int) (L : Lead) : Bool :=
  (L.n == n) && (L.c == c) && b.inPoly n L.m0 && (dot L.m0 (b.ray i) == c)
    && (if L.unique then
          (L.dirs.length == 6)
            && b.sliceDirOK i L (L.dirs.getD 0 noDir) 0 1 && b.sliceDirOK i L (L.dirs.getD 1 noDir) 0 (-1)
            && b.sliceDirOK i L (L.dirs.getD 2 noDir) 1 1 && b.sliceDirOK i L (L.dirs.getD 3 noDir) 1 (-1)
            && b.sliceDirOK i L (L.dirs.getD 4 noDir) 2 1 && b.sliceDirOK i L (L.dirs.getD 5 noDir) 2 (-1)
        else
          b.inPoly n L.m1 && (dot L.m1 (b.ray i) == c) && (L.m1 != L.m0))

/-- The rays j != i that share a cone with ray i (the curves D_i D_j). -/
def Base.adj (b : Base) (i : Nat) : List Nat :=
  (List.range b.rays.length).filter fun j => (j != i) && b.cones.any fun c => c.contains i && c.contains j

/-- Orders of a monomial of f (n = 4) or g (n = 6) along the curves D_i D_j. -/
def Base.ordsAlong (b : Base) (i : Nat) (n : Int) (m : List Int) : List Int :=
  (b.adj i).map fun j => dot m (b.ray j) + n

def noLead : Lead := ⟨0, 0, [], [], false, []⟩

/-- The algebra on D_i given certificates for the leading coefficients it needs; `none` (the option) if they are missing or invalid. -/
def Base.gaugeRule (b : Base) (i : Nat) (ls : List Lead) : Option Alg :=
  let fa := (b.orders i).1
  let gb := (b.orders i).2
  let L0 := ls.getD 0 noLead
  let L1 := ls.getD 1 noLead
  match kodaira fa gb with
  | .I0 => if ls.isEmpty then some .none else none
  | .II => if ls.isEmpty then some .none else none
  | .III => if ls.isEmpty then some .su2 else none
  | .IIIs => if ls.isEmpty then some .e7 else none
  | .IIs => if ls.isEmpty then some .e8 else none
  | .nonMinimal => none
  | .IV =>
      if ls.length == 1 && b.leadOK i 6 (gb - 6) L0 then
        some (if L0.unique && (b.ordsAlong i 6 L0.m0).all (fun o => o % 2 == 0) then .su3 else .su2)
      else none
  | .IVs =>
      if ls.length == 1 && b.leadOK i 6 (gb - 6) L0 then
        some (if L0.unique && (b.ordsAlong i 6 L0.m0).all (fun o => o % 2 == 0) then .e6 else .f4)
      else none
  | .I0s =>
      if fa = 2 ∧ gb = 3 then
        if ls.length == 2 && b.leadOK i 4 (-2) L0 && b.leadOK i 6 (-3) L1 then
          some (if L0.unique && L1.unique
                  && (List.zipWith (fun p q => 3 * p == 2 * q) (b.ordsAlong i 4 L0.m0) (b.ordsAlong i 6 L1.m0)).all id
                then .so8 else .g2)
        else none
      else if fa = 2 then
        if ls.length == 1 && b.leadOK i 4 (-2) L0 then
          some (if L0.unique && (b.ordsAlong i 4 L0.m0).all (fun o => o % 2 == 0) then .so8 else .so7)
        else none
      else
        if ls.length == 1 && b.leadOK i 6 (-3) L0 then
          some (if L0.unique && (b.ordsAlong i 6 L0.m0).all (fun o => o % 3 == 0) then .so8 else .g2)
        else none

/-- One entry for every divisor whose algebra is not `none`, none for the others; each entry's algebra is the rule's. -/
def Base.gaugeOK (b : Base) (gs : List GDiv) : Bool :=
  gs.all (fun g => decide (g.i < b.rays.length))
    && (List.range b.rays.length).all fun i =>
      match gs.filter (fun g => g.i == i) with
      | [] => b.gaugeRule i [] == some .none
      | [g] => (g.alg != .none) && (b.gaugeRule i g.leads == some g.alg)
      | _ => false

/-- Divisors carrying algebra `a` on the admitted fans of a list. -/
def algCount (a : Alg) (l : List (Base × List GDiv)) : Nat :=
  (l.map fun p => if p.1.admitted then (p.2.filter fun g => g.alg == a).length else 0).sum

def allAlgs : List Alg := [.su2, .su3, .g2, .so7, .so8, .f4, .e6, .e7, .e8]

/-- The counts in the order su2, su3, g2, so7, so8, f4, e6, e7, e8. -/
def algCounts (l : List (Base × List GDiv)) : List Nat := allAlgs.map fun a => algCount a l

def admCount (l : List (Base × List GDiv)) : Nat := (l.filter fun p => p.1.admitted).length

end VacuaFilter
"""


def gauge_lean_files(workers=4):
    recs = lean_records()
    import multiprocessing as mp
    allr = [(k, r) for k in recs for r in recs[k]]
    with mp.Pool(workers) as pool:
        res = pool.map(_gauge_one, [r for _, r in allr], chunksize=16)
    divs = {k: [] for k in recs}
    for (k, _), d in zip(allr, res):
        divs[k].append(d)
    lay = {"toricBases": lean_layout("ToricData.lean", "toricBases"), "toricSmall": lean_layout("ToricSmallData.lean", "toricSmall"),
           "toricTight": lean_layout("ToricTightData.lean", "toricTight"), "toricTight8": lean_layout("ToricTight8Data.lean", "toricTight8"),
           "toricRay7": lean_layout("ToricRay7Data.lean", "toricRay7"), "toricRay8": lean_layout("ToricRay8Data.lean", "toricRay8")}
    for k in recs:
        assert len(lay[k][0]) == len(recs[k]), (k, len(lay[k][0]), len(recs[k]))
    assert lay["toricBases"][0] == [r["name"] for r in recs["toricBases"]]
    adm = {k: [r["admitted"] for r in recs[k]] for k in recs}
    cnt = {k: counts(divs[k], adm[k]) for k in recs}
    survey5 = ["toricSmall", "toricRay7", "toricTight", "toricRay8", "toricTight8"]
    total = [sum(cnt[k][a] for k in survey5) for a in range(len(ALGS))]
    nadm = sum(sum(adm[k]) for k in survey5)
    # cross-check against the Python run of VF-J7 (data/toric_gauge.json): same population, same algebras
    js = json.loads(OUT.read_text())["summary"]
    assert nadm == js["admitted_fans"], (nadm, js["admitted_fans"])
    assert {a: c for a, c in zip(ALGS, total) if c} == js["divisors_by_algebra"], (total, js["divisors_by_algebra"])
    # Morrison-Taylor's printed list
    fam = {r["name"]: (r["admitted"], [d["algebra"] for d in dv]) for r, dv in zip(recs["toricBases"], divs["toricBases"])}
    for n, a in PRINTED_MT.items():
        assert fam[f"P1_bundle_over_P2_n{n}"] == (True, [a]), (n, fam[f"P1_bundle_over_P2_n{n}"])

    files = {"ToricGaugeDefs.lean": GAUGE_DEFS}
    head = """/-
Vacua filter, Layer F -- DATA for the gauge algebras (VF-J7), generated by `generators/toric_gauge.py --emit-lean`; frozen with the
statements. For every fan of the Lean lists, the divisors carrying a forced algebra, each with the certificates of its leading
coefficients (empty for the fans that are not admitted). The bases are the certified ones of VF-J4, VF-J4d, VF-J4e and VF-J4f.
-/
import VacuaFilter.ToricGaugeDefs
import VacuaFilter.ToricData
import VacuaFilter.ToricSmallData
import VacuaFilter.ToricTightData
import VacuaFilter.ToricTight8Data
import VacuaFilter.ToricRay8Data

namespace VacuaFilter

"""
    body = ""
    pos = {k: 0 for k in recs}
    def lits(k, n):
        out = [lit_fan(d) for d in divs[k][pos[k]:pos[k] + n]]
        pos[k] += n
        return "[" + ",\n   ".join(out) + "]"
    for k, core in (("toricBases", False), ("toricSmall", False), ("toricTight", True)):
        src = f"({k}.map BaseT.core)" if core else k
        body += f"def {k}G : List (Base × List GDiv) :=\n  {src}.zip\n  {lits(k, len(recs[k]))}\n\n"
    ngroups = {}
    for k, core in (("toricRay7", False), ("toricRay8", False), ("toricTight8", True)):
        names, blocks, groups = lay[k]
        for bl, nm in blocks.items():
            src = f"({bl}.map BaseT.core)" if core else bl
            body += f"def {bl.replace(k, k + 'G')} : List (Base × List GDiv) :=\n  {src}.zip\n  {lits(k, len(nm))}\n\n"
        for g, bls in groups.items():
            body += f"def {g.replace(k, k + 'G')} : List (Base × List GDiv) :=\n  " + " ++ ".join(b.replace(k, k + "G") for b in bls) + "\n\n"
        body += f"def {k}G : List (Base × List GDiv) :=\n  " + " ++ ".join(g.replace(k, k + "G") for g in groups) + "\n\n"
        ngroups[k] = len(groups)
        assert [n for b in blocks.values() for n in b] == names and [b for g in groups.values() for b in g] == list(blocks)
    assert all(pos[k] == len(recs[k]) for k in recs)
    files["ToricGaugeData.lean"] = head + body + "end VacuaFilter\n"

    def L(xs):
        return "[" + ", ".join(str(x) for x in xs) + "]"
    mt = ", ".join(f'("{r["name"]}", {"true" if r["admitted"] else "false"}, [{", ".join("." + d["algebra"] for d in dv)}])'
                   for r, dv in zip(recs["toricBases"], divs["toricBases"]) if r["name"] in BUNDLES)
    nfam = sum(adm["toricBases"])
    st = f"""/-
Vacua filter, Layer F -- FROZEN STATEMENTS for the gauge algebras forced on the toric divisors (VF-J7).

Status 2026-12-04: written by the session's author. **New statements, not reviewed by the owner** (VF-D12 and VF-D15 cover earlier ones).

What a proof certifies (tier A): for every admitted fan of the lists (the first family, the fans with at most 6 rays, the 7- and 8-ray
fans certified by the first oracle, and those certified by cuts), the algebra recorded on each toric divisor is the one `gaugeRule`
gives from the certified orders and from valid certificates of the leading coefficients, with no divisor omitted; the counts by algebra;
no algebra on a fan with the smooth flag; the algebras of the P^1-bundles over P^2.
What it does NOT certify: the type-to-algebra table and its monodromy conditions (tier L, pinned); the generic-coefficient reading and
the tests on the adjacent curves ([D]); matter, abelian factors, or anything about the resolved fourfold.
-/
import VacuaFilter.ToricGaugeData

namespace VacuaFilter
namespace Stmt

/-- The lists carry the certified bases, in their order. -/
def gauge_lists : Prop :=
  (toricBasesG.map fun p => p.1.name) = toricBases.map (fun b => b.name)
    ∧ (toricSmallG.map fun p => p.1.name) = toricSmall.map (fun b => b.name)
    ∧ (toricTightG.map fun p => p.1.name) = toricTight.map (fun x => x.core.name)
    ∧ (toricRay7G.map fun p => p.1.name) = toricRay7.map (fun b => b.name)
    ∧ (toricRay8G.map fun p => p.1.name) = toricRay8.map (fun b => b.name)
    ∧ (toricTight8G.map fun p => p.1.name) = toricTight8.map (fun x => x.core.name)

/-- On every admitted fan of the first family, the small fans and the 7-ray fans certified by cuts, the recorded algebras are the rule's. -/
def gauge_ok_tables : Prop :=
  (∀ p ∈ toricBasesG, p.1.admitted = true → p.1.gaugeOK p.2 = true)
    ∧ (∀ p ∈ toricSmallG, p.1.admitted = true → p.1.gaugeOK p.2 = true)
    ∧ (∀ p ∈ toricTightG, p.1.admitted = true → p.1.gaugeOK p.2 = true)

/-- The same on the 7-ray fans certified by the first oracle. -/
def gauge_ok_ray7 : Prop := ∀ p ∈ toricRay7G, p.1.admitted = true → p.1.gaugeOK p.2 = true

/-- The same on the 8-ray fans certified by the first oracle. -/
def gauge_ok_ray8 : Prop := ∀ p ∈ toricRay8G, p.1.admitted = true → p.1.gaugeOK p.2 = true

/-- The same on the 8-ray fans certified by cuts. -/
def gauge_ok_tight8 : Prop := ∀ p ∈ toricTight8G, p.1.admitted = true → p.1.gaugeOK p.2 = true

/-- Admitted fans: {nfam} in the first family; {nadm} generated ones (at most 6 rays, 7, 7 by cuts, 8, 8 by cuts). -/
def gauge_admitted : Prop :=
  admCount toricBasesG = {nfam}
    ∧ admCount (toricSmallG ++ toricRay7G ++ toricTightG ++ toricRay8G ++ toricTight8G) = {nadm}

/-- Divisors by algebra (su2, su3, g2, so7, so8, f4, e6, e7, e8) on the admitted generated fans, per list and in all. -/
def gauge_counts : Prop :=
  algCounts toricSmallG = {L(cnt['toricSmall'])}
    ∧ algCounts toricRay7G = {L(cnt['toricRay7'])}
    ∧ algCounts toricTightG = {L(cnt['toricTight'])}
    ∧ algCounts toricRay8G = {L(cnt['toricRay8'])}
    ∧ algCounts toricTight8G = {L(cnt['toricTight8'])}
    ∧ algCounts (toricSmallG ++ toricRay7G ++ toricTightG ++ toricRay8G ++ toricTight8G) = {L(total)}

/-- No algebra on an admitted fan with the smooth flag. -/
def gauge_smooth_none : Prop :=
  (∀ p ∈ toricSmallG ++ toricRay7G ++ toricTightG, p.1.admitted = true → p.1.noForcedCusp = true → p.2 = [])
    ∧ (∀ p ∈ toricRay8G, p.1.admitted = true → p.1.noForcedCusp = true → p.2 = [])
    ∧ (∀ p ∈ toricTight8G, p.1.admitted = true → p.1.noForcedCusp = true → p.2 = [])

/-- P(O + O(n)) over P^2, n = 0..20: admitted or not, and the algebras (Morrison-Taylor 1412.6112v4 section 5.1 prints su2 (4), g2 (5),
so8 (6), f4 (7, 8), e6 (9), e7 (10-12), e8 (18), none for 0-3). -/
def gauge_bundles : Prop :=
  ((toricBasesG.filter fun p => {L(['"' + b + '"' for b in BUNDLES])}.contains p.1.name).map fun p => (p.1.name, p.1.admitted, p.2.map GDiv.alg))
    = [{mt}]

end Stmt
end VacuaFilter
"""
    files["ToricGaugeStatements.lean"] = st

    gnames = {"toricRay7": "7", "toricRay8": "8", "toricTight8": "T8"}
    proofs_imports = ""
    for k, tag in gnames.items():
        names, blocks, groups = lay[k]
        start = 0
        for gi, (g, bls) in enumerate(groups.items()):
            n = sum(len(blocks[b]) for b in bls)
            c = counts(divs[k][start:start + n], adm[k][start:start + n])
            start += n
            gG = g.replace(k, k + "G")
            files[f"ToricGaugeProofs{tag}G{gi}.lean"] = f"""/-
Vacua filter, Layer F -- PROOFS, part {gi} for the gauge algebras on `{k}` (VF-J7). One group per module; it imports only the definitions
and the data, so the modules build in parallel and a change to the statements does not rebuild them. `decide +kernel`; no `sorry`,
no added axiom, no `native_decide`.
-/
import VacuaFilter.ToricGaugeData

namespace VacuaFilter

theorem gauge{tag}_g{gi} :
    (∀ p ∈ {gG}, p.1.admitted = true → p.1.gaugeOK p.2 = true)
    ∧ (∀ p ∈ {gG}, p.1.admitted = true → p.1.noForcedCusp = true → p.2 = [])
    ∧ algCounts {gG} = {L(c)} := by decide +kernel

end VacuaFilter
"""
            proofs_imports += f"import VacuaFilter.ToricGaugeProofs{tag}G{gi}\n"
    def nested(tag, ng, part):
        s = f"gauge{tag}_g0.{part}"
        for i in range(1, ng):
            s = f"⟨{s}, gauge{tag}_g{i}.{part}⟩"
        return s
    asm = ""
    for k, tag in gnames.items():
        ng = ngroups[k]
        cs = ", ".join(f"gauge{tag}_g{i}.2.2" for i in range(ng))
        asm += f"""
theorem gauge_ok_{tag} : ∀ p ∈ {k}G, p.1.admitted = true → p.1.gaugeOK p.2 = true := by
  unfold {k}G
  simp only [List.forall_mem_append]
  exact {nested(tag, ng, 1)}

theorem gauge_smooth_{tag} : ∀ p ∈ {k}G, p.1.admitted = true → p.1.noForcedCusp = true → p.2 = [] := by
  unfold {k}G
  simp only [List.forall_mem_append]
  exact {nested(tag, ng, '2.1')}

theorem gauge_counts_{tag} : algCounts {k}G = {L(cnt[k])} := by
  unfold {k}G
  simp only [algCounts_append, {cs}] <;> decide
"""
    pr = f"""/-
Vacua filter, Layer F -- PROOFS of the frozen statements for the gauge algebras (VF-J7). The 7-ray, 8-ray and 8-ray-by-cuts statements
are assembled from the group theorems (`ToricGaugeProofs{{7,8,T8}}G*`); the rest is kernel evaluation (`decide +kernel`). No `sorry`,
no added axiom, no `native_decide`.
-/
import VacuaFilter.ToricGaugeStatements
{proofs_imports}
namespace VacuaFilter

theorem algCount_append (a : Alg) (l m : List (Base × List GDiv)) : algCount a (l ++ m) = algCount a l + algCount a m := by
  simp only [algCount, List.map_append, List.sum_append]

theorem algCounts_append (l m : List (Base × List GDiv)) :
    algCounts (l ++ m) = List.zipWith (· + ·) (algCounts l) (algCounts m) := by
  simp only [algCounts, allAlgs, List.map, List.zipWith, algCount_append]

theorem admCount_append (l m : List (Base × List GDiv)) : admCount (l ++ m) = admCount l + admCount m := by
  simp only [admCount, List.filter_append, List.length_append]
{asm}
theorem gauge_counts_small : algCounts toricSmallG = {L(cnt['toricSmall'])} := by decide +kernel

theorem gauge_counts_tight : algCounts toricTightG = {L(cnt['toricTight'])} := by decide +kernel

theorem gauge_lists : Stmt.gauge_lists := by
  unfold Stmt.gauge_lists; decide +kernel

theorem gauge_ok_tables : Stmt.gauge_ok_tables := by
  unfold Stmt.gauge_ok_tables; decide +kernel

theorem gauge_ok_ray7 : Stmt.gauge_ok_ray7 := gauge_ok_7

theorem gauge_ok_ray8 : Stmt.gauge_ok_ray8 := gauge_ok_8

theorem gauge_ok_tight8 : Stmt.gauge_ok_tight8 := gauge_ok_T8

theorem gauge_admitted : Stmt.gauge_admitted := by
  unfold Stmt.gauge_admitted; decide +kernel

theorem gauge_counts : Stmt.gauge_counts := by
  unfold Stmt.gauge_counts
  refine ⟨gauge_counts_small, gauge_counts_7, gauge_counts_tight, gauge_counts_8, gauge_counts_T8, ?_⟩
  simp only [algCounts_append, gauge_counts_small, gauge_counts_7, gauge_counts_tight, gauge_counts_8, gauge_counts_T8] <;> decide

theorem gauge_smooth_none : Stmt.gauge_smooth_none := by
  unfold Stmt.gauge_smooth_none
  refine ⟨?_, gauge_smooth_8, gauge_smooth_T8⟩
  simp only [List.forall_mem_append]
  exact ⟨⟨by decide +kernel, gauge_smooth_7⟩, by decide +kernel⟩

theorem gauge_bundles : Stmt.gauge_bundles := by
  unfold Stmt.gauge_bundles; decide +kernel

end VacuaFilter
"""
    files["ToricGaugeProofs.lean"] = pr
    summary = {"counts": cnt, "total": total, "admitted_generated": nadm, "admitted_first_family": nfam, "groups": ngroups}
    return files, summary


def gauge_lean_main(argv):
    files, summary = gauge_lean_files()
    print(json.dumps(summary))
    top = VF / "lean" / "VacuaFilter.lean"
    text = top.read_text(encoding="utf-8")
    head, rest = text.split(HFLUX_MARK)
    base = head.split(MARK)[0]
    order = ["ToricGaugeDefs.lean", "ToricGaugeData.lean", "ToricGaugeStatements.lean"] + \
        [f"ToricGaugeProofs{t}G{i}.lean" for t, k in (("7", "toricRay7"), ("8", "toricRay8"), ("T8", "toricTight8"))
         for i in range(summary["groups"][k])] + ["ToricGaugeProofs.lean"]
    assert sorted(order) == sorted(files)
    new_top = base + MARK + "".join(f"import VacuaFilter.{m[:-5]}\n" for m in order) + HFLUX_MARK + rest
    stale = sorted(p.name for p in LEAN.glob("ToricGauge*.lean") if p.name not in files)
    if "--check-lean" in argv:
        bad = [k for k, v in files.items() if not (LEAN / k).exists() or (LEAN / k).read_text(encoding="utf-8") != v]
        bad += ["VacuaFilter.lean"] if text != new_top else []
        bad += [f"stale {s}" for s in stale]
        print("ToricGauge files:", "up to date" if not bad else f"DIFFER: {bad}")
        return 0 if not bad else 1
    for k, v in files.items():
        (LEAN / k).write_text(v, encoding="utf-8")
    top.write_text(new_top, encoding="utf-8")
    print("wrote", len(files), "files", "; stale (not removed):" if stale else "", stale or "")
    return 0


def main(argv):
    if "--selftest" in argv:
        return selftest()
    if "--emit-lean" in argv or "--check-lean" in argv:
        return gauge_lean_main(argv)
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
