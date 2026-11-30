"""VF-J4e -- a sharper lower-bound certificate, for the fans the first oracle refused.
FORMAL LAYER ONLY; tier B (computed, each certificate re-checked by an independent exact verifier).

Why the first oracle refuses. The verdict itself never needs a certificate: the exact multiplicities
are minima over an enumerated list of lattice points. A certificate is the enumeration-free proof of the
lower bound, the form a Lean check can repeat without enumerating. The first oracle's proof is ONE linear
combination of the inequalities <m, v_j> >= -n, rounded up; on curves and points it can fall short of the
true minimum by one or two (the divisors meeting there already force more than any one combination sees).

The sharper certificate (integer arithmetic only): Chvatal-Gomory cuts.
  * Constraints, in order: u_j = v_j with b_j = -n (the monomial polytope), then cuts u_k = t_k, b_k.
  * A CUT is (t, b, mu, l): integers mu > 0, l >= 0, one l_j per constraint before it, with
        sum_j l_j u_j = mu * t     and     mu * (b - 1) < sum_j l_j b_j.
    For an integer point m, <m, t> is an integer and mu <m, t> >= sum_j l_j b_j > mu (b - 1), so <m, t> >= b.
  * A stratum S is certified by one more step of the same kind with t = v_S and b = (witness
    multiplicity) - n |S|, against all constraints. If it does not hold, the fan is still REFUSED.
The first oracle's certificate is the special case with no cut.

Cuts are found by exact vertex enumeration of the current polytope: for a direction t whose minimum over the
polytope is not an integer, the cut is the rounded-up minimum, with multipliers read off the optimal vertex.
Directions tried, in rounds until nothing changes: the rays, the strata, all primitive vectors in [-K, K]^3.
K is raised 2, 3, 4 only while a gap remains.

    python3 vacua_filter/generators/toric_tight.py --refused [--workers 4] [--emit]   the refused fans of the survey
    python3 vacua_filter/generators/toric_tight.py --consistency N                     first N fans the first oracle certified: same verdicts
    python3 vacua_filter/generators/toric_tight.py --emit-lean / --check-lean        the 7-ray fans, as Lean data (--emit-lean8 / --check-lean8: the 8-ray ones)
    python3 vacua_filter/generators/toric_tight.py --selftest                          corrupted certificates must fail the verifier
"""
import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"

import itertools         # noqa: E402
import json              # noqa: E402
import multiprocessing   # noqa: E402
import pathlib           # noqa: E402
import sys               # noqa: E402
from fractions import Fraction   # noqa: E402
from math import ceil, gcd, lcm  # noqa: E402

VF = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(VF))
from generators import toric_bases as TB            # noqa: E402

SURVEY = VF / "data" / "toric_survey_rays_le_8.json"
OUT_JSON = VF / "data" / "toric_survey_refused_resolved.json"
POOLS = (2, 3, 4)
GROUP = 7          # chunks per proof module of the 8-ray Lean data (7 chunks of 12 fans = 84 fans)


def prim(u):
    g = gcd(gcd(abs(u[0]), abs(u[1])), abs(u[2]))
    return tuple(x // g for x in u)


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


class Poly:
    """{x : <x, u_j> >= b_j} with its vertices kept exactly; constraints are only appended."""

    def __init__(self, rays, n):
        self.cons = [(tuple(v), -n) for v in rays]
        self.verts = {}
        for trip in itertools.combinations(range(len(rays)), 3):
            rows = [self.cons[j][0] for j in trip]
            cols = [tuple(r[k] for r in rows) for k in range(3)]
            x = TB.solve3(cols[0], cols[1], cols[2], tuple(self.cons[j][1] for j in trip))
            if x is not None and all(TB.dot(x, u) >= b for u, b in self.cons):
                self.verts[x] = frozenset(j for j, (u, b) in enumerate(self.cons) if TB.dot(x, u) == b)

    def lp(self, t):
        return min(((TB.dot(x, t), x) for x in self.verts), key=lambda p: p[0])

    def multipliers(self, t, x):
        """lam >= 0 on at most three independent constraints tight at the vertex x, with sum lam_j u_j = t."""
        for trip in itertools.combinations(sorted(self.verts[x]), 3):
            lam = TB.solve3(*(self.cons[j][0] for j in trip), t)
            if lam is not None and all(z >= 0 for z in lam):
                return [(j, z) for j, z in zip(trip, lam) if z != 0]
        raise RuntimeError("no multipliers")

    def certificate(self, t, x):
        """(mu, l) with mu > 0, l >= 0 integers, sum l_j u_j = mu t, and sum l_j b_j = mu <x, t>."""
        mult = self.multipliers(t, x)
        mu = lcm(*[z.denominator for _, z in mult])
        l = [0] * len(self.cons)
        for j, z in mult:
            l[j] = int(z * mu)
        return mu, l

    def cut(self, t, b):
        k = len(self.cons)
        self.cons.append((t, b))
        out = [x for x in self.verts if TB.dot(x, t) < b]
        for x in self.verts:
            if TB.dot(x, t) == b:
                self.verts[x] = self.verts[x] | {k}
        new = {}
        for xo in out:
            do, To = TB.dot(xo, t), self.verts[xo]
            for xi, Ti in self.verts.items():
                di = TB.dot(xi, t)
                if di <= b:
                    continue
                common = To & Ti
                if len(common) < 2 or not any(cross(self.cons[p][0], self.cons[q][0]) != (0, 0, 0)
                                              for p, q in itertools.combinations(common, 2)):
                    continue
                s = Fraction(b - do) / (di - do)
                y = tuple(xo[a] + s * (xi[a] - xo[a]) for a in range(3))
                new[y] = (new.get(y, frozenset()) | common) | {k}
        for xo in out:
            del self.verts[xo]
        self.verts.update(new)


def certify(rays, strata, targets, n, K):
    """Cuts, then one certificate per stratum; (cuts, certs) or None if some stratum stays open."""
    vS = {S: tuple(sum(rays[i][k] for i in S) for k in range(3)) for S in strata}
    pool = [tuple(v) for v in rays] + list(vS.values())
    pool += [u for u in itertools.product(range(-K, K + 1), repeat=3) if u != (0, 0, 0) and prim(u) == u]
    pool = list(dict.fromkeys(pool))
    P, cuts, changed = Poly(rays, n), [], True
    while changed:
        changed = False
        for t in pool:
            val, x = P.lp(t)
            if val.denominator != 1:
                mu, l = P.certificate(t, x)
                b = ceil(val)
                cuts.append({"t": list(t), "b": b, "mu": mu, "l": l})
                P.cut(t, b)
                changed = True
    certs = {}
    for S in strata:
        val, x = P.lp(vS[S])
        if ceil(val) != targets[S]:
            return None
        mu, l = P.certificate(vS[S], x)
        certs[S] = {"mu": mu, "l": l}
    return cuts, certs


def verify_n(rays, n, cuts, certs, targets):
    """Exact re-check of every inequality of one family (n = 4 for f, 6 for g); independent of Poly."""
    nr = len(rays)
    U, B = [tuple(v) for v in rays], [-n] * nr

    def comb(l):
        return tuple(sum(l[j] * U[j][k] for j in range(len(U))) for k in range(3))
    for c in cuts:
        mu, l = c["mu"], c["l"]
        if not (mu > 0 and len(l) == len(U) and all(x >= 0 for x in l) and len(c["t"]) == 3):
            return False
        if comb(l) != tuple(mu * x for x in c["t"]) or not mu * (c["b"] - 1) < sum(x * y for x, y in zip(l, B)):
            return False
        U.append(tuple(c["t"]))
        B.append(c["b"])
    for S, c in certs.items():
        mu, l = c["mu"], c["l"]
        vS = tuple(sum(rays[i][k] for i in S) for k in range(3))
        if not (mu > 0 and len(l) == len(U) and all(x >= 0 for x in l)):
            return False
        if comb(l) != tuple(mu * x for x in vS) or not mu * (targets[S] - 1) < sum(x * y for x, y in zip(l, B)):
            return False
    return True


def analyse(rays, cones):
    cones = sorted(tuple(sorted(c)) for c in cones)
    w = TB.fan_certificate(rays, cones)
    if w is None:
        return {"status": "REFUSED", "reason": "no fan certificate"}
    pts = {4: TB.lattice_points(rays, 4), 6: TB.lattice_points(rays, 6)}
    strata = [(i,) for i in range(len(rays))] + TB.walls_of(cones) + cones
    faces = [{"S": list(S)} for S in strata]
    proofs, pool_K = {}, 0
    for n, key in ((4, "F"), (6, "G")):
        targets = {}
        for S, f in zip(strata, faces):
            mult = lambda m: sum(TB.dot(m, rays[i]) + n for i in S)       # noqa: E731
            up = min(mult(m) for m in pts[n])
            f["mult" + key], f["m" + key] = up, list(min(m for m in pts[n] if mult(m) == up))
            targets[S] = up - n * len(S)
        for K in POOLS:
            got = certify(rays, strata, targets, n, K)
            if got is not None:
                break
        if got is None:
            return {"status": "REFUSED", "reason": f"certificate gap: no proof of a lower bound for f/g (n = {n}) with cuts up to K = {POOLS[-1]}"}
        cuts, certs = got
        assert verify_n(rays, n, cuts, certs, targets), "verifier rejects a certificate the generator produced"
        proofs[key] = {"cuts": cuts, "certs": {S: certs[S] for S in strata}, "targets": targets}
        pool_K = max(pool_K, K)
    for S, f in zip(strata, faces):
        f["non_minimal"] = (f["multF"] >= 8 and f["multG"] >= 12) if len(S) == 3 else (f["multF"] >= 4 and f["multG"] >= 6)
    bad = [f["S"] for f in faces if f["non_minimal"]]
    labels = [TB.kodaira(f["multF"], f["multG"]) for f in faces[:len(rays)]]
    resid = []
    for i, f in enumerate(faces[:len(rays)]):
        a, b = f["multF"], f["multG"]
        n = 6 if (a >= 4 and b == 5) else (4 if (a == 3 and b >= 6) else None)
        if n is None:
            continue
        r = TB.residual(rays, i, n, pts)
        if r is None:
            return {"status": "REFUSED", "reason": f"certificate gap: uniqueness of the leading monomial on divisor {i}"}
        resid.append(r)
    bad_resid = [r["i"] for r in resid if not r["unique"]]
    return {"status": "ADMITTED" if not (bad or bad_resid) else "REJECTED", "labels": labels,
            "orders": [[f["multF"], f["multG"]] for f in faces[:len(rays)]], "faces": faces, "w": list(w), "resid": resid,
            "non_minimal_strata": bad, "non_minimal_curves_inside_divisors": bad_resid, "proofs": proofs, "pool_K": pool_K,
            "smooth": all(not (f["multF"] >= 1 and f["multG"] >= 2) for f in faces)}


def one(rec):
    try:
        os.nice(10)
    except OSError:
        pass
    rays, cones = [tuple(v) for v in rec["rays"]], [tuple(c) for c in rec["cones"]]
    b = analyse(rays, cones)
    out = {"rays": rec["rays"], "cones": rec["cones"], "n_rays": len(rays), "status": b["status"]}
    if b["status"] == "REFUSED":
        out["reason"] = b["reason"]
    else:
        out.update({"labels": b["labels"], "orders": b["orders"], "non_minimal_strata": len(b["non_minimal_strata"]),
                    "non_minimal_curves_inside_divisors": len(b["non_minimal_curves_inside_divisors"]),
                    "cuts": [len(b["proofs"]["F"]["cuts"]), len(b["proofs"]["G"]["cuts"])], "pool_K": b["pool_K"],
                    "smooth": b["smooth"]})
    return out


def run(recs, workers):
    if workers == 1:
        return [one(r) for r in recs]
    with multiprocessing.Pool(workers) as pool:
        return pool.map(one, recs, chunksize=4)


def summarise(recs):
    out = {}
    for nr in sorted({r["n_rays"] for r in recs}):
        R = [r for r in recs if r["n_rays"] == nr]
        ok = [r for r in R if r["status"] != "REFUSED"]
        adm = [r for r in ok if r["status"] == "ADMITTED"]
        types = {}
        for r in adm:
            for lab in r["labels"]:
                if lab != "none":
                    types[lab] = types.get(lab, 0) + 1
        out[str(nr)] = {"refused_by_the_first_oracle": len(R), "resolved": len(ok), "still_refused": len(R) - len(ok),
                        "refusal_reasons": sorted({r["reason"][:70] for r in R if r["status"] == "REFUSED"}),
                        "admitted": len(adm), "rejected": len(ok) - len(adm),
                        "admitted_with_a_forced_singular_fibre": sum(1 for r in adm if any(x != "none" for x in r["labels"])),
                        "smooth_flag_among_admitted": sum(1 for r in adm if r["smooth"]),
                        "divisors_by_type_among_admitted": dict(sorted(types.items())),
                        "pool_K_used": {str(K): sum(1 for r in ok if r["pool_K"] == K) for K in POOLS},
                        "max_cuts": max((max(r["cuts"]) for r in ok), default=0)}
    return out


def selftest():
    """Every kind of corruption of a certificate must make the verifier fail (and the clean one pass)."""
    import copy
    survey = json.loads(SURVEY.read_text())["fans"]
    r = next(x for x in survey if x["status"] == "REFUSED")
    rays, cones = [tuple(v) for v in r["rays"]], sorted(tuple(c) for c in r["cones"])
    n = 4
    pts = TB.lattice_points(rays, n)
    strata = [(i,) for i in range(len(rays))] + TB.walls_of(cones) + cones
    targets = {S: min(sum(TB.dot(m, rays[i]) + n for i in S) for m in pts) - n * len(S) for S in strata}
    cuts, certs = certify(rays, strata, targets, n, 2)
    assert cuts, "the sample fan needs at least one cut (it was refused by the first oracle)"
    ok = verify_n(rays, n, cuts, certs, targets)
    muts = {}
    c1 = copy.deepcopy(cuts)
    c1[0]["b"] += 1
    muts["a cut one too strong"] = (c1, certs, targets)
    c2 = copy.deepcopy(cuts)
    c2[0]["mu"] += 1
    muts["a cut with the wrong multiplier mu"] = (c2, certs, targets)
    c3 = copy.deepcopy(cuts)
    c3[0]["l"][0] += 1
    muts["a cut with a changed combination"] = (c3, certs, targets)
    c4 = copy.deepcopy(cuts)
    c4[0]["l"][0] = -1
    muts["a cut with a negative multiplier"] = (c4, certs, targets)
    S0 = strata[-1]
    t5 = dict(targets)
    t5[S0] += 1
    muts["a stratum bound one too strong"] = (cuts, certs, t5)
    k6 = copy.deepcopy(certs)
    k6[S0]["l"][0] += 1
    muts["a stratum combination changed"] = (cuts, k6, targets)
    k7 = copy.deepcopy(certs)
    k7[S0]["l"] = k7[S0]["l"][:-1]
    muts["a stratum certificate of the wrong length"] = (cuts, k7, targets)
    res = {name: verify_n(rays, n, *args) for name, args in muts.items()}
    for name, v in res.items():
        print(("PASS" if v is False else "FAIL"), "CONTROL", name, "-> rejected" if v is False else "-> ACCEPTED")
    print("clean certificate accepted:", ok, "| cuts in the sample:", len(cuts))
    return 0 if ok and all(v is False for v in res.values()) else 1


OUT_LEAN = VF / "lean" / "VacuaFilter" / "ToricTightData.lean"
OUT_LEAN8 = VF / "lean" / "VacuaFilter" / "ToricTight8Data.lean"


def render_lean(rows, name="toricTight", chunk=None, blurb="The fans with 7 rays that the first oracle refused", proofs="ToricTightProofs.lean"):
    """rows: (rays, cones, analysis) for the fans to certify in Lean."""
    def ints(xs):
        return "[" + ", ".join(str(x) for x in xs) + "]"

    def face(f):
        return f"⟨{ints(f['S'])}, {f['multF']}, {f['multG']}, {ints(f['mF'])}, {ints(f['mG'])}, 0, []⟩"

    def resid(r):
        dirs = "[" + ", ".join(f"⟨{d[0]}, {ints(d[1])}, {d[2]}⟩" for d in r["dirs"]) + "]"
        return f"⟨{r['i']}, {r['n']}, {ints(r['m0'])}, {ints(r['m1'])}, {'true' if r['unique'] else 'false'}, {dirs}⟩"

    def cut(c):
        return f"⟨{ints(c['t'])}, {c['b']}, {c['mu']}, {ints(c['l'])}⟩"

    def low(b, key):
        return "[" + ", ".join(f"⟨{b['proofs'][key]['certs'][tuple(f['S'])]['mu']}, {ints(b['proofs'][key]['certs'][tuple(f['S'])]['l'])}⟩"
                               for f in b["faces"]) + "]"

    def base(i, rays, cones, b):
        core = (f"⟨\"tight_{i}\", [{', '.join(ints(v) for v in rays)}],\n    [{', '.join(ints(c) for c in sorted(tuple(sorted(c)) for c in cones))}],\n"
                f"    {ints(b['w'])}, {'true' if b['status'] == 'ADMITTED' else 'false'},\n"
                f"    [{(',' + chr(10) + '      ').join(face(f) for f in b['faces'])}],\n"
                f"    [{', '.join(resid(r) for r in b['resid'])}]⟩")
        return (f"⟨{core},\n   [{', '.join(cut(c) for c in b['proofs']['F']['cuts'])}],\n   [{', '.join(cut(c) for c in b['proofs']['G']['cuts'])}],\n"
                f"   {low(b, 'F')},\n   {low(b, 'G')}⟩")
    head = ("/-\nGENERATED by vacua_filter/generators/toric_tight.py -- do not edit by hand.\n"
            f"{blurb}, each with its witness monomials, its cuts and one\n"
            f"lower-bound step per stratum. {proofs} checks them again in the kernel.\n-/\n"
            "import VacuaFilter.ToricTightDefs\n\nnamespace VacuaFilter\n\n")
    items = [base(i, *row) for i, row in enumerate(rows)]
    if chunk is None:
        return head + f"def {name} : List BaseT :=\n  [" + ",\n   ".join(items) + "]\n\nend VacuaFilter\n"
    parts = [items[k:k + chunk] for k in range(0, len(items), chunk)]
    body = "".join(f"def {name}_{j} : List BaseT :=\n  [" + ",\n   ".join(part) + "]\n\n" for j, part in enumerate(parts))
    groups = [list(range(k, min(k + GROUP, len(parts)))) for k in range(0, len(parts), GROUP)]
    body += "".join(f"def {name}_g{g} : List BaseT :=\n  " + " ++ ".join(f"{name}_{j}" for j in js) + "\n\n" for g, js in enumerate(groups))
    return (head + body + f"def {name} : List BaseT :=\n  " + " ++ ".join(f"{name}_g{g}" for g in range(len(groups)))
            + "\n\nend VacuaFilter\n")


def _row(r):
    try:
        os.nice(10)
    except OSError:
        pass
    rays, cones = [tuple(v) for v in r["rays"]], [tuple(c) for c in r["cones"]]
    return (rays, cones, analyse(rays, cones))


def lean_rows(survey, n_rays=7, workers=1):
    sel = [r for r in survey if r["status"] == "REFUSED" and r["n_rays"] == n_rays]
    if workers == 1:
        return [_row(r) for r in sel]
    with multiprocessing.Pool(workers) as pool:
        return pool.map(_row, sel, chunksize=4)


def main(argv):
    survey = json.loads(SURVEY.read_text())["fans"]
    workers = int(argv[argv.index("--workers") + 1]) if "--workers" in argv else 1
    for flag, n_rays, path, name, chunk, blurb in (
            ("lean", 7, OUT_LEAN, "toricTight", None, "The fans with 7 rays that the first oracle refused"),
            ("lean8", 8, OUT_LEAN8, "toricTight8", 12, "The fans with 8 rays that the first oracle refused")):
        if f"--emit-{flag}" in argv or f"--check-{flag}" in argv:
            text = render_lean(lean_rows(survey, n_rays, workers), name, chunk, blurb,
                               "ToricTight8Proofs.lean" if n_rays == 8 else "ToricTightProofs.lean")
            if f"--check-{flag}" in argv:
                same = path.exists() and path.read_text(encoding="utf-8") == text
                print(path.name + ":", "up to date" if same else "DIFFERS from the generator")
                return 0 if same else 1
            path.write_text(text, encoding="utf-8")
            print("wrote", path.relative_to(VF.parent), f"({len(text) // 1024} kB)")
            return 0
    workers = int(argv[argv.index("--workers") + 1]) if "--workers" in argv else 1
    assert 1 <= workers <= 4
    if "--selftest" in argv:
        return selftest()
    if "--consistency" in argv:
        n = int(argv[argv.index("--consistency") + 1])
        ok = [r for r in survey if r["status"] != "REFUSED"][:n]
        res = run(ok, workers)
        same = sum(1 for r, o in zip(ok, res) if o["status"] == r["status"] and o["orders"] == r["orders"] and o["labels"] == r["labels"])
        print(f"consistency with the first oracle on {len(ok)} fans it certified: {same} identical (status, orders, labels)")
        return 0 if same == len(ok) else 1
    refused = [r for r in survey if r["status"] == "REFUSED"]
    recs = run(refused, workers)
    summary = summarise(recs)
    print(json.dumps(summary, indent=1))
    if "--emit" in argv:
        OUT_JSON.write_text(json.dumps({"summary": summary, "fans": recs}) + "\n")
        print("wrote", OUT_JSON.relative_to(VF.parent))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
