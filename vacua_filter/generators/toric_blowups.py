"""VF-J4c -- a generator that produces toric threefold bases by itself: closure of a seed list under
toric blow-ups of points and curves, up to lattice isomorphism. FORMAL LAYER ONLY.

  * seeds: projective bundles (P^3; P^1-bundles over P^2; P^2-bundles over P^1; P^1-bundles over
    P^1 x P^1 and over F_1), with small twists;
  * blow-up of a point (a cone (a, b, c)): new ray v_a + v_b + v_c, the cone replaced by three;
    blow-up of a curve (a wall (a, b)): new ray v_a + v_b, each of the two cones replaced by two.
    Both keep the fan smooth and complete;
  * isomorphism: a canonical form is the smallest image of the fan under the integer changes of
    basis that send an ordered cone to the standard basis. Two fans are isomorphic iff they have the
    same canonical form;
  * FANO test: for every cone, with u the dual vector equal to 1 on its three rays, every other ray v
    has <u, v> <= 0. (Then the cones are the facets of the polytope spanned by the rays, each facet
    at lattice distance 1: the polytope is reflexive.)

Benchmark (tier L, LITERATURE_PINS.md section 5): the 18 smooth toric Fano threefolds of
Klemm-Lian-Roan-Yau, Tab. 6.1, with their Picard number, c1^3 and the Euler number of the
Weierstrass fourfold. The list is used ONLY to compare, never to generate.

    python3 vacua_filter/generators/toric_blowups.py [--max-rays 8] [--emit]
    python3 vacua_filter/generators/toric_blowups.py --check
"""
import itertools
import json
import pathlib
import sys

VF = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(VF))
from generators import toric_bases as TB            # noqa: E402
from generators import toric_intersections as TI    # noqa: E402

OUT_JSON = VF / "data" / "toric_fano.json"
OUT_LEAN = VF / "lean" / "VacuaFilter" / "ToricFanoData.lean"

# Klemm-Lian-Roan-Yau, hep-th/9701023, Tab. 6.1: (h11 of the base, c1^3, chi of the X6 fibration)
KLRY = sorted([(1, 64, 23328), (2, 54, 19728), (2, 56, 20448), (2, 62, 22608), (2, 54, 19728),
               (3, 48, 17568), (3, 52, 19008), (3, 44, 16128), (3, 48, 17568), (3, 50, 18288), (3, 50, 18288), (3, 46, 16848),
               (4, 42, 15408), (4, 44, 16128), (4, 40, 14688), (4, 46, 16848), (5, 36, 13248), (5, 36, 13248)])


def seeds():
    out = [("P3", [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1)], list(itertools.combinations(range(4), 3)))]
    for n in range(0, 4):
        out.append((f"P1/P2[{n}]", [(1, 0, 0), (0, 1, 0), (-1, -1, n), (0, 0, 1), (0, 0, -1)],
                    [(i, j, k) for i, j in itertools.combinations(range(3), 2) for k in (3, 4)]))
    for a, b in ((0, 1), (1, 1), (0, 2), (1, 2)):
        out.append((f"P2/P1[{a},{b}]", [(1, 0, 0), (0, 1, 0), (-1, -1, 0), (0, 0, 1), (a, b, -1)],
                    [(i, j, k) for i, j in itertools.combinations(range(3), 2) for k in (3, 4)]))
    for name, surf in (("P1xP1", [(1, 0), (0, 1), (-1, 0), (0, -1)]), ("F1", [(1, 0), (0, 1), (-1, 1), (0, -1)])):
        for a, b in itertools.product(range(-1, 3), repeat=2):
            rays = [(surf[0][0], surf[0][1], 0), (surf[1][0], surf[1][1], 0), (surf[2][0], surf[2][1], a), (surf[3][0], surf[3][1], b),
                    (0, 0, 1), (0, 0, -1)]
            out.append((f"P1/{name}[{a},{b}]", rays, [tuple(sorted((i, (i + 1) % 4, k))) for i in range(4) for k in (4, 5)]))
    return out


def canonical(rays, cones):
    best = None
    for c in cones:
        for order in itertools.permutations(c):
            a, b, cc = (rays[i] for i in order)
            d = TB.det3(a, b, cc)
            # rows of the inverse of the matrix with columns a, b, cc (integral since d = +-1)
            r0 = tuple(x * d for x in TI.cross(b, cc))
            r1 = tuple(x * d for x in TI.cross(cc, a))
            r2 = tuple(x * d for x in TI.cross(a, b))
            img = [(TB.dot(r0, v), TB.dot(r1, v), TB.dot(r2, v)) for v in rays]
            perm = sorted(range(len(rays)), key=lambda i: img[i])
            pos = {old: new for new, old in enumerate(perm)}
            key = (tuple(img[i] for i in perm), tuple(sorted(tuple(sorted(pos[i] for i in cn)) for cn in cones)))
            if best is None or key < best:
                best = key
    return best


def blow_ups(rays, cones):
    n = len(rays)
    for c in cones:                                              # a point
        v = tuple(sum(rays[i][k] for i in c) for k in range(3))
        a, b, cc = c
        yield rays + [v], [x for x in cones if x != c] + [tuple(sorted(t)) for t in ((n, b, cc), (a, n, cc), (a, b, n))]
    for w in TB.walls_of(cones):                                 # a curve
        v = tuple(rays[w[0]][k] + rays[w[1]][k] for k in range(3))
        new = []
        for x in cones:
            if set(w) <= set(x):
                t = next(i for i in x if i not in w)
                new += [tuple(sorted((n, w[1], t))), tuple(sorted((w[0], n, t)))]
            else:
                new.append(x)
        yield rays + [v], new


def is_fano(rays, cones, weak=False):
    for c in cones:
        a, b, cc = (rays[i] for i in c)
        d = TB.det3(a, b, cc)
        u = tuple((TI.cross(b, cc)[k] + TI.cross(cc, a)[k] + TI.cross(a, b)[k]) * d for k in range(3))
        for i, v in enumerate(rays):
            if i not in c and TB.dot(u, v) > (1 if weak else 0):
                return False
    return True


def closure(max_rays):
    seen, frontier = {}, []
    for name, rays, cones in seeds():
        cones = sorted(tuple(sorted(c)) for c in cones)
        if TB.fan_certificate(rays, cones) is None:
            continue
        key = canonical(rays, cones)
        if key not in seen:
            seen[key] = name
            frontier.append((key, name))
    while frontier:
        nxt = []
        for key, name in frontier:
            rays, cones = [tuple(v) for v in key[0]], [tuple(c) for c in key[1]]
            if len(rays) >= max_rays:
                continue
            for r2, c2 in blow_ups(rays, cones):
                c2 = sorted(tuple(sorted(c)) for c in c2)
                k2 = canonical(r2, c2)
                if k2 not in seen:
                    seen[k2] = name + "+"
                    nxt.append((k2, seen[k2]))
        frontier = nxt
    return seen


def render_lean(rows):
    def ints(xs):
        return "[" + ", ".join(str(x) for x in xs) + "]"

    def face(f):
        return f"⟨{ints(f['S'])}, {f['multF']}, {f['multG']}, {ints(f['mF'])}, {ints(f['mG'])}, {f['mu']}, {ints(f['l'])}⟩"

    def resid(r):
        dirs = "[" + ", ".join(f"⟨{d[0]}, {ints(d[1])}, {d[2]}⟩" for d in r["dirs"]) + "]"
        return f"⟨{r['i']}, {r['n']}, {ints(r['m0'])}, {ints(r['m1'])}, {'true' if r['unique'] else 'false'}, {dirs}⟩"

    def base(i, b):
        rays = "[" + ", ".join(ints(v) for v in b["rays"]) + "]"
        cones = "[" + ", ".join(ints(c) for c in b["cones"]) + "]"
        faces = ",\n      ".join(face(f) for f in b["faces"])
        res = "[" + ", ".join(resid(r) for r in b["resid"]) + "]"
        return (f"⟨\"fano_{i}\", {rays},\n    {cones},\n    {ints(b['w'])}, {'true' if b['status'] == 'ADMITTED' else 'false'},\n"
                f"    [{faces}],\n    {res}⟩")

    def inter(r):
        k = "[" + ", ".join("[" + ", ".join(ints(row) for row in m) + "]" for m in r["kappa"]) + "]"
        return f"⟨{k},\n    {r['c1_cubed']}, {'true' if r['smooth'] else 'false'}⟩"
    return ("/-\nGENERATED by vacua_filter/generators/toric_blowups.py -- do not edit by hand.\n"
            "The Fano threefolds found by the blow-up generator, in the order (Picard number, c1^3, rays),\n"
            "each with its certificates and its intersection numbers. ToricFanoProofs.lean checks them\n"
            "again in the kernel.\n-/\n"
            "import VacuaFilter.ToricFanoDefs\n\nnamespace VacuaFilter\n\n"
            "def toricFano : List Base :=\n  [" + ",\n   ".join(base(i, r["base"]) for i, r in enumerate(rows)) + "]\n\n"
            "def toricFanoInter : List Inter :=\n  [" + ",\n   ".join(inter(r["inter"]) for r in rows) + "]\n\nend VacuaFilter\n")


def main(argv):
    max_rays = int(argv[argv.index("--max-rays") + 1]) if "--max-rays" in argv else 8
    seen = closure(max_rays)
    by_rays = {}
    for key in seen:
        by_rays[len(key[0])] = by_rays.get(len(key[0]), 0) + 1
    print("fans up to isomorphism, by number of rays:", dict(sorted(by_rays.items())), "total", len(seen))
    fano = sorted(((key, name) for key, name in seen.items() if is_fano([tuple(v) for v in key[0]], [tuple(c) for c in key[1]])),
                  key=lambda t: (len(t[0][0]), t[0]))
    rows = []
    for key, name in fano:
        rays, cones = [tuple(v) for v in key[0]], [tuple(c) for c in key[1]]
        base = TB.analyse(name, rays, cones)
        inter = TI.analyse(base)
        rows.append({"base": base, "inter": inter})
        print(f"FANO  rays {len(rays)}  h11 {len(rays) - 3}  c1^3 {inter['c1_cubed']:3d}  status {base['status']}  smooth {inter['smooth']}"
              f"  chi {inter.get('euler_SVW')}  from {name}")
    rows.sort(key=lambda r: (len(r["base"]["rays"]) - 3, r["inter"]["c1_cubed"], r["base"]["rays"]))
    mine = [(len(r["base"]["rays"]) - 3, r["inter"]["c1_cubed"], r["inter"].get("euler_SVW")) for r in rows]
    print(f"{len(rows)} Fano threefolds found; published list has {len(KLRY)}")
    print("EQUAL to the published list (h11, c1^3, chi) as multisets:", mine == KLRY)
    if mine != KLRY:
        print("  only in the generated set:", sorted(set(mine) - set(KLRY)), " only in the published list:", sorted(set(KLRY) - set(mine)))
        return 1
    # invariants that do not depend on the numbering of the rays: they must separate the 18
    inv = []
    for r in rows:
        k = r["inter"]["kappa"]
        n = len(k)
        inv.append((n - 3, r["inter"]["c1_cubed"], sum(k[i][i][i] for i in range(n)), sum(k[i][i][i] ** 2 for i in range(n)),
                    sum(k[i][i][j] for i in range(n) for j in range(n) if i != j),
                    sum(k[i][i][j] ** 2 for i in range(n) for j in range(n) if i != j)))
    print("invariants (h11, c1^3, sum D_i^3, sum (D_i^3)^2, sum D_i^2 D_j, sum (D_i^2 D_j)^2) pairwise distinct:", len(set(inv)) == len(inv))
    if len(set(inv)) != len(inv):
        print("  colliding:", sorted(v for v in set(inv) if inv.count(v) > 1))
    old = [TB.analyse(*fam) for fam in TB.families()]
    n_old_fano = sum(1 for b in old if b["status"] != "REFUSED" and is_fano([tuple(v) for v in b["rays"]], [tuple(c) for c in b["cones"]]))
    print("Fano among the 37 bases of the first family:", n_old_fano)
    text = render_lean(rows)
    if "--check" in argv:
        same = OUT_LEAN.exists() and OUT_LEAN.read_text(encoding="utf-8") == text
        print("ToricFanoData.lean:", "up to date" if same else "DIFFERS from the generator")
        return 0 if same else 1
    if "--emit" in argv:
        OUT_JSON.write_text(json.dumps({
            "fans_up_to_isomorphism_by_rays": {str(k): v for k, v in sorted(by_rays.items())}, "max_rays": max_rays,
            "n_fano": len(rows), "equal_to_published_list": True, "invariants_pairwise_distinct": len(set(inv)) == len(inv),
            "fano_among_first_family": n_old_fano,
            "fano": [{"origin": r["base"]["name"], "rays": r["base"]["rays"], "cones": r["base"]["cones"], "h11_base": len(r["base"]["rays"]) - 3,
                      "c1_cubed": r["inter"]["c1_cubed"], "euler_SVW": r["inter"]["euler_SVW"], "chi_over_24": r["inter"]["chi_over_24"],
                      "invariants": list(v)} for r, v in zip(rows, inv)]}, indent=1) + "\n")
        OUT_LEAN.write_text(text, encoding="utf-8")
        print("wrote data/toric_fano.json and lean/VacuaFilter/ToricFanoData.lean")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
