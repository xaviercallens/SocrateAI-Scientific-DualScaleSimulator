"""VF-J8 -- horizontal four-form flux over the generated bases: what base data decide, and what they cannot. FORMAL LAYER ONLY;
tier B (exact integer arithmetic, with controls) on tier L inputs (LITERATURE_PINS.md section 8).

Not decidable from base data (pinned): whether a horizontal flux exists at all. The integral horizontal (2,2) lattice "does not
contain any elements generically"; integral four-forms become (2,2) only when complex-structure moduli are fixed (Braun-Collinucci-
Valandro, arXiv:1107.5337v3, p.13). For the generic Weierstrass models of this programme there is no horizontal flux.

Decidable from base data, computed here for every smooth-flagged base:
  (1) the budget: for a supersymmetric flux (primitive, (2,2)) and no anti-D3-branes, 0 <= (1/2) int G^2 <= chi/24 = 12 + 15 c1^3
      (Gukov-Vafa-Witten, arXiv:hep-th/9906070v2, (2.1), (2.6), (2.7)); (1/2) int G^2 is an integer, the intersection form being
      even because c2 is (Witten, hep-th/9609122v2, (3.5); Collinucci-Savelli, arXiv:1011.6388v2) [D: the combination];
  (2) BCV's family, at the special locus a6 = rho tau (their (4.4)): one unit of the flux gamma_rho has
      (1/2) int G^2 = int_B c1 [rho] (6 c1 - [rho])  (their (4.27)), with [rho] + [tau] = 6 c1.
      For [rho] = D_i, a toric divisor (rho = x_i; tau a generic section of 6 c1 - D_i, which is effective), this is
      T_i = 6 c1^2 D_i - c1 D_i^2, computed from the table of intersection numbers. n units: n^2 T_i, so N_D3 = chi/24 - n^2 T_i.
      That BCV's tuned model is smooth is their dimension count (p.11), not checked here; that gamma_rho is primitive is derived, not
      printed [D]; T_i = 0 means a primitive gamma_rho would vanish (GVW (2.6): equality only if G = 0).

    python3 vacua_filter/generators/toric_hflux.py [--emit]
    python3 vacua_filter/generators/toric_hflux.py --selftest
    python3 vacua_filter/generators/toric_hflux.py --emit-lean | --check-lean     the Lean files of VF-J8
"""
import json
import pathlib
import sys
from collections import Counter
from math import isqrt

VF = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(VF))
from generators import toric_intersections as TI    # noqa: E402

SURVEY = VF / "data" / "toric_survey_rays_le_8.json"
RESOLVED = VF / "data" / "toric_survey_refused_resolved.json"
OUT = VF / "data" / "toric_hflux.json"


def per_divisor(t, n, k=6):
    """T_i = int c1 D_i (k c1 - D_i) for each toric divisor; k = 6 is a6's class (k is a control parameter only)."""
    c1sqD = [sum(t[i][j][l] for j in range(n) for l in range(n)) for i in range(n)]
    c1DD = [sum(t[i][i][l] for l in range(n)) for i in range(n)]
    return [k * a - b for a, b in zip(c1sqD, c1DD)], c1sqD, c1DD


def analyse(rays, cones, k=6):
    n = len(rays)
    t = TI.kappa(rays, cones)
    c13 = sum(t[i][j][l] for i in range(n) for j in range(n) for l in range(n))
    tad = 12 + 15 * c13
    T, a, b = per_divisor(t, n, k)
    units = [isqrt(tad // x) if x > 0 else None for x in T]     # largest n with n^2 T <= chi/24
    return {"n_rays": n, "c1_cubed": c13, "chi_over_24": tad, "T": T, "c1sq_D": a, "c1_D_sq": b, "max_units": units,
            "all_fit_one_unit": all(0 <= x <= tad for x in T)}


def fans():
    for path in (SURVEY, RESOLVED):
        for r in json.loads(path.read_text())["fans"]:
            if r["status"] != "REFUSED" and r.get("smooth"):
                yield r


def selftest():
    p3 = analyse([(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1)], [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)])
    ok = p3["T"] == [92] * 4 and p3["chi_over_24"] == 972 and p3["max_units"] == [3] * 4
    print("P^3, [rho] = H: T = 4 . 1 . 23 = 92 on each divisor, chi/24 = 972, at most 3 units:", ok, p3["T"], p3["max_units"])
    wrong = analyse([(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1)], [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)], k=5)
    ctrl = {"a6 in the class 5 c1 instead of 6 c1 changes T on P^3 (4 . 1 . 19 = 76)": wrong["T"] == [76] * 4,
            "(P^1)^3, [rho] = a fibre class H_1: T = 6 . 8 - 0 = 48 on each divisor (a second base, computed from its fan)":
                analyse([(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)],
                        [tuple(sorted((x, y, z))) for x in (0, 1) for y in (2, 3) for z in (4, 5)])["T"] == [48] * 6,
            "a budget smaller than T (chi/24 - 900) would not fit one unit": not (92 <= 972 - 900)}
    for key, v in ctrl.items():
        print(("PASS" if v else "FAIL"), "CONTROL", key)
    return 0 if ok and all(ctrl.values()) else 1


# ---------------------------------------------------------------- Lean (VF-J8 in the kernel)
LEAN = VF / "lean" / "VacuaFilter"
MARK = "-- toric_hflux.py: generated imports below\n"
RAYS_INTER_MARK = "-- toric_rays_inter.py: generated imports below\n"


FANS_PER_GROUP = 12 * 7          # blocks of 12 fans, groups of 7 blocks, as in toric_rays.py / toric_rays_inter.py


def zeros_per_list():
    """Number of (flagged fan, toric divisor) with T = 0: per table list, and per fan for the 7- and 8-ray lists, from the same sources
    as the Lean data and in their order (the survey's order of the certified fans; the kernel rejects a group if the order differs)."""
    def z(rays, cones):
        a = analyse([tuple(v) for v in rays], [tuple(c) for c in cones])
        return sum(1 for x in a["T"] if x == 0)
    out, per_fan = {}, {}
    inter = json.loads((VF / "data" / "toric_intersections.json").read_text())["bases"]
    fams = {f[0]: f for f in __import__("generators.toric_bases", fromlist=["x"]).families()}
    out["toricInter"] = sum(z(fams[b["name"]][1], fams[b["name"]][2]) for b in inter if b["smooth"])
    fano = json.loads((VF / "data" / "toric_fano.json").read_text())["fano"]
    out["toricFanoInter"] = sum(z(f["rays"], f["cones"]) for f in fano)          # a Fano base is flagged (weak Fano)
    small = json.loads((VF / "data" / "toric_survey_rays_le_6.json").read_text())["fans"]
    out["toricSmallInter"] = sum(z(f["rays"], f["cones"]) for f in small if f.get("smooth"))
    survey = json.loads(SURVEY.read_text())["fans"]
    for n in (7, 8):
        per_fan[n] = [z(f["rays"], f["cones"]) if f["smooth"] else 0 for f in survey if f["n_rays"] == n and f["status"] != "REFUSED"]
        out[f"toricRay{n}I"] = sum(per_fan[n])
    return out, per_fan


DEFS = """/-
Vacua filter, Layer F -- DEFINITIONS for horizontal flux (VF-J8; frozen with the statements).

For a table of triple intersection numbers of a smooth complete toric threefold with n rays, `Inter.hfluxT t n i` is
T_i = 6 int c1^2 D_i - int c1 D_i^2 = int c1 D_i (6 c1 - D_i): the tadpole (1/2) int G^2 of one unit of the flux of Braun-Collinucci-
Valandro (arXiv:1107.5337v3, (4.27)) with [rho] = D_i, at the locus a6 = rho tau (LITERATURE_PINS.md section 8). `Inter.hfluxOK`: every
T_i is at least 0 and at most chi/24 = 12 + 15 c1^3, the budget of any supersymmetric flux without anti-D3-branes (Gukov-Vafa-Witten
(2.6)-(2.7)). That BCV's tuned model is smooth and that the flux is primitive are not checked (tier L and a derivation).
`hfluxZerosI l`: the number of (flagged fan, toric divisor) with T_i = 0 on a list of fans with sparse data (VF-J6).
-/
import VacuaFilter.ToricRayInterDefs

namespace VacuaFilter

def Inter.hfluxT (t : Inter) (n i : Nat) : Int :=
  6 * sumRange n (fun j => sumRange n fun k => t.k i j k) - sumRange n (fun k => t.k i i k)

def Inter.hfluxOK (t : Inter) (n : Nat) : Bool :=
  allRange n fun i => decide (0 ≤ t.hfluxT n i) && decide (t.hfluxT n i ≤ tadpoleSVW t.c1cube)

def Inter.hfluxZeros (t : Inter) (n : Nat) : Nat :=
  ((List.range n).filter fun i => t.hfluxT n i == 0).length

def hfluxZerosI (l : List (Base × InterS)) : Nat :=
  (l.map fun p => if p.2.smooth then (p.2.toInter p.1).hfluxZeros p.1.rays.length else 0).sum

end VacuaFilter
"""


def statements(zs):
    return f"""/-
Vacua filter, Layer F -- FROZEN STATEMENTS for horizontal flux on the smooth-flagged bases (VF-J8).

Status 2026-12-04: written by the session's author. **New statements, not reviewed by the owner** (VF-D12 and VF-D15 cover earlier ones).

What a proof certifies (tier A): on every smooth-flagged base with a table in the package, for every toric divisor D_i,
0 <= T_i <= chi/24 with T_i = int c1 D_i (6 c1 - D_i); the number of divisors with T_i = 0 on each list; T_i = 92 on P^3.
What it does NOT certify: that a horizontal flux exists (it needs a special complex structure, BCV p.13 -- not decidable from the base),
that BCV's tuned model is smooth, that the flux is primitive, the formulas (tier L), or anything for [rho] other than a toric divisor.
-/
import VacuaFilter.ToricHFluxDefs
import VacuaFilter.ToricRay8InterData

namespace VacuaFilter
namespace Stmt

/-- On the bases of the first family, the Fano list and the small fans: every flagged base fits one unit of BCV flux on every toric divisor. -/
def hflux_budget_tables : Prop :=
  (∀ p ∈ toricBases.zip toricInter, p.2.smooth = true → p.2.hfluxOK p.1.rays.length = true)
    ∧ (∀ p ∈ toricFano.zip toricFanoInter, p.2.smooth = true → p.2.hfluxOK p.1.rays.length = true)
    ∧ (∀ p ∈ toricSmall.zip toricSmallInter, p.2.smooth = true → p.2.hfluxOK p.1.rays.length = true)

/-- The same on the 7-ray fans. -/
def hflux_budget_ray7 : Prop := ∀ p ∈ toricRay7I, p.2.smooth = true → (p.2.toInter p.1).hfluxOK p.1.rays.length = true

/-- The same on the 8-ray fans. -/
def hflux_budget_ray8 : Prop := ∀ p ∈ toricRay8I, p.2.smooth = true → (p.2.toInter p.1).hfluxOK p.1.rays.length = true

/-- Divisors with T_i = 0 on the flagged bases, per list: {zs['toricInter']}, {zs['toricFanoInter']}, {zs['toricSmallInter']}, {zs['toricRay7I']}, {zs['toricRay8I']}. -/
def hflux_zero_counts : Prop :=
  ((toricBases.zip toricInter).map fun p => if p.2.smooth then p.2.hfluxZeros p.1.rays.length else 0).sum = {zs['toricInter']}
    ∧ ((toricFano.zip toricFanoInter).map fun p => if p.2.smooth then p.2.hfluxZeros p.1.rays.length else 0).sum = {zs['toricFanoInter']}
    ∧ ((toricSmall.zip toricSmallInter).map fun p => if p.2.smooth then p.2.hfluxZeros p.1.rays.length else 0).sum = {zs['toricSmallInter']}
    ∧ hfluxZerosI toricRay7I = {zs['toricRay7I']}
    ∧ hfluxZerosI toricRay8I = {zs['toricRay8I']}

/-- On P^3 each toric divisor gives T = 4 . 1 . 23 = 92; with chi/24 = 972, at most 3 units. -/
def hflux_p3 : Prop :=
  (toricInter.head?.map fun t => (List.range 4).map (t.hfluxT 4)) = some [92, 92, 92, 92] ∧ 3 * 3 * 92 ≤ tadpoleSVW 64 ∧ tadpoleSVW 64 < 4 * 4 * 92

end Stmt
end VacuaFilter
"""


def group_file(n, k, z):
    return f"""/-
Vacua filter, Layer F -- PROOFS, part {k} for horizontal flux on the {n}-ray fans (VF-J8). One group of {FANS_PER_GROUP} fans per module;
it imports only the definitions and the data, so the modules build in parallel and a change to the statements does not rebuild them.
`decide +kernel`; no `sorry`, no added axiom, no `native_decide`.
-/
import VacuaFilter.ToricHFluxDefs
import VacuaFilter.ToricRay8InterData

namespace VacuaFilter

theorem hflux{n}_g{k} : (∀ p ∈ toricRay{n}I_g{k}, p.2.smooth = true → (p.2.toInter p.1).hfluxOK p.1.rays.length = true)
    ∧ hfluxZerosI toricRay{n}I_g{k} = {z} := by decide +kernel

end VacuaFilter
"""


def nested(n, ng, part):
    s = f"hflux{n}_g0.{part}"
    for k in range(1, ng):
        s = f"⟨{s}, hflux{n}_g{k}.{part}⟩"
    return s


def proofs(ngroups):
    imports = "".join(f"import VacuaFilter.ToricHFluxProofs{n}G{k}\n" for n in (7, 8) for k in range(ngroups[n]))
    zsimp = {n: ", ".join(f"hflux{n}_g{k}.2" for k in range(ngroups[n])) for n in (7, 8)}
    budget = "".join(f"""
theorem hflux_budget_ray{n} : Stmt.hflux_budget_ray{n} := by
  unfold Stmt.hflux_budget_ray{n} toricRay{n}I
  simp only [List.forall_mem_append]
  exact {nested(n, ngroups[n], 1)}

theorem hflux_zeros_ray{n} : hfluxZerosI toricRay{n}I = {sum(ZS_GROUPS[n])} := by
  unfold toricRay{n}I
  simp only [hfluxZerosI_append, {zsimp[n]}]
""" for n in (7, 8))
    return f"""/-
Vacua filter, Layer F -- PROOFS of the frozen statements for horizontal flux (VF-J8). The 7- and 8-ray statements are assembled from
the group theorems (`ToricHFluxProofs7G*`, `ToricHFluxProofs8G*`); the rest is kernel evaluation (`decide +kernel`). No `sorry`, no
added axiom, no `native_decide`.
-/
import VacuaFilter.ToricHFluxStatements
{imports}
namespace VacuaFilter

theorem hfluxZerosI_append (a b : List (Base × InterS)) : hfluxZerosI (a ++ b) = hfluxZerosI a + hfluxZerosI b := by
  simp only [hfluxZerosI, List.map_append, List.sum_append]

theorem hflux_budget_tables : Stmt.hflux_budget_tables := by
  unfold Stmt.hflux_budget_tables; decide +kernel
{budget}
theorem hflux_zero_counts : Stmt.hflux_zero_counts := by
  unfold Stmt.hflux_zero_counts
  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel, hflux_zeros_ray7, hflux_zeros_ray8⟩

theorem hflux_p3 : Stmt.hflux_p3 := by
  unfold Stmt.hflux_p3; decide +kernel

end VacuaFilter
"""


ZS_GROUPS = {}


def lean_files():
    zs, per_fan = zeros_per_list()
    ngroups = {}
    files = {"ToricHFluxDefs.lean": DEFS, "ToricHFluxStatements.lean": statements(zs)}
    for n in (7, 8):
        gs = [per_fan[n][k:k + FANS_PER_GROUP] for k in range(0, len(per_fan[n]), FANS_PER_GROUP)]
        ngroups[n], ZS_GROUPS[n] = len(gs), [sum(g) for g in gs]
        for k, g in enumerate(gs):
            files[f"ToricHFluxProofs{n}G{k}.lean"] = group_file(n, k, sum(g))
    files["ToricHFluxProofs.lean"] = proofs(ngroups)
    return files, zs


def lean_main(argv):
    files, zs = lean_files()
    print("zeros per list:", zs, "per group:", ZS_GROUPS)
    top = VF / "lean" / "VacuaFilter.lean"
    text = top.read_text(encoding="utf-8")
    head, rest = text.split(RAYS_INTER_MARK)
    base = head.split(MARK)[0]
    order = ["ToricHFluxDefs.lean", "ToricHFluxStatements.lean"] + sorted((k for k in files if "Proofs" in k and k != "ToricHFluxProofs.lean"),
                                                                         key=lambda s: (s[16], int(s[18:-5]))) + ["ToricHFluxProofs.lean"]
    new_top = base + MARK + "".join(f"import VacuaFilter.{m[:-5]}\n" for m in order) + RAYS_INTER_MARK + rest
    stale = sorted(p.name for p in LEAN.glob("ToricHFlux*.lean") if p.name not in files)
    if "--check-lean" in argv:
        bad = [k for k, v in files.items() if not (LEAN / k).exists() or (LEAN / k).read_text(encoding="utf-8") != v]
        bad += ["VacuaFilter.lean"] if text != new_top else []
        bad += [f"stale {s}" for s in stale]
        print("ToricHFlux files:", "up to date" if not bad else f"DIFFER: {bad}")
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
        return lean_main(argv)
    rows = []
    for r in fans():
        a = analyse([tuple(v) for v in r["rays"]], [tuple(c) for c in r["cones"]])
        rows.append(a)
    zero = sum(1 for a in rows for x in a["T"] if x == 0)
    neg = sum(1 for a in rows for x in a["T"] if x < 0)
    best = Counter(max(u for u in a["max_units"] if u is not None) for a in rows)
    summary = {"smooth_flagged_fans": len(rows), "toric_divisors": sum(a["n_rays"] for a in rows),
               "divisors_with_T_zero": zero, "divisors_with_T_negative": neg,
               "fans_with_a_T_zero_divisor": sum(1 for a in rows if 0 in a["T"]),
               "every_divisor_fits_one_unit": all(a["all_fit_one_unit"] for a in rows),
               "T_range_positive": [min(x for a in rows for x in a["T"] if x > 0), max(x for a in rows for x in a["T"])],
               "largest_T_over_budget": max(max(a["T"]) / a["chi_over_24"] for a in rows),
               "max_units_best_divisor_distribution": dict(sorted(best.items()))}
    print(json.dumps(summary, indent=1))
    if "--emit" in argv:
        OUT.write_text(json.dumps({"summary": summary, "fans": rows}) + "\n")
        print("wrote", OUT.relative_to(VF.parent))
    return 0 if neg == 0 and summary["every_divisor_fits_one_unit"] else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
