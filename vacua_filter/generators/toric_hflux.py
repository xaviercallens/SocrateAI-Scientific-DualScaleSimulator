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


def main(argv):
    if "--selftest" in argv:
        return selftest()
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
