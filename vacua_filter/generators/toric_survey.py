"""VF-J4d -- survey: the vanishing-order oracle run over every fan produced by the blow-up generator.
FORMAL LAYER ONLY; tier B (computed, with the certificates of the oracle); nothing is scored.

For each fan (generators/toric_blowups.py, up to isomorphism): the verdict of generators/toric_bases.py
(ADMITTED, REJECTED with the reason, or REFUSED when a certificate cannot be produced), the Kodaira
types over the toric divisors, c1^3, and the flags Fano / weak Fano / smooth.

    python3 vacua_filter/generators/toric_survey.py --max-rays 7 [--workers 4] [--emit]
    python3 vacua_filter/generators/toric_survey.py --max-rays 6 --emit-lean      also writes ToricSmallData.lean
    python3 vacua_filter/generators/toric_survey.py --max-rays 6 --check-lean
"""
import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"

import json              # noqa: E402
import multiprocessing   # noqa: E402
import pathlib           # noqa: E402
import sys               # noqa: E402
import time              # noqa: E402

VF = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(VF))
from generators import toric_bases as TB            # noqa: E402
from generators import toric_blowups as BL          # noqa: E402
from generators import toric_intersections as TI    # noqa: E402

OUT_LEAN = VF / "lean" / "VacuaFilter" / "ToricSmallData.lean"


def one(key):
    try:
        os.nice(10)
    except OSError:
        pass
    rays, cones = [tuple(v) for v in key[0]], [tuple(c) for c in key[1]]
    t0 = time.time()
    base = TB.analyse("", rays, cones)
    rec = {"rays": [list(v) for v in rays], "cones": [list(c) for c in cones], "n_rays": len(rays), "status": base["status"],
           "fano": BL.is_fano(rays, cones), "weak_fano": BL.is_fano(rays, cones, weak=True)}
    if base["status"] == "REFUSED":
        rec["reason"] = base["reason"]
    else:
        inter = TI.analyse(base)
        rec.update({"labels": base["labels"], "orders": base["orders_on_divisors"], "non_minimal_strata": len(base["non_minimal_strata"]),
                    "non_minimal_curves_inside_divisors": len(base["non_minimal_curves_inside_divisors"]),
                    "c1_cubed": inter["c1_cubed"], "smooth": inter["smooth"]})
    rec["seconds"] = time.time() - t0
    return rec, (base if base["status"] != "REFUSED" else None)


def summarise(recs):
    out = {}
    for n in sorted({r["n_rays"] for r in recs}):
        R = [r for r in recs if r["n_rays"] == n]
        ok = [r for r in R if r["status"] != "REFUSED"]
        adm = [r for r in ok if r["status"] == "ADMITTED"]
        types = {}
        for r in adm:
            for lab in r["labels"]:
                if lab != "none":
                    types[lab] = types.get(lab, 0) + 1
        out[str(n)] = {
            "fans": len(R), "admitted": len(adm), "rejected": len(ok) - len(adm), "refused": len(R) - len(ok),
            "refusal_reasons": sorted({r["reason"].split(":")[0] for r in R if r["status"] == "REFUSED"}),
            "rejected_on_a_stratum": sum(1 for r in ok if r["status"] == "REJECTED" and r["non_minimal_strata"] > 0),
            "rejected_only_by_a_curve_inside_a_divisor": sum(1 for r in ok if r["status"] == "REJECTED" and r["non_minimal_strata"] == 0),
            "admitted_with_no_forced_singular_fibre": sum(1 for r in adm if all(lab == "none" for lab in r["labels"])),
            "admitted_with_a_forced_singular_fibre": sum(1 for r in adm if any(lab != "none" for lab in r["labels"])),
            "admitted_and_smooth_flag": sum(1 for r in adm if r["smooth"]),
            "fano": sum(1 for r in R if r["fano"]), "weak_fano": sum(1 for r in R if r["weak_fano"]),
            "divisors_by_type_among_admitted": dict(sorted(types.items())),
            "c1_cubed_range": [min(r["c1_cubed"] for r in ok), max(r["c1_cubed"] for r in ok)] if ok else None}
    return out


def main(argv):
    max_rays = int(argv[argv.index("--max-rays") + 1])
    workers = int(argv[argv.index("--workers") + 1]) if "--workers" in argv else 1
    assert 1 <= workers <= 4
    keys = sorted(BL.closure(max_rays), key=lambda k: (len(k[0]), k))
    t0 = time.time()
    if workers == 1:
        res = [one(k) for k in keys]
    else:
        with multiprocessing.Pool(workers) as pool:
            res = pool.map(one, keys, chunksize=8)
    recs = [r for r, _ in res]
    summary = summarise(recs)
    print(json.dumps(summary, indent=1))
    print(f"{len(recs)} fans analysed in {time.time() - t0:.0f} s; slowest {max(r['seconds'] for r in recs):.1f} s")
    if "--emit" in argv:
        path = VF / "data" / f"toric_survey_rays_le_{max_rays}.json"
        path.write_text(json.dumps({"max_rays": max_rays, "n_fans": len(recs), "by_number_of_rays": summary,
                                    "fans": [{k: v for k, v in r.items() if k != "seconds"} for r in recs]}) + "\n")
        print("wrote", path.relative_to(VF.parent))
    if "--emit-lean" in argv or "--check-lean" in argv:
        rows = [{"base": b, "inter": TI.analyse(b)} for _, b in res if b is not None]
        text = BL.render_lean(rows).replace("toricFanoInter", "toricSmallInter").replace("toricFano", "toricSmall") \
            .replace("fano_", "small_").replace("ToricFanoDefs", "ToricSmallDefs") \
            .replace("The Fano threefolds found by the blow-up generator, in the order (Picard number, c1^3, rays),",
                     "Every fan found by the blow-up generator up to the stated number of rays, in the order (rays, canonical form),") \
            .replace("ToricFanoProofs.lean", "ToricSmallProofs.lean").replace("toric_blowups.py", "toric_survey.py")
        if "--check-lean" in argv:
            same = OUT_LEAN.exists() and OUT_LEAN.read_text(encoding="utf-8") == text
            print("ToricSmallData.lean:", "up to date" if same else "DIFFERS from the generator")
            return 0 if same else 1
        OUT_LEAN.write_text(text, encoding="utf-8")
        print("wrote", OUT_LEAN.relative_to(VF.parent), f"({len(rows)} certified fans, {len(text) // 1024} kB)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
