"""Frozen-layer check: every file listed in vacua_filter/FROZEN.json must have its recorded sha256.

    python3 vacua_filter/tools/check_frozen.py           verify; exit 0 only if every hash matches
    python3 vacua_filter/tools/check_frozen.py --write   re-record the hashes (a HUMAN act: it is the freeze)

Run at the start of every iteration of a campaign; a non-zero exit stops the campaign.
Fail-closed: a missing file is a failure. The list also covers this script and the write-scope hook.
FROZEN.json itself is protected by the commit that carries the register.
"""
import hashlib
import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
FROZEN = ROOT / "vacua_filter" / "FROZEN.json"

FILES = [
    "audit/reverse_zero_r2/X4-bao-cmb-sn/x4_core.py",
    "audit/reverse_zero_r2/X4-bao-cmb-sn/data/camb_rd_table.npz",
    "vacua_filter/judge/judge.py",
    "vacua_filter/judge/PIN.json",
    "vacua_filter/calib/mocks.py",
    "vacua_filter/calib/bic.py",
    "vacua_filter/calib/identifiability.py",
    "vacua_filter/data/MANIFEST.json",
    "vacua_filter/lean/VacuaFilter/Statements.lean",
    "vacua_filter/tools/check_frozen.py",
    "vacua_filter/tools/write_scope_hook.py",
    "vacua_filter/tools/inputs.py",
    # frozen on 2026-11-29 with campaign H1-exclusion-v1 (owner: "freeze and run")
    "vacua_filter/translate/quintessence.py",
    "vacua_filter/translate/layer_t.py",
    "vacua_filter/translate/hypothesis_sets.json",
    "vacua_filter/campaigns/H1_exclusion_v1/REGISTRATION.md",
    "vacua_filter/campaigns/H1_exclusion_v1/candidates.json",
    "vacua_filter/campaigns/H1_exclusion_v1/build_candidates.py",
    "vacua_filter/campaigns/H1_exclusion_v1/run.py",
    # Layer F, VF-J1 and VF-J2 (2026-11-29): the statements rest on these two files
    "vacua_filter/lean/VacuaFilter/Defs.lean",
    "vacua_filter/lean/VacuaFilter/Data.lean",
    "vacua_filter/tools/gen_lean_data.py",
    # Layer F, VF-J3 (2026-11-29)
    "vacua_filter/lean/VacuaFilter/K3K3Defs.lean",
    "vacua_filter/lean/VacuaFilter/K3K3Data.lean",
    "vacua_filter/lean/VacuaFilter/K3K3Statements.lean",
    "vacua_filter/tools/k3k3_census.py",
    # Layer F, VF-J4 (2026-11-29)
    "vacua_filter/lean/VacuaFilter/ToricDefs.lean",
    "vacua_filter/lean/VacuaFilter/ToricData.lean",
    "vacua_filter/lean/VacuaFilter/ToricStatements.lean",
    "vacua_filter/generators/toric_bases.py",
    # Layer F, VF-J4b (2026-11-29)
    "vacua_filter/lean/VacuaFilter/ToricInterDefs.lean",
    "vacua_filter/lean/VacuaFilter/ToricInterData.lean",
    "vacua_filter/lean/VacuaFilter/ToricInterStatements.lean",
    "vacua_filter/generators/toric_intersections.py",
    # Layer F, VF-J4c (2026-11-29)
    "vacua_filter/lean/VacuaFilter/ToricFanoDefs.lean",
    "vacua_filter/lean/VacuaFilter/ToricFanoData.lean",
    "vacua_filter/lean/VacuaFilter/ToricFanoStatements.lean",
    "vacua_filter/generators/toric_blowups.py",
    # Layer F, VF-J4d (2026-11-30)
    "vacua_filter/lean/VacuaFilter/ToricSmallDefs.lean",
    "vacua_filter/lean/VacuaFilter/ToricSmallData.lean",
    "vacua_filter/lean/VacuaFilter/ToricSmallStatements.lean",
    "vacua_filter/generators/toric_survey.py",
    # Layer F, VF-J4e (2026-11-30)
    "vacua_filter/lean/VacuaFilter/ToricTightDefs.lean",
    "vacua_filter/lean/VacuaFilter/ToricTightData.lean",
    "vacua_filter/lean/VacuaFilter/ToricTightStatements.lean",
    "vacua_filter/generators/toric_tight.py",
    # Layer F, VF-J4e completion (2026-11-30)
    "vacua_filter/lean/VacuaFilter/ToricTight8Data.lean",
    "vacua_filter/lean/VacuaFilter/ToricTight8Statements.lean",
    # Layer F, VF-J4f (2026-11-30): the 7- and 8-ray fans certified by the first oracle
    "vacua_filter/lean/VacuaFilter/ToricRayDefs.lean",
    "vacua_filter/lean/VacuaFilter/ToricRay7Data.lean",
    "vacua_filter/lean/VacuaFilter/ToricRay7Statements.lean",
    "vacua_filter/lean/VacuaFilter/ToricRay8Data.lean",
    "vacua_filter/lean/VacuaFilter/ToricRay8Statements.lean",
    "vacua_filter/generators/toric_rays.py",
    # Layer F, VF-J5 (2026-11-30): the flux layer
    "vacua_filter/lean/VacuaFilter/ToricFluxDefs.lean",
    "vacua_filter/lean/VacuaFilter/ToricFluxStatements.lean",
    "vacua_filter/generators/toric_flux.py",
    # VF-J6 (2026-12-01): intersection numbers of the 7- and 8-ray fans; statements new, outside VF-D12
    "vacua_filter/lean/VacuaFilter/ToricRayInterDefs.lean",
    "vacua_filter/lean/VacuaFilter/ToricRay7InterData.lean",
    "vacua_filter/lean/VacuaFilter/ToricRay7InterStatements.lean",
    "vacua_filter/lean/VacuaFilter/ToricRay8InterData.lean",
    "vacua_filter/lean/VacuaFilter/ToricRay8InterStatements.lean",
    "vacua_filter/generators/toric_rays_inter.py",
    # the general register, version 0, frozen at the exit of VF-J0 (2026-12-02, owner: "freeze vf-J0", VF-D15)
    "vacua_filter/REGISTER.md",
    # VF-J8 (2026-12-04): horizontal-flux budget and BCV tadpoles in Lean; statements new, not reviewed by the owner
    "vacua_filter/lean/VacuaFilter/ToricHFluxDefs.lean",
    "vacua_filter/lean/VacuaFilter/ToricHFluxStatements.lean",
    "vacua_filter/generators/toric_hflux.py",
    # VF-J7 (2026-12-04): gauge algebras on the toric divisors in Lean; statements new, not reviewed by the owner
    "vacua_filter/lean/VacuaFilter/ToricGaugeDefs.lean",
    "vacua_filter/lean/VacuaFilter/ToricGaugeData.lean",
    "vacua_filter/lean/VacuaFilter/ToricGaugeStatements.lean",
    "vacua_filter/generators/toric_gauge.py",
]


def sha256(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def verify(root=ROOT, frozen=FROZEN, override=None):
    """Return (ok, rows). `override` maps a listed path to another file (used by the controls)."""
    rec = json.loads(pathlib.Path(frozen).read_text())["files"]
    rows = []
    for rel, want in rec.items():
        p = pathlib.Path((override or {}).get(rel, root / rel))
        if not p.exists():
            rows.append({"path": rel, "status": "MISSING"})
        else:
            rows.append({"path": rel, "status": "OK" if sha256(p) == want else "CHANGED"})
    missing_from_list = [f for f in FILES if f not in rec]
    return all(r["status"] == "OK" for r in rows) and not missing_from_list, rows


def guard(**kw):
    """Call at the start of an iteration. Raises SystemExit(1) if the frozen layer has moved."""
    ok, rows = verify(**kw)
    if not ok:
        bad = [f"{r['status']} {r['path']}" for r in rows if r["status"] != "OK"]
        raise SystemExit("FROZEN LAYER CHANGED -- campaign stopped: " + "; ".join(bad))
    return True


if __name__ == "__main__":
    if "--write" in sys.argv:
        FROZEN.write_text(json.dumps({"comment": "sha256 of the frozen layer; written by check_frozen.py --write (a human act)",
                                      "files": {f: sha256(ROOT / f) for f in FILES}}, indent=1) + "\n")
        print("recorded", len(FILES), "files")
    ok, rows = verify()
    for r in rows:
        print(r["status"].ljust(8), r["path"])
    print("FROZEN:", "OK" if ok else "FAIL")
    sys.exit(0 if ok else 1)
