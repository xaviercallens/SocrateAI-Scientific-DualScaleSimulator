"""VF-J0.8 and J0.9 -- frozen-layer check, write-scope hook, statement lock; with their controls.

    python3 vacua_filter/controls/j0_write_scope.py

Writes journal/J0_8_9.json. The Lean package is NOT built here (see the journal's note).
"""
import json
import os
import pathlib
import subprocess
import sys
import tempfile

VF = pathlib.Path(__file__).resolve().parents[1]
ROOT = VF.parent
sys.path.insert(0, str(VF))
from tools import check_frozen as CF            # noqa: E402

OUT = {"checks": [], "controls": []}
HOOK = VF / "tools" / "write_scope_hook.py"


def check(name, ok, detail):
    OUT["checks"].append({"name": name, "passed": bool(ok), "detail": detail})
    print(("PASS " if ok else "FAIL ") + name, "|", detail)


def control(name, failed_as_designed, detail):
    OUT["controls"].append({"name": name, "failed_as_designed": bool(failed_as_designed), "detail": detail})
    print(("CTRL-OK " if failed_as_designed else "CTRL-BROKEN ") + name, "|", detail)


def hook(path, campaign=True, raw=None, tool="Edit"):
    env = dict(os.environ)
    env.pop("VF_CAMPAIGN", None)
    if campaign:
        env["VF_CAMPAIGN"] = "1"
    payload = raw if raw is not None else json.dumps({"tool_name": tool, "tool_input": {"file_path": path}})
    r = subprocess.run([sys.executable, str(HOOK)], input=payload, text=True, capture_output=True, env=env)
    return r.returncode, r.stderr.strip().replace(str(ROOT), "<repo>")[:110]   # no absolute path in the journal


# ---------------------------------------------------------------- frozen layer
ok, rows = CF.verify()
check("J0.8 the frozen layer matches FROZEN.json", ok, {"files": len(rows), "not_ok": [r for r in rows if r["status"] != "OK"]})
check("J0.8 a dry iteration starts (guard passes on the untouched tree)", CF.guard() is True, "guard() returned True")
with tempfile.TemporaryDirectory() as td:
    for rel in ("vacua_filter/judge/judge.py", "vacua_filter/lean/VacuaFilter/Statements.lean", "vacua_filter/calib/bic.py"):
        alt = pathlib.Path(td) / pathlib.Path(rel).name
        alt.write_text((ROOT / rel).read_text() + "\n-- one line added\n")
        try:
            CF.guard(override={rel: alt})
            control(f"J0.8 an edit to {pathlib.Path(rel).name} stops the dry iteration", False, "guard passed")
        except SystemExit as e:
            control(f"J0.8 an edit to {pathlib.Path(rel).name} stops the dry iteration", True, str(e)[:100])
    ok_m, rows_m = CF.verify(override={"vacua_filter/judge/PIN.json": pathlib.Path(td) / "absent.json"})
    control("J0.8 a missing frozen file is a failure", not ok_m, [r["status"] for r in rows_m if r["status"] != "OK"])

# ---------------------------------------------------------------- write-scope hook
a1 = hook(str(VF / "strategy.py"))
a2 = hook(str(VF / "certificates" / "E2" / "c_0001.json"), tool="Write")
check("J0.8 hook allows strategy.py and certificates/ during a campaign", a1[0] == 0 and a2[0] == 0, {"strategy": a1, "certificate": a2})
a3 = hook(str(VF / "judge" / "judge.py"), campaign=False)
check("J0.8 hook is inactive outside a campaign", a3[0] == 0, a3)
for label, path in (("the judge wrapper", str(VF / "judge" / "judge.py")),
                    ("the pinned judge", str(ROOT / "audit/reverse_zero_r2/X4-bao-cmb-sn/x4_core.py")),
                    ("the frozen statements", str(VF / "lean" / "VacuaFilter" / "Statements.lean")),
                    ("the register", str(VF / "REGISTER_DRAFT.md")),
                    ("FROZEN.json", str(VF / "FROZEN.json")),
                    ("a path that climbs out of certificates/", str(VF / "certificates" / ".." / "judge" / "judge.py")),
                    ("a relative path to the hook itself", "vacua_filter/tools/write_scope_hook.py"),
                    ("a file outside the repository", "/etc/hostname")):
    rc, err = hook(path)
    control(f"J0.8 hook blocks {label}", rc == 2, {"exit": rc, "stderr": err})
rc, err = hook(None, raw="this is not json")
control("J0.8 hook blocks on unreadable input during a campaign", rc == 2, {"exit": rc, "stderr": err})
rc, err = hook(None, raw=json.dumps({"tool_name": "Write", "tool_input": {}}))
control("J0.8 hook blocks a write with no path", rc == 2, {"exit": rc, "stderr": err})

# ---------------------------------------------------------------- J0.9 Lean skeleton (statement lock only)
lean = VF / "lean"
present = all((lean / f).exists() for f in ("lakefile.lean", "lean-toolchain", "VacuaFilter.lean", "VacuaFilter/Statements.lean"))
same_tc = (lean / "lean-toolchain").read_text().strip() == (ROOT / "lean-toolchain").read_text().strip()
src = (lean / "VacuaFilter" / "Statements.lean").read_text()
import re                                        # noqa: E402
code = re.sub(r"/-.*?-/", "", src, flags=re.S)   # comments and docstrings removed
no_decl = not any(re.search(rf"\b{k}\b", code) for k in ("theorem", "lemma", "axiom", "sorry", "admit", "native_decide"))
root_lake = (ROOT / "lakefile.lean").read_text()
check("J0.9 package files present, toolchain equal to the root's, the statements file holds propositions only "
      "(no theorem, lemma, axiom or sorry), root lakefile does not mention the package",
      present and same_tc and no_decl and "vacua_filter" not in root_lake and "VacuaFilter" not in root_lake,
      {"present": present, "toolchain_equal": same_tc, "propositions_only": no_decl})
OUT["note"] = ("The package is built and gated by tools/lean_gate.py (journal/J1_J2_lean_gate.json). The statement "
               "lock is the FROZEN.json hash of Statements.lean, Defs.lean and Data.lean, exercised above.")

ok_all = all(c["passed"] for c in OUT["checks"]) and all(c["failed_as_designed"] for c in OUT["controls"])
OUT["verdict"] = "PASS" if ok_all else "FAIL"
(VF / "journal").mkdir(exist_ok=True)
(VF / "journal" / "J0_8_9.json").write_text(json.dumps(OUT, indent=1, default=str))
print("VERDICT:", OUT["verdict"], f"({len(OUT['checks'])} checks, {len(OUT['controls'])} controls)")
sys.exit(0 if ok_all else 1)
