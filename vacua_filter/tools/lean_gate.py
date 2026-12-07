"""Proof gate for the vacua filter's Lean package (vacua_filter/lean), after the owner's
lean-proof-gate skill. Runs the gates, reads each exit code itself, never through a pipe.

    python3 vacua_filter/tools/lean_gate.py                       G0-G4 on the package
    python3 vacua_filter/tools/lean_gate.py --negative-control    the same gates on a temporary copy with a
                                                                  `sorry` added: G1 must pass, G2 and G3 must fail

  G0  Data.lean is what tools/gen_lean_data.py generates
  G1  lake build VacuaFilter                 (a sorry does NOT fail this gate)
  G2  LeanMaster tools/sorry_grep.py         no sorry / admit / native_decide in the sources
  G3  LeanMaster tools/axiom_audit.py        every theorem depends on the three standard axioms only
  G4  tools/check_frozen.py                  the frozen statements, definitions and data are unchanged

LeanMaster's tools are used read-only, with LEAN_PROJECT_ROOT pointing at this package.
Writes journal/J1_J2_lean_gate.json. The Lean build runs as a subprocess of this script.
"""
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

VF = pathlib.Path(__file__).resolve().parents[1]
PKG = VF / "lean"
LIB = "VacuaFilter"
LM = pathlib.Path(os.environ.get("LEANMASTER_ROOT", pathlib.Path.home() / "SocrateAI-Scientific-Agora-LeanMaster"))


def run(cmd, cwd, env=None):
    p = subprocess.run([str(c) for c in cmd], cwd=cwd, capture_output=True, text=True, env=env)
    return p.returncode, (p.stdout + p.stderr).strip()


def gates(pkg):
    env = {**os.environ, "LEAN_PROJECT_ROOT": str(pkg)}
    out = {}
    out["G1_build"] = run(["lake", "build", LIB], pkg)
    out["G2_sorry_grep"] = run([sys.executable, LM / "tools" / "sorry_grep.py", LIB], pkg, env)
    out["G3_axiom_audit"] = run([sys.executable, LM / "tools" / "axiom_audit.py", LIB], pkg, env)
    return out


def tail(text, n=6):
    return "\n".join(text.splitlines()[-n:])


def main():
    if "--negative-control" in sys.argv:
        with tempfile.TemporaryDirectory() as td:
            pkg = pathlib.Path(td) / "lean"
            shutil.copytree(PKG, pkg, ignore=None if "--reuse-cache" in sys.argv else shutil.ignore_patterns(".lake"))
            proofs = pkg / LIB / "Proofs.lean"
            proofs.write_text(proofs.read_text(encoding="utf-8").replace(
                "end VacuaFilter", "theorem g3_negative_control : (0 : Nat) = 1 := by sorry\n\nend VacuaFilter"), encoding="utf-8")
            g = gates(pkg)
        codes = {k: v[0] for k, v in g.items()}
        ok = codes["G1_build"] == 0 and codes["G2_sorry_grep"] == 1 and codes["G3_axiom_audit"] == 1
        for k, (rc, text) in g.items():
            print(f"{k}: exit {rc}\n    " + tail(text, 3).replace("\n", "\n    "))
        print("NEGATIVE CONTROL 1 (a sorry):", "gates go red as designed (G1 0, G2 1, G3 1)" if ok else "BROKEN", codes)
        # a false statement and a tampered datum must not build at all
        mutations = {
            "false_statement_76_triples": ("Statements.lean", "table.length = 75", "table.length = 76"),
            "false_statement_signature_4_18": ("Statements.lean", "(0 < x)).length = 3", "(0 < x)).length = 4"),
            "tampered_inverse_entry": ("Data.lean", "def k3Inverse : Mat :=\n  [[0, 1,", "def k3Inverse : Mat :=\n  [[0, 2,"),
            "false_statement_57_flux_rows": ("K3K3Statements.lean", "fluxRows.length = 56", "fluxRows.length = 57"),
            "false_statement_14_rows_at_24": ("K3K3Statements.lean", "r.flux == 24).length = 13", "r.flux == 24).length = 14"),
            "tampered_flux_of_first_row": ("K3K3Data.lean", "def fluxRows : List FluxRow :=\n  [⟨3, ", "def fluxRows : List FluxRow :=\n  [⟨4, "),
            "false_statement_38_toric_bases": ("ToricStatements.lean", "toricBases.length = 37", "toricBases.length = 38"),
            "false_statement_26_admitted": ("ToricStatements.lean", "b.admitted).length = 25", "b.admitted).length = 26"),
            "tampered_ray_of_P3": ("ToricData.lean", "⟨\"P3\", [[1, 0, 0], [0, 1, 0], [0, 0, 1], [-1, -1, -1]],",
                                   "⟨\"P3\", [[1, 0, 0], [0, 1, 0], [0, 0, 1], [-1, -1, -2]],"),
            "weakened_rule_admits_4_6_curves": ("ToricDefs.lean", "b.faces.all (fun f => !f.nonMinimal) && b.resid.all (fun r => r.unique)",
                                                "b.faces.all (fun f => !f.nonMinimal)"),
            "false_statement_10_smooth": ("ToricInterStatements.lean", "t.smooth).length = 9", "t.smooth).length = 10"),
            "false_statement_euler_P3": ("ToricInterStatements.lean", "eulerSVW 64 = 23328", "eulerSVW 64 = 23329"),
            "tampered_intersection_number": ("ToricInterData.lean", "def toricInter : List Inter :=\n  [⟨[[[1, 1, 1, 1], ",
                                             "def toricInter : List Inter :=\n  [⟨[[[2, 1, 1, 1], "),
            "c1c2_required_to_be_25": ("ToricInterDefs.lean", "if i < j then t.k i j k else 0) == 24)", "if i < j then t.k i j k else 0) == 25)"),
            "published_euler_number_altered": ("ToricInterStatements.lean", "(2, 54, 19728, 3, 3277)", "(2, 54, 19729, 3, 3277)"),
            "published_hodge_number_altered": ("ToricInterStatements.lean", "(4, 62, 22608, 3, 3757)", "(4, 62, 22608, 3, 3758)"),
            "false_statement_19_fano": ("ToricFanoStatements.lean", "toricFano.length = 18 ∧", "toricFano.length = 19 ∧"),
            "published_fano_entry_altered": ("ToricFanoStatements.lean", "(3, 52, 19008)", "(3, 52, 19009)"),
            "false_statement_8_fano_in_first_family": ("ToricFanoStatements.lean", "(toricBases.filter Base.fano).length = 7",
                                                       "(toricBases.filter Base.fano).length = 8"),
            "fano_test_weakened_to_nef": ("ToricFanoDefs.lean", "decide (dot u (b.ray i) ≤ 0))", "decide (dot u (b.ray i) ≤ 1))"),
            "false_statement_54_small_fans": ("ToricSmallStatements.lean", "toricSmall.length = 53 ∧", "toricSmall.length = 54 ∧"),
            "false_statement_51_admitted": ("ToricSmallStatements.lean", "b.admitted).length = 50", "b.admitted).length = 51"),
            "false_statement_type_IV_count": ("ToricSmallStatements.lean", "countType toricSmall .IV = 3", "countType toricSmall .IV = 4"),
            "weak_fano_test_tightened": ("ToricSmallDefs.lean", "decide (dot u (b.ray i) ≤ 1))", "decide (dot u (b.ray i) ≤ 0))"),
            "false_statement_19_tight_fans": ("ToricTightStatements.lean", "toricTight.length = 18 ∧", "toricTight.length = 19 ∧"),
            "false_statement_15_tight_admitted": ("ToricTightStatements.lean", "x.core.admitted).length = 14", "x.core.admitted).length = 15"),
            "cut_required_one_too_strong": ("ToricTightDefs.lean", "decide (mu * (b - 1) < sumLB cs l)", "decide (mu * b < sumLB cs l)"),
            "stratum_bound_shifted_by_one": ("ToricTightDefs.lean", "(b.vsum f.S) (f.multF - 4 * k) lf.mu lf.l",
                                             "(b.vsum f.S) (f.multF - 4 * k + 1) lf.mu lf.l"),
            "cuts_ignored_in_stratum_proof": ("ToricTightDefs.lean", "stepOK (b.consAll 4 cutsF) (b.vsum f.S)", "stepOK (b.cons0 4) (b.vsum f.S)"),
            "false_statement_665_tight8_fans": ("ToricTight8Statements.lean", "toricTight8.length = 664 ∧", "toricTight8.length = 665 ∧"),
            "false_statement_345_tight8_admitted": ("ToricTight8Statements.lean", "x.core.admitted).length = 344", "x.core.admitted).length = 345"),
            "tampered_cut_bound_in_8ray_data": ("ToricTight8Data.lean", "]⟩,\n   [⟨[-8, -2, -1], -2, 15, [8, 0, 0, 0, 0, 1, 2, 0]⟩",
                                                "]⟩,\n   [⟨[-8, -2, -1], -1, 15, [8, 0, 0, 0, 0, 1, 2, 0]⟩"),
            "false_statement_342_ray7_fans": ("ToricRay7Statements.lean", "toricRay7.length = 341 ∧", "toricRay7.length = 342 ∧"),
            "false_statement_ray8_admitted_2199": ("ToricRay8Statements.lean", "b.admitted).length = 2198", "b.admitted).length = 2199"),
            "verdict_check_inverted": ("ToricRayDefs.lean", "(b.admitted == b.minimal)", "(b.admitted != b.minimal)"),
            "tampered_witness_in_ray7_data": ("ToricRay7Data.lean", "def toricRay7_0 : List Base :=\n  [⟨\"ray7_0\", [[",
                                              "def toricRay7_0 : List Base :=\n  [⟨\"ray7_0\", [[9, "),
            "false_flux_c2_squared_constant": ("ToricFluxStatements.lean", "576 + 120 * c = 480", "576 + 121 * c = 480"),
            "false_flux_p3_charge": ("ToricFluxStatements.lean", "tadpoleSVW 64 = 972", "tadpoleSVW 64 = 973"),
            "parity_check_inverted": ("ToricFluxDefs.lean", ") % 2 == 0", ") % 2 == 1"),
            "false_statement_3564_ray8_inter": ("ToricRay8InterStatements.lean", "toricRay8I.length = 3563 ∧", "toricRay8I.length = 3564 ∧"),
            "false_statement_344_ray8_smooth": ("ToricRay8InterStatements.lean", "p.2.smooth).length = 343", "p.2.smooth).length = 344"),
            "tampered_kappa_in_ray8_inter_data": ("ToricRay8InterData.lean", "toricRay8_0.zip\n  [⟨48, false, [[0, -1, -1, 0, -1,", "toricRay8_0.zip\n  [⟨48, false, [[0, -1, -1, 1, -1,"),
            "false_statement_342_ray7_inter": ("ToricRay7InterStatements.lean", "toricRay7I.length = 341 ∧", "toricRay7I.length = 342 ∧"),
            "false_statement_86_ray7_smooth": ("ToricRay7InterStatements.lean", "p.2.smooth).length = 85", "p.2.smooth).length = 86"),
            "tampered_kappa_in_ray7_inter_data": ("ToricRay7InterData.lean", "  [⟨56, false, [[0, -1, -1, -1,", "  [⟨56, false, [[0, -1, -1, 0,"),
            "smooth_flag_check_inverted": ("ToricRayInterDefs.lean", "(s.smooth == b.noForcedCusp)", "(s.smooth != b.noForcedCusp)"),
            "inter_builder_reads_wrong_entry": ("ToricRayInterDefs.lean", "else if i = l then (s.A.getD i []).getD j 0", "else if i = l then (s.A.getD i []).getD l 0"),
            "false_statement_113_hflux_zeros": ("ToricHFluxStatements.lean", "hfluxZerosI toricRay8I = 112", "hfluxZerosI toricRay8I = 113"),
            "false_hflux_p3_tadpole": ("ToricHFluxStatements.lean", "some [92, 92, 92, 92]", "some [92, 92, 92, 93]"),
            "hflux_strictly_positive": ("ToricHFluxDefs.lean", "decide (0 ≤ t.hfluxT n i)", "decide (0 < t.hfluxT n i)"),
            "hflux_budget_one_sixth": ("ToricHFluxDefs.lean", "decide (t.hfluxT n i ≤ tadpoleSVW t.c1cube)", "decide (6 * t.hfluxT n i ≤ tadpoleSVW t.c1cube)"),
            "ivs_always_e6": ("ToricGaugeDefs.lean", "then .e6 else .f4)", "then .e6 else .e6)"),
            "false_gauge_total_830_su2": ("ToricGaugeStatements.lean", "= [829, 69, 343, 0, 46, 102, 2, 0, 0]", "= [830, 69, 343, 0, 46, 102, 2, 0, 0]"),
            "gauge_entry_dropped": ("ToricGaugeData.lean", "def toricRay7G_6 : List (Base × List GDiv) :=\n  toricRay7_6.zip\n  [[⟨3, .su2, []⟩],",
                                    "def toricRay7G_6 : List (Base × List GDiv) :=\n  toricRay7_6.zip\n  [[],"),
            "tampered_slice_certificate": ("ToricGaugeData.lean", "⟨3, .so8, [⟨4, -2, [2, -4, -4], [], true, [⟨1, [0, 0, 0, 0, 0, 0, 0], -1⟩",
                                           "⟨3, .so8, [⟨4, -2, [2, -4, -4], [], true, [⟨1, [0, 0, 0, 0, 0, 0, 0], 0⟩"),
            "false_mt_n7_e6": ("ToricGaugeStatements.lean", '("P1_bundle_over_P2_n7", true, [.f4])', '("P1_bundle_over_P2_n7", true, [.e6])'),
            # K3-SEL-F1 record (2026-12-07): a false list, a false row, and a refuted control turned into a true one
            "false_k3sel_x3_flux_list": ("K3SelRecordStatements.lean", "FluxRow.flux = [3, 9, 12, 21]", "FluxRow.flux = [3, 9, 12, 22]"),
            "false_k3sel_min_row_is_x4": ("K3SelRecordStatements.lean", "FluxRow.key = [(3, k3selX3, k3selX3)]", "FluxRow.key = [(3, k3selX4, k3selX4)]"),
            "k3sel_refuted_list_made_true": ("K3SelRecordStatements.lean", "FluxRow.flux = [3, 9, 12, 24])", "FluxRow.flux = [3, 9, 12, 21])"),
            "tampered_cut_bound_in_data": ("ToricTightData.lean", "\n   [⟨[-2, -2, 1], -1, 7, [2, 0, 0, 1, 0, 0, 0]⟩, ⟨[-1, -1, 1], -2, 2,",
                                           "\n   [⟨[-2, -2, 1], 0, 7, [2, 0, 0, 1, 0, 0, 0]⟩, ⟨[-1, -1, 1], -2, 2,"),
        }
        if "--only" in sys.argv:                                   # run a named subset; earlier results are kept in the journal
            wanted = sys.argv[sys.argv.index("--only") + 1].split(",")
            mutations = {k: v for k, v in mutations.items() if k in wanted}
        builds = {}
        for name, (fname, old, new) in mutations.items():
            with tempfile.TemporaryDirectory() as td:
                pkg = pathlib.Path(td) / "lean"
                shutil.copytree(PKG, pkg, ignore=None if "--reuse-cache" in sys.argv else shutil.ignore_patterns(".lake"))
                f = pkg / LIB / fname
                text = f.read_text(encoding="utf-8")
                assert text.count(old) == 1, (name, text.count(old))
                f.write_text(text.replace(old, new), encoding="utf-8")
                rc, log = run(["lake", "build", LIB], pkg)
            builds[name] = rc
            print(f"NEGATIVE CONTROL 2 ({name}): build exit {rc}", "(fails as designed)" if rc != 0 else "BROKEN: it built")
        ok = ok and all(rc != 0 for rc in builds.values())
        jpath = VF / "journal" / "J1_J2_lean_gate.json"
        earlier = (json.loads(jpath.read_text()).get("negative_control", {}).get("mutation_build_exit_codes", {})
                   if jpath.exists() and "--only" in sys.argv else {})
        result = {"negative_control": {"sorry_exit_codes": codes, "mutation_build_exit_codes": {**earlier, **builds}, "as_designed": ok,
                                       "run_now": sorted(builds), "G3_tail": tail(g["G3_axiom_audit"][1], 4)}}
        rc_all = 0 if ok else 1
    else:
        g0 = run([sys.executable, VF / "tools" / "gen_lean_data.py", "--check"], VF.parent)
        g0b = run([sys.executable, VF / "tools" / "k3k3_census.py", "--check"], VF.parent)
        g0c = run([sys.executable, VF / "generators" / "toric_bases.py", "--check"], VF.parent)
        g0d = run([sys.executable, VF / "generators" / "toric_intersections.py", "--check"], VF.parent)
        g0e = run([sys.executable, VF / "generators" / "toric_blowups.py", "--check"], VF.parent)
        g0f = run([sys.executable, VF / "generators" / "toric_survey.py", "--max-rays", "6", "--check-lean"], VF.parent)
        g0g = run([sys.executable, VF / "generators" / "toric_tight.py", "--check-lean"], VF.parent)
        g0h = run([sys.executable, VF / "generators" / "toric_tight.py", "--check-lean8", "--workers", "4"], VF.parent)
        g0i = run([sys.executable, VF / "generators" / "toric_rays.py", "--check-lean", "--workers", "4"], VF.parent)
        g0j = run([sys.executable, VF / "generators" / "toric_flux.py"], VF.parent)
        g0k = run([sys.executable, VF / "generators" / "toric_flux.py", "--selftest"], VF.parent)
        g0l = run([sys.executable, VF / "generators" / "toric_rays_inter.py", "--check-lean", "--workers", "4"], VF.parent)
        g0m = run([sys.executable, VF / "generators" / "toric_rays_inter.py", "--selftest"], VF.parent)
        g0n = run([sys.executable, VF / "generators" / "toric_gauge.py", "--selftest"], VF.parent)
        g0o = run([sys.executable, VF / "generators" / "toric_hflux.py", "--selftest"], VF.parent)
        g0p = run([sys.executable, VF / "generators" / "toric_hflux.py", "--check-lean"], VF.parent)
        g0q = run([sys.executable, VF / "generators" / "toric_gauge.py", "--check-lean"], VF.parent)
        g = gates(PKG)
        g4 = run([sys.executable, VF / "tools" / "check_frozen.py"], VF.parent)
        allg = {"G0_data_generated": g0, "G0_k3k3_data_generated": g0b, "G0_toric_data_generated": g0c,
                "G0_toric_intersections_generated": g0d, "G0_toric_fano_generated": g0e, "G0_toric_small_generated": g0f,
                "G0_toric_tight_generated": g0g, "G0_toric_tight8_generated": g0h, "G0_toric_rays_generated": g0i, "G0_flux_checks": g0j, "G0_flux_selftest": g0k, "G0_toric_rays_inter_generated": g0l, "G0_toric_rays_inter_selftest": g0m, "G0_gauge_selftest": g0n, "G0_hflux_selftest": g0o, "G0_hflux_lean_generated": g0p, "G0_gauge_lean_generated": g0q, **g, "G4_frozen": g4}
        codes = {k: v[0] for k, v in allg.items()}
        for k, (rc, text) in allg.items():
            print(f"{k}: exit {rc}\n    " + tail(text, 3).replace("\n", "\n    "))
        audited = re.search(r"(\d+)\s+theorems? audited", allg["G3_axiom_audit"][1])
        toolchain = (PKG / "lean-toolchain").read_text().strip()
        result = {"gates": {"exit_codes": codes, "G1_tail": tail(allg["G1_build"][1], 2), "G3_tail": tail(allg["G3_axiom_audit"][1], 4),
                            "theorems_audited": int(audited.group(1)) if audited else None, "toolchain": toolchain,
                            "producer_verifier": "producer = verifier: written and gated by the same session; not externally checked"}}
        rc_all = 0 if all(c == 0 for c in codes.values()) else 1
        print("GATES:", "all exit 0" if rc_all == 0 else "NOT all green", codes)
    path = VF / "journal" / "J1_J2_lean_gate.json"
    old = json.loads(path.read_text()) if path.exists() else {}
    old.update(result)
    path.write_text(json.dumps(old, indent=1) + "\n")
    return rc_all


if __name__ == "__main__":
    sys.exit(main())
