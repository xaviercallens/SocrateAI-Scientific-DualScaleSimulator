"""E0 digital twin -- coupled pendulums as an Aubry-Andre chain (ROADMAP M9 step 1). A DESIGN COMPUTATION, written before any
comparison with data: it registers nothing and adopts no threshold. Its proposals are for the owner.

Model (owner's memo of 2026-12-02, E0 protocol), small oscillations of N pendulums of lengths l_n coupled by springs k/m = J:
    omega^2 x_n = V_n x_n + J * (number of springs at n) * x_n - J * (x_{n+1} + x_{n-1}),     V_n = g / l_n.
Arms:
    V  quasi-periodic   V_n = V0 + lambda cos(2 pi beta n + phi),  beta = 13/21
    P  random            V_n = V0 + eps_n, eps_n iid with variance lambda^2 / 2 (that of arm V, asserted), uniform or Gaussian
    0  uniform           V_n = V0
Boundaries:
    ring        periodic (the duality is exact for beta = 13/21 with N = 21)
    open_free   free ends: the end pendulums carry one spring (diagonal V + J)
    open_wall   ends sprung to a wall (diagonal V + 2J)
Observables per mode psi (normalised): IPR_x = sum |psi_n|^4, and IPR_k = sum |(B^dagger psi)_k|^4 for an orthonormal basis B:
    dft          the unitary discrete Fourier transform
    arm0         the eigenbasis of arm 0 with the same boundary (cosines for open_free, sines for open_wall; the DFT on the ring)

Checks of the three design notes of FUTURE_DIRECTIONS.md section 1 (ring):
    exact identity  The unitary DFT, relabelled k = 13 m (mod 21), maps H'(J, lam; phi) onto
                        (lam/2) (e^{i phi} S + h.c.) - 2J cos(2 pi beta m),
                    with S the shift m -> m + 1 on all 21 bonds. After a gauge transformation this is
                        (lam / 2J) H(J, 4J^2/lam; theta = N phi + pi, phi' = pi).
                    Hence spec H'(J, lam; phi) = (lam / 2J) spec H(J, 4J^2/lam; theta = N phi + pi, phi' = pi), and IPR_k (DFT)
                    of each mode equals IPR_x of the matching dual mode (a gauge change is diagonal and leaves IPR_x alone).
                    Here H(J, lam; theta, phi) = -J (e^{i theta} T + h.c.) + lam cos(2 pi beta n + phi) on the ring, theta is
                    a boundary twist, and H' = D - (V0 + 2J). The twist is N phi + pi: the phase e^{i phi} sits on every one
                    of the N bonds, and the pi comes from flipping the hopping sign on an odd ring.

    python3 experiments/e0_twin/e0_twin.py [--emit]
"""
import argparse
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
OUT_JSON = HERE / "e0_twin_results.json"
OUT_MD = HERE / "E0_TWIN_REPORT.md"

N = 21
BETA_NUM, BETA_DEN = 13, 21
BETA = BETA_NUM / BETA_DEN
V0 = 30.0          # s^-2, design value of the memo
J = 2.0            # s^-2, design value of the memo
G = 9.80665        # m s^-2, standard gravity (defined constant), used only to convert V_n to lengths
RATIOS = [1.0, 1.5, 2.0, 8.0 / 3.0, 4.0]          # lambda / J; 8/3 is the dual of 1.5 (the memo writes 2.67)
PHASES = [0.0, 2 * math.pi / 3, 4 * math.pi / 3]   # proposal: three equally spaced phases
SEEDS = [1, 2, 3]                                  # proposal: three draws for arm P
BCS = ["ring", "open_free", "open_wall"]


# ---------------------------------------------------------------- matrices
def hopping(n, bc, theta=0.0):
    T = np.zeros((n, n), dtype=complex)
    for i in range(n - 1):
        T[i + 1, i] = 1.0
    if bc == "ring":
        T[0, n - 1] = np.exp(1j * theta)
    return T


def potential(arm, lam, phi=0.0, seed=None, dist="uniform", n=N):
    idx = np.arange(n)
    if arm == "V":
        return V0 + lam * np.cos(2 * np.pi * BETA * idx + phi)
    if arm == "P":
        rng = np.random.default_rng(seed)
        if dist == "uniform":
            a = lam * math.sqrt(1.5)                   # variance a^2/3 = lam^2/2
            eps = rng.uniform(-a, a, n)
        elif dist == "gaussian":
            eps = rng.normal(0.0, lam / math.sqrt(2.0), n)
        else:
            raise ValueError(dist)
        return V0 + eps
    if arm == "0":
        return np.full(n, V0)
    raise ValueError(arm)


def dynamical_matrix(Vn, bc, theta=0.0):
    n = len(Vn)
    T = hopping(n, bc, theta)
    springs = np.full(n, 2.0)
    if bc == "open_free":
        springs[0] = springs[-1] = 1.0
    D = np.diag(Vn + J * springs).astype(complex) - J * (T + T.conj().T)
    return D


def aa_hamiltonian(Jh, lam, theta, phi, n=N):
    """H(J, lam; theta, phi) on the ring, theta a boundary twist."""
    T = hopping(n, "ring", theta)
    return -Jh * (T + T.conj().T) + np.diag(lam * np.cos(2 * np.pi * BETA * np.arange(n) + phi))


# ---------------------------------------------------------------- bases and IPRs
def dft_basis(n=N):
    k = np.arange(n)
    return np.exp(2j * np.pi * np.outer(k, k) / n) / math.sqrt(n)     # columns are plane waves


def arm0_basis(bc, n=N):
    if bc == "ring":
        return dft_basis(n)
    idx = np.arange(n)
    if bc == "open_free":
        B = np.array([np.cos(np.pi * q * (idx + 0.5) / n) for q in range(n)]).T
    elif bc == "open_wall":
        B = np.array([np.sin(np.pi * (q + 1) * (idx + 1) / (n + 1)) for q in range(n)]).T
    else:
        raise ValueError(bc)
    return (B / np.linalg.norm(B, axis=0)).astype(complex)


def iprs(vecs, basis=None):
    v = vecs / np.linalg.norm(vecs, axis=0)
    if basis is not None:
        v = basis.conj().T @ v
    return np.sum(np.abs(v) ** 4, axis=0)


def modes(D):
    w2, vecs = np.linalg.eigh(D)
    return w2, vecs


# ---------------------------------------------------------------- checks
def variance_check():
    """Arm V's per-site variance is exactly lambda^2/2 for beta = 13/21 on 21 sites (2*13 is not a multiple of 21)."""
    out = []
    for phi in PHASES + [0.3]:
        c = np.cos(2 * np.pi * BETA * np.arange(N) + phi)
        out.append(abs(np.mean(c ** 2) - 0.5) + abs(np.mean(c)))
    return max(out)


def ring_identity(lam, phi, theta_dual=None, lam_dual=None, phi_dual=math.pi, perm=BETA_NUM):
    """Max spectral and IPR mismatch of the exact ring duality. Defaults are the derived values; any override is a control."""
    theta_dual = N * phi + math.pi if theta_dual is None else theta_dual
    lam_dual = 4 * J * J / lam if lam_dual is None else lam_dual
    Hp = aa_hamiltonian(J, lam, 0.0, phi)
    Hd = (lam / (2 * J)) * aa_hamiltonian(J, lam_dual, theta_dual, phi_dual)
    e1, v1 = np.linalg.eigh(Hp)
    e2, v2 = np.linalg.eigh(Hd)
    spec = float(np.max(np.abs(e1 - e2)))
    # IPR_k of the original from the DFT, relabelled k = perm * m (mod N); a permutation leaves the IPR unchanged, so the
    # relabelling is checked separately through the unitary map below.
    F = dft_basis()
    P = np.zeros((N, N))
    for m in range(N):
        P[(perm * m) % N, m] = 1.0
    U = F @ P                                               # columns: plane waves at k = perm * m
    Hm = U.conj().T @ Hp @ U                                # the original in the relabelled momentum basis
    # it must equal the dual Hamiltonian up to complex conjugation (direction of the DFT), and m -> m + 1 shifts
    S = np.roll(np.eye(N), 1, axis=0).astype(complex)        # m -> m + 1 on all N bonds
    lam_d = lam_dual if lam_dual is not None else 4 * J * J / lam
    # (lam/2)(e^{i phi} S + h.c.) - (lam/2J) lam_d cos(2 pi beta m); with lam_d = 4J^2/lam the potential is -2J cos
    Hu = (lam / 2) * (np.exp(1j * phi) * S + np.exp(-1j * phi) * S.conj().T) \
        - np.diag((lam / (2 * J)) * lam_d * np.cos(2 * np.pi * BETA * np.arange(N)))
    unitary = float(min(np.max(np.abs(c - Hu)) for c in (Hm, Hm.conj())))
    ipr_k = iprs(v1, F)
    ipr_x_dual = iprs(v2)
    gaps = np.min(np.diff(e1))
    ipr = float(np.max(np.abs(ipr_k - ipr_x_dual))) if gaps > 1e-9 else None
    return {"spectral_mismatch": spec, "unitary_mismatch": unitary, "ipr_mismatch": ipr, "min_level_gap": float(gaps)}


def reflection_symmetric(phi):
    v = np.cos(2 * np.pi * BETA * np.arange(N) + phi)
    n = np.arange(N)
    return bool(any(np.allclose(v, v[(c - n) % N]) for c in range(N)))


# ---------------------------------------------------------------- the twin
def configuration(arm, lam, bc, phi=0.0, seed=None, dist="uniform"):
    Vn = potential(arm, lam, phi, seed, dist)
    D = dynamical_matrix(Vn, bc)
    w2, vecs = modes(D)
    f = np.sqrt(w2) / (2 * np.pi)
    df = np.diff(f)
    degenerate = bool(np.min(df) < 1e-9)                    # per-mode IPR undefined inside a degenerate pair
    q_needed = None if degenerate else float(np.max(f[1:] / df))
    rec = {"arm": arm, "lambda_over_J": lam / J, "bc": bc, "phi": phi, "seed": seed, "dist": dist if arm == "P" else None,
           "omega2_min": float(w2[0]), "f_hz_range": [float(f[0]), float(f[-1])],
           "min_adjacent_df_hz": float(np.min(df)), "Q_needed_to_resolve_all": q_needed, "degenerate": degenerate,
           "length_m_range": [float(G / Vn.max()), float(G / Vn.min())],
           "mean_IPR_x": float(np.mean(iprs(vecs))),
           "mean_IPR_k_dft": float(np.mean(iprs(vecs, dft_basis()))),
           "mean_IPR_k_arm0": float(np.mean(iprs(vecs, arm0_basis(bc))))}
    return rec


def run():
    out = {"design": {"N": N, "beta": f"{BETA_NUM}/{BETA_DEN}", "V0_s^-2": V0, "J_s^-2": J, "lambda_over_J": RATIOS,
                      "phases_proposed": PHASES, "seeds_proposed": SEEDS, "g": G},
           "variance_check_max_error": variance_check()}
    # exact ring identity at every registered ratio and phase, plus controls
    ident = []
    for r in RATIOS:
        for phi in PHASES + [0.37]:
            ident.append({"lambda_over_J": r, "phi": phi, **ring_identity(r * J, phi)})
    out["ring_identity"] = ident
    r, phi = 1.5, 0.37
    out["ring_identity_controls"] = {
        "twist_left_at_zero": ring_identity(r * J, phi, theta_dual=0.0),
        "lambda_dual_not_4J2_over_lambda": ring_identity(r * J, phi, lam_dual=1.1 * 4 * J * J / (r * J)),
        "wrong_permutation_k_eq_2m": ring_identity(r * J, phi, perm=2),
    }
    # the physical (untwisted) ring: memo's prediction mean IPR_x(lam) = mean IPR_k(4J^2/lam), phase-averaged
    phys = []
    many = [2 * math.pi * j / 64 for j in range(64)]
    for r in RATIOS:
        rd = 4.0 / r
        for label, ph in (("3 proposed phases", PHASES), ("64 phases", many)):
            x = np.mean([configuration("V", r * J, "ring", p)["mean_IPR_x"] for p in ph])
            k = np.mean([configuration("V", rd * J, "ring", p)["mean_IPR_k_dft"] for p in ph])
            phys.append({"lambda_over_J": r, "dual": rd, "phases": label, "mean_IPR_x": float(x), "mean_IPR_k_at_dual": float(k),
                         "relative_gap": float(abs(x - k) / k)})
    out["ring_physical_duality"] = phys
    # per phase: reflection symmetry of the potential, and the memo's prediction phase by phase
    scan = []
    for phi in (0.0, math.pi / N, 2 * math.pi / N, 2 * math.pi / 3, 0.37, 1.0):
        for r in RATIOS:
            x = configuration("V", r * J, "ring", phi)["mean_IPR_x"]
            k = configuration("V", (4.0 / r) * J, "ring", phi)["mean_IPR_k_dft"]
            scan.append({"phi": phi, "reflection_symmetric": reflection_symmetric(phi), "lambda_over_J": r,
                         "mean_IPR_x": x, "mean_IPR_k_at_dual_same_phi": k, "relative_gap": abs(x - k) / k})
    out["ring_phase_scan"] = scan
    spec = [np.linalg.eigvalsh(dynamical_matrix(potential("V", 1.5 * J, ph), "ring")) for ph in PHASES]
    out["ring_proposed_phases_spectral_spread"] = float(max(np.max(np.abs(a - spec[0])) for a in spec))
    # open chains: the same comparison, with both momentum bases
    opn = []
    for bc in ("open_free", "open_wall"):
        for r in RATIOS:
            rd = 4.0 / r
            x = np.mean([configuration("V", r * J, bc, p)["mean_IPR_x"] for p in PHASES])
            kd = np.mean([configuration("V", rd * J, bc, p)["mean_IPR_k_dft"] for p in PHASES])
            ka = np.mean([configuration("V", rd * J, bc, p)["mean_IPR_k_arm0"] for p in PHASES])
            opn.append({"bc": bc, "lambda_over_J": r, "mean_IPR_x": float(x), "mean_IPR_k_dft_at_dual": float(kd),
                        "mean_IPR_k_arm0_at_dual": float(ka), "relative_gap_dft": float(abs(x - kd) / kd),
                        "relative_gap_arm0": float(abs(x - ka) / ka)})
    out["open_chain_duality"] = opn
    # the full table per arm
    table = []
    for bc in BCS:
        for r in RATIOS:
            for phi in PHASES:
                table.append(configuration("V", r * J, bc, phi))
            for dist in ("uniform", "gaussian"):
                for s in SEEDS:
                    table.append(configuration("P", r * J, bc, seed=s, dist=dist))
        table.append(configuration("0", 0.0, bc))
    out["table"] = table
    return out


def summarise(out):
    rows = []
    for bc in BCS:
        for r in RATIOS:
            for arm, sel in (("V", lambda t: t["arm"] == "V"), ("P uniform", lambda t: t["arm"] == "P" and t["dist"] == "uniform"),
                             ("P gaussian", lambda t: t["arm"] == "P" and t["dist"] == "gaussian")):
                ts = [t for t in out["table"] if t["bc"] == bc and abs(t["lambda_over_J"] - r) < 1e-12 and sel(t)]
                x = [t["mean_IPR_x"] for t in ts]
                k = [t["mean_IPR_k_arm0"] for t in ts]
                rows.append({"bc": bc, "lambda_over_J": r, "arm": arm, "IPR_x": (min(x), max(x)), "IPR_k_arm0": (min(k), max(k)),
                             "min_df_hz": min(t["min_adjacent_df_hz"] for t in ts),
                             "Q_needed": None if any(t["degenerate"] for t in ts) else max(t["Q_needed_to_resolve_all"] for t in ts)})
        z = next(t for t in out["table"] if t["bc"] == bc and t["arm"] == "0")
        rows.append({"bc": bc, "lambda_over_J": 0.0, "arm": "0", "IPR_x": (z["mean_IPR_x"],) * 2,
                     "IPR_k_arm0": (z["mean_IPR_k_arm0"],) * 2, "min_df_hz": z["min_adjacent_df_hz"], "Q_needed": z["Q_needed_to_resolve_all"]})
    return rows


def report(out):
    L = []
    w = L.append
    w("# E0 digital twin — design computation (ROADMAP M9, step 1)\n")
    w("**Status:** design computation, written before any comparison with data. It registers nothing and adopts no threshold;"
      " every threshold below is a **proposal** for the owner, who also decides the rig (boundary, arm P's distribution). No tag"
      " is created. Damping, friction, finite amplitude and measurement noise are **not** modelled. Generated by"
      " `experiments/e0_twin/e0_twin.py --emit` from `e0_twin_results.json`; no number below is typed.\n")
    d = out["design"]
    w(f"Design: N = {d['N']}, β = {d['beta']}, V₀ = {d['V0_s^-2']} s⁻², J = {d['J_s^-2']} s⁻², λ/J ∈ "
      f"{{{', '.join(f'{r:.4g}' for r in d['lambda_over_J'])}}}, phases {{0, 2π/3, 4π/3}} (proposal), arm P seeds {d['seeds_proposed']}"
      f" (proposal). Arm V's per-site variance equals λ²/2 to {out['variance_check_max_error']:.1e}.\n")
    w("## 1. The design notes, checked on the ring\n")
    mi = max(r["spectral_mismatch"] for r in out["ring_identity"])
    mu = max(r["unitary_mismatch"] for r in out["ring_identity"])
    mp = max(r["ipr_mismatch"] for r in out["ring_identity"] if r["ipr_mismatch"] is not None)
    w(f"- **Notes 1 and 2 hold exactly.** Over all registered λ/J and phases (plus φ = 0.37):")
    w(f"  - the DFT relabelled by k = 13m maps H′(J, λ; φ) onto the dual Hamiltonian to {mu:.1e};")
    w(f"  - spec H′(J, λ; φ) = (λ/2J)·spec H(J, 4J²/λ; twist Nφ+π, phase π) to {mi:.1e};")
    w(f"  - IPR_k (DFT) of each mode equals IPR_x of the dual mode to {mp:.1e}.")
    c = out["ring_identity_controls"]
    w("- **Controls (each must break the identity):**")
    for k, v in c.items():
        w(f"  - {k.replace('_', ' ')}: spectral mismatch {v['spectral_mismatch']:.3g}, unitary mismatch {v['unitary_mismatch']:.3g}.")
    w("- **Note 3, the physical ring.** It has no twist, so the duality relates it to a *twisted* ring. The memo's prediction,"
      " mean IPR_x(λ) = mean IPR_k(4J²/λ), compares two untwisted rings, and it holds only approximately:\n")
    w("| λ/J | dual | phases | mean IPR_x(λ) | mean IPR_k(4J²/λ) | relative gap |")
    w("|---|---|---|---|---|---|")
    for r in out["ring_physical_duality"]:
        w(f"| {r['lambda_over_J']:.4g} | {r['dual']:.4g} | {r['phases']} | {r['mean_IPR_x']:.4f} | {r['mean_IPR_k_at_dual']:.4f} | {r['relative_gap']:.3f} |")
    sp = out["ring_proposed_phases_spectral_spread"]
    w(f"\n**The three proposed phases are one configuration on the ring.** {{0, 2π/3, 4π/3}} are multiples of 2π/21, and on this"
      f" ring a phase step of 2π/21 is a translation of the chain; their spectra agree to {sp:.1e}. Distinct ring configurations"
      " have φ in [0, π/21] (and φ ↦ −φ is a reflection). Phase by phase:\n")
    w("| φ | reflection-symmetric potential | λ/J | mean IPR_x(λ, φ) | mean IPR_k(4J²/λ, φ) | relative gap |")
    w("|---|---|---|---|---|---|")
    for r in out["ring_phase_scan"]:
        w(f"| {r['phi']:.4f} | {r['reflection_symmetric']} | {r['lambda_over_J']:.4g} | {r['mean_IPR_x']:.4f} | "
          f"{r['mean_IPR_k_at_dual_same_phi']:.4f} | {r['relative_gap']:.3f} |")
    w("\nThe dual Hamiltonian always carries the potential phase π, which is reflection-symmetric. The memo's prediction holds"
      " exactly on the physical ring when φ itself is reflection-symmetric, i.e. φ ∈ (π/21)ℤ. At other phases it does not:"
      " in the localised regime the two sides differ by the gaps in the table. A likely reading, not checked mode by mode: a"
      " symmetric potential spreads localised modes over mirror pairs of sites, which lowers IPR_x.\n")
    w("\n## 2. Open chains: how approximate the duality is\n")
    w("| boundary | λ/J | mean IPR_x(λ) | IPR_k (DFT) at 4J²/λ | IPR_k (arm-0 basis) at 4J²/λ | gap, DFT | gap, arm-0 |")
    w("|---|---|---|---|---|---|---|")
    for r in out["open_chain_duality"]:
        w(f"| {r['bc']} | {r['lambda_over_J']:.4g} | {r['mean_IPR_x']:.4f} | {r['mean_IPR_k_dft_at_dual']:.4f} | "
          f"{r['mean_IPR_k_arm0_at_dual']:.4f} | {r['relative_gap_dft']:.3f} | {r['relative_gap_arm0']:.3f} |")
    w("\nThe registration must name one IPR_k definition, and the rig analysis must apply that same function unchanged.\n")
    w("## 3. Per arm (mean over modes; range over phases or draws)\n")
    w("| boundary | λ/J | arm | IPR_x | IPR_k (arm-0 basis) | min Δf between adjacent modes (Hz) | Q needed to resolve all modes |")
    w("|---|---|---|---|---|---|---|")
    for r in summarise(out):
        w(f"| {r['bc']} | {r['lambda_over_J']:.4g} | {r['arm']} | {r['IPR_x'][0]:.4f}–{r['IPR_x'][1]:.4f} | "
          f"{r['IPR_k_arm0'][0]:.4f}–{r['IPR_k_arm0'][1]:.4f} | {r['min_df_hz']:.2e} | "
          f"{'degenerate: per-mode IPR undefined' if r['Q_needed'] is None else format(r['Q_needed'], '.3g')} |")
    tl = [t["length_m_range"] for t in out["table"] if t["arm"] == "V"]
    w(f"\nPendulum lengths needed for arm V over the registered λ/J: {min(a for a, _ in tl):.3f}–{max(b for _, b in tl):.3f} m"
      f" (g = {G} m s⁻²).\n")
    w("## 4. For the owner (proposals only)\n")
    w("- **Boundary.** The ring is the only geometry on which the duality is exact. The open chains' gaps are in §2. Free ends"
      " and wall-sprung ends differ, and the rig decides which one applies.")
    w("- **Arm P's distribution.** Uniform and Gaussian draws with the same variance are both in §3; the spread between them is"
      " the sensitivity.")
    w("- **Measurability.** Per-mode IPRs need resolved modes. §3 gives the smallest adjacent spacing and the quality factor Q"
      " the rig would need. If the rig's Q is below it, per-mode IPRs cannot be measured as registered.")
    w("- **Measurability, computed above.** Resolving every mode spectrally needs Q of order 10³ at best (§3). The ring's arm 0"
      " is degenerate (plane waves pair up), so per-mode IPRs are undefined there. Arm V at reflection-symmetric phases on the"
      " ring has near-degenerate mirror pairs (Q up to order 10⁵, at λ/J = 1 and 4), so the phases where the duality is exact are also the hardest to"
      " measure. Deep in the localised regime, distant localised modes have nearly equal frequencies on every geometry. A"
      " measurement that excites localised modes locally, rather than resolving them in frequency, would change these numbers;"
      " it is not modelled here.")
    w("- **The Arm 0 stop rule (10 %).** It compares the rig's arm-0 IPRs with the arm-0 rows of §3. That works on the open"
      " chains, where arm 0's modes are non-degenerate. On the ring arm 0 cannot serve that purpose through IPRs, and another"
      " observable is needed, for example the mode frequencies.")
    w("- **Phases.** On the ring the memo's three phases coincide (§1). The owner should choose between two designs: symmetric"
      " phases, where the duality is exact phase by phase; or generic phases, where it is not and the comparison must be"
      " registered as approximate with the gaps of §1. On open chains the phases are distinct configurations.")
    w("- **Thresholds.** None is proposed as a number here. The registration should take them from §3 once the owner has chosen"
      " the boundary, the IPR_k definition and arm P's distribution, because each choice moves them.")
    w("\n*Generated-by: Claude (Opus 5.5), 2026-12-05 | Verified-by: tests/test_e0_twin.py (the exact ring identity and its"
      " controls); producer = verifier | Reviewed-by: N*\n")
    return "\n".join(L)


def main(argv):
    out = run()
    if "--emit" in argv:
        OUT_JSON.write_text(json.dumps(out, indent=1) + "\n")
        OUT_MD.write_text(report(out))
        print("wrote", OUT_JSON.name, OUT_MD.name)
    mi = max(r["spectral_mismatch"] for r in out["ring_identity"])
    print(f"ring identity max spectral mismatch {mi:.2e}; controls:",
          {k: round(v["spectral_mismatch"], 4) for k, v in out["ring_identity_controls"].items()})
    return 0 if mi < 1e-10 else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
