#!/usr/bin/env python3
"""Figure for papers/T-dulaity alone/T_duality_Alone.tex (v3.0, 2026-12-06).

Replaces figure_three_frontier_loops.{pdf,png}, which was produced by
scripts/frontier_loops_simulation.py and mixed computed panels with an algebraic
bounce ansatz (panel e), a hand-coded 5-node "Mapper" graph (panel d) and a
by-construction c(N) line (panel f). See Appendix A of the paper.

This script draws ONLY committed simulator output; it computes nothing new:
  (a) swampland_geodesic_telemetry.csv   (Rust RK4 geodesic, commit 91058d5)
  (b) tachyon_condensation_telemetry.csv (Rust lattice integrator, commit c214e73)
  (c) vacuum_decay_cdl_telemetry.csv     (Rust flat-space shooting, commit c214e73)

Run from the repository root:  python3 scripts/paper_tduality_frontier_figure.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

matplotlib.rcParams["pdf.fonttype"] = 42  # TrueType, no Type 3 fonts
matplotlib.rcParams["ps.fonttype"] = 42
matplotlib.rcParams["font.size"] = 9

OUT_DIR = os.path.join("papers", "T-dulaity alone", "figures")
OUT_BASE = os.path.join(OUT_DIR, "figure_frontier_numerics")


def main() -> None:
    sdc = pd.read_csv("swampland_geodesic_telemetry.csv")
    tach = pd.read_csv("tachyon_condensation_telemetry.csv")
    cdl = pd.read_csv("vacuum_decay_cdl_telemetry.csv")

    fig, axes = plt.subplots(1, 3, figsize=(12.0, 3.6))

    ax = axes[0]
    ax.semilogy(sdc["delta_d"], sdc["min_mass_gap"], lw=2.0, label="lightest tower mass (computed)")
    ax.semilogy(sdc["delta_d"], sdc["theoretical_bound"], ls="--", lw=1.2,
                label=r"$M_0\,e^{-\Delta d/\sqrt{2}}$")
    ax.set_xlabel(r"geodesic distance $\Delta d$")
    ax.set_ylabel("mass (units of $M_0$)")
    ax.set_title("(a) geodesic flow and lightest tower mass")
    ax.legend(fontsize=7.5)
    ax.grid(True, ls=":", alpha=0.5)

    ax = axes[1]
    times = sorted(tach["t"].unique())
    for t in times[:: max(1, len(times) // 5)]:
        snap = tach[tach["t"] == t]
        ax.plot(snap["x"], snap["tachyon_field"], lw=1.2, label=f"t = {t:g}")
    ax.set_xlabel("x")
    ax.set_ylabel("T(x, t)")
    ax.set_title("(b) tachyon roll-down (seed 42)")
    ax.legend(fontsize=7, ncol=2)
    ax.grid(True, ls=":", alpha=0.5)

    ax = axes[2]
    ax.plot(cdl["rho"], cdl["phi"], lw=2.0, label=r"$\phi(\rho)$ (shooting)")
    ax.axhline(0.0, color="gray", ls="--", lw=1.0, label=r"$\phi_{\rm false}=0$")
    ax.set_xlabel(r"Euclidean radius $\rho$")
    ax.set_ylabel(r"$\phi$")
    ax.set_title("(c) flat-space Coleman bounce")
    ax.legend(fontsize=7.5)
    ax.grid(True, ls=":", alpha=0.5)

    fig.tight_layout()
    os.makedirs(OUT_DIR, exist_ok=True)
    fig.savefig(OUT_BASE + ".pdf")
    fig.savefig(OUT_BASE + ".png", dpi=200)
    print("wrote", OUT_BASE + ".pdf", OUT_BASE + ".png")


if __name__ == "__main__":
    main()
