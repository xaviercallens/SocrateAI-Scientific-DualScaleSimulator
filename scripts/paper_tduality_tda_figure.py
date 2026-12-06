#!/usr/bin/env python3
"""TDA Mapper figure for papers/T-dulaity alone/T_duality_Alone.tex (v3.0, 2026-12-06).

Owner decision (2026-12-06): restore a TDA figure, regenerated from seed 0 of the pre-registered
re-run (tag prereg-tda-mapper-rerun-v1, outputs in experiments/tda_mapper_rerun_v1/, commit 9240371).

This script only redraws the committed graph JSON; it computes nothing new. It does not reuse the
PNG written by scripts/tda_mapper.py, because that figure carries a hard-coded title
"Lean 4 Tadpole Anomaly: 0 (Certified)" (withdrawn; see PREREG O2 and DATA_ERRATA.md).
The layout uses networkx spring_layout with seed 42, as in scripts/tda_mapper.py.

Run from the repository root:  python3 scripts/paper_tduality_tda_figure.py
"""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import networkx as nx  # noqa: E402

matplotlib.rcParams["pdf.fonttype"] = 42  # TrueType, no Type 3 fonts
matplotlib.rcParams["ps.fonttype"] = 42
matplotlib.rcParams["font.size"] = 9

SRC = os.path.join("experiments", "tda_mapper_rerun_v1", "runs", "seed0", "tda_mapper_skeleton.json")
OUT_DIR = os.path.join("papers", "T-dulaity alone", "figures")
OUT_BASE = os.path.join(OUT_DIR, "figure_tda_mapper_seed0")

# Threshold labels of scripts/tda_mapper.py (not defect identifications).
COLORS = {"CosmicString": "#3b6ea8", "DomainWall": "#d08a2e", "AttractorVacuum": "#4a9a5b"}


def main() -> None:
    with open(SRC) as fh:
        data = json.load(fh)
    s = data["summary"]

    g = nx.Graph()
    for n in data["nodes"]:
        g.add_node(n["id"], cls=n["class"], size=n["size"])
    for e in data["edges"]:
        g.add_edge(e["source"], e["target"], weight=e["weight"])

    # Consistency with the summary the paper cites (fail loudly rather than draw a different graph).
    assert g.number_of_nodes() == s["num_nodes"], "node count differs from summary"
    assert g.number_of_edges() == s["num_edges"], "edge count differs from summary"
    assert nx.number_connected_components(g) == s["num_connected_components"], "components differ"
    for cls, count in s["classes"].items():
        assert sum(1 for _, d in g.nodes(data=True) if d["cls"] == cls) == count, cls

    pos = nx.spring_layout(g, seed=42)
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    nx.draw_networkx_edges(g, pos, ax=ax, width=0.4, alpha=0.35, edge_color="#777777")
    for cls, color in COLORS.items():
        nodes = [v for v, d in g.nodes(data=True) if d["cls"] == cls]
        sizes = [8.0 + 2.0 * g.nodes[v]["size"] ** 0.5 for v in nodes]
        nx.draw_networkx_nodes(g, pos, nodelist=nodes, node_size=sizes, node_color=color, ax=ax,
                               linewidths=0.3, edgecolors="white",
                               label=f'label "{cls}" ({len(nodes)} nodes)')
    ax.set_axis_off()
    ax.legend(loc="lower left", frameon=False, fontsize=8)
    ax.set_title(
        f"Mapper graph, seed 0: {s['num_nodes']} nodes, {s['num_edges']} edges, "
        f"{s['num_connected_components']} components, cycle rank {s['betti_1_cycles']}",
        fontsize=9,
    )
    fig.tight_layout()
    os.makedirs(OUT_DIR, exist_ok=True)
    fig.savefig(OUT_BASE + ".pdf")
    fig.savefig(OUT_BASE + ".png", dpi=200)
    print("wrote", OUT_BASE + ".pdf", OUT_BASE + ".png")


if __name__ == "__main__":
    main()
