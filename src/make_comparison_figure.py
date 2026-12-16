"""Generate publication-grade side-by-side comparison figure:
   Left:  M. Li (Sep 2026, arXiv:2609.22693) tilted-strip benchmark  R = 0.000127349686
   Right: Our New Certified World Record (cpp_N11_B8_t3_g2431_0)     R = 0.000007260056 (17.54x smaller!)
"""

from __future__ import annotations

import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.audit_record import load_spec_from_json


def draw_baseline(ax, base_json: dict) -> None:
    color_map = {"H": "#cfe3f2", "L": "#f6d7b0"}
    for tri in base_json["triangles"]:
        pts = tri["vertices_float"]
        lvl = tri["level"]
        ax.add_patch(Polygon(pts, closed=True, facecolor=color_map[lvl], edgecolor="#1b3042", linewidth=1.6))
        cx = sum(p[0] for p in pts) / 3.0
        cy = sum(p[1] for p in pts) / 3.0
        ax.text(cx, cy, f"{tri['name']}:{lvl}", ha="center", va="center", fontsize=9.5, weight="bold", color="#102030")
    t_nodes = {"R", "U1", "U2"}
    for nm, nd in base_json["nodes"].items():
        x, y = nd["x_float"], nd["y_float"]
        is_t = nm in t_nodes
        ax.plot(x, y, "o", markersize=6.5 if is_t else 4.8, color="#c0392b" if is_t else "#1b3042", zorder=5)
        dx = -0.03 if x < 0.05 else (0.03 if x > 0.95 else 0.0)
        dy = -0.038 if y < 0.05 else (0.035 if y > 0.95 else 0.032)
        if nm == "R":
            dx, dy = 0.035, 0.0
        ax.text(x + dx, y + dy, nm, ha="center", va="center", fontsize=9, color="#c0392b" if is_t else "#1b3042")
    ax.set_xlim(-0.08, 1.08)
    ax.set_ylim(-0.09, 1.08)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(
        "Previous Best: Tilted-Strip 7+2 (M. Li, Sep 2026)\n"
        "R = 0.000127349686... (deg-4 algebraic, 5H + 4L)\n"
        "Layer N=11 (b=4, t=3, j=0) | Separable chord EF",
        fontsize=10.5,
        pad=10,
    )


def draw_champion(ax, cert_json: dict) -> None:
    spec = load_spec_from_json(cert_json)
    u_fl = np.array([float(s) for s in cert_json["u_exact_35dps"]], dtype=np.float64)
    coords = spec.eval_coords_float(u_fl)
    patterns = cert_json["area_pattern"]
    color_map = {"H": "#cfe3f2", "L": "#f6d7b0"}
    for idx, (i, j, k) in enumerate(spec.triangles):
        pts = [coords[i], coords[j], coords[k]]
        lvl = patterns[idx]
        ax.add_patch(Polygon(pts, closed=True, facecolor=color_map[lvl], edgecolor="#1b3042", linewidth=1.6))
        cx = (pts[0][0] + pts[1][0] + pts[2][0]) / 3.0
        cy = (pts[0][1] + pts[1][1] + pts[2][1]) / 3.0
        ax.text(cx, cy, f"T{idx+1}:{lvl}", ha="center", va="center", fontsize=9.5, weight="bold", color="#102030")
    t_nodes = {8, 9, 10}
    for idx, nd in enumerate(spec.nodes):
        x, y = coords[idx]
        is_t = idx in t_nodes
        ax.plot(x, y, "o", markersize=6.5 if is_t else 4.8, color="#c0392b" if is_t else "#1b3042", zorder=5)
        dx = -0.032 if x < 0.05 else (0.032 if x > 0.95 else 0.0)
        dy = -0.038 if y < 0.05 else (0.035 if y > 0.95 else 0.032)
        if idx == 8:
            dx, dy = 0.035, 0.015
        elif idx == 9:
            dx, dy = 0.03, -0.025
        ax.text(x + dx, y + dy, nd.name, ha="center", va="center", fontsize=9, color="#c0392b" if is_t else "#1b3042")
    ax.set_xlim(-0.08, 1.08)
    ax.set_ylim(-0.09, 1.08)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(
        "NEW WORLD RECORD: Primitive 4-Side Nested-T (Dec 2026)\n"
        "R = 0.000007260056... (deg-15 algebraic, 5H + 4L)\n"
        "Layer N=11 (b=4, t=3, j=0) | 17.54x SMALLER!",
        fontsize=10.5,
        color="#8b0000",
        weight="bold",
        pad=10,
    )


def main() -> None:
    out_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "results"))
    with open(os.path.join(out_dir, "baseline_n9_tilted_strip.json"), "r", encoding="utf-8") as fh:
        base_json = json.load(fh)
    with open(os.path.join(out_dir, "EXACT_ALGEBRAIC_CERTIFICATE_DEG15_7p26e-6.json"), "r", encoding="utf-8") as fh:
        cert_json = json.load(fh)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 7.6), dpi=180)
    draw_baseline(ax1, base_json)
    draw_champion(ax2, cert_json)
    fig.suptitle(
        "Quantitative Monsky Problem (n = 9): 17.54x World-Record Improvement (Exact Algebraic Certified)",
        fontsize=13.5,
        weight="bold",
        y=0.98,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig_path = os.path.join(out_dir, "figures", "world_record_comparison.png")
    fig.savefig(fig_path, dpi=180)
    plt.close(fig)
    print("Saved comparison figure ->", fig_path)


if __name__ == "__main__":
    main()
