"""Exact algebraic reproduction and certification of arXiv:2609.22693 baselines.

Certifies all three exact constructions from M. Li (2026), arXiv:2609.22693:
  1. n = 5 exact optimum: Delta(5) = (5*sqrt(5) - 11)/8
  2. n = 7 exact optimum: Delta(7) = r_7 (unique root of Q_7 in (0, 1/4900))
  3. n = 9 tilted-strip benchmark: r_9 = r_tilt = 0.0001273496861283553341237...
     (unique root of 4864 r^4 - 824 r^3 - 18804 r^2 - 7850 r + 1 in (0.000127, 0.000128))

Also produces an exact rational witness (Fraction coordinates) matching r_9 to 18+
digits, exports certified baseline JSON, and plots the verified n=9 dissection.
"""

from __future__ import annotations

import json
import os
import sys
from fractions import Fraction
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import mpmath as mp

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.verifier import (
    NFElement,
    R9_ISOLATING_INTERVAL,
    R9_POLY_COEFFS_ASC,
    RealNumberField,
    VerificationReport,
    verify_exact_algebraic,
    verify_exact_rational,
    verify_float_fast,
    verify_mpmath,
)


def _lerp_pt(
    o: Tuple[NFElement, NFElement],
    p: Tuple[NFElement, NFElement],
    rho: NFElement,
) -> Tuple[NFElement, NFElement]:
    return (o[0] + rho * (p[0] - o[0]), o[1] + rho * (p[1] - o[1]))


def certify_n5_baseline() -> Tuple[RealNumberField, List[Tuple[Tuple[NFElement, NFElement], ...]], VerificationReport]:
    """Exact algebraic certification of n=5 global optimum Delta(5) = (5*sqrt(5)-11)/8."""
    nf = RealNumberField([1, -3, 1], Fraction(3, 10), Fraction(4, 10))
    tau = nf.generator()
    z, one, two = nf.rational(0), nf.rational(1), nf.rational(2)
    A, B, C, D = (z, z), (one, z), (one, one), (z, one)
    E = (one, tau)
    P = (tau, (one + tau * tau) / two)
    tris = [(D, A, P), (D, C, P), (C, E, P), (A, E, P), (A, B, E)]
    rep = verify_exact_algebraic(tris, nf, expected_n=5, display_dps=35)
    assert rep.valid and rep.certified, rep.summary()
    return nf, tris, rep


def certify_n7_baseline() -> Tuple[RealNumberField, List[Tuple[Tuple[NFElement, NFElement], ...]], VerificationReport]:
    """Exact algebraic certification of n=7 global optimum Delta(7) = r_7."""
    # Q_7(r) = 864 r^4 + 2160 r^3 - 6060 r^2 + 4972 r - 1
    nf = RealNumberField(
        [-1, 4972, -6060, 2160, 864],
        Fraction(201, 10**6),
        Fraction(202, 10**6),
    )
    r = nf.generator()
    z, one, two = nf.rational(0), nf.rational(1), nf.rational(2)
    H = (one + nf.rational(3) * r) / nf.rational(7)
    L = (one - nf.rational(4) * r) / nf.rational(7)
    c = H

    P = (z, z)
    Q = (one, z)
    T = (one, one)
    S = (z, one)
    Rc = (one, one - two * c)
    C_val = one / (nf.rational(4) * c)
    O = (two * C_val, z)

    signs = [-1, +1, -1, +1, +1, -1]
    area_seq = [H, L, H, L, L, H]

    B_cur = P
    U_cur = S
    q_cur = C_val
    tris: List[Tuple[Tuple[NFElement, NFElement], ...]] = []
    for s_i, a_i in zip(signs, area_seq):
        q_next = q_cur - a_i
        rho = q_next / q_cur
        if s_i == -1:
            B_next = _lerp_pt(O, B_cur, rho)
            tris.append((B_cur, B_next, U_cur))
            B_cur = B_next
        else:
            U_next = _lerp_pt(O, U_cur, rho)
            tris.append((B_cur, U_next, U_cur))
            U_cur = U_next
        q_cur = q_next

    # Exact algebraic closure identity check!
    assert B_cur == Q, f"n=7 lower rail failed to close: {B_cur} != {Q}"
    assert U_cur == Rc, f"n=7 upper rail failed to close: {U_cur} != {Rc}"

    # Add upper-right cap triangle
    tris.append((S, Rc, T))

    rep = verify_exact_algebraic(tris, nf, expected_n=7, display_dps=35)
    assert rep.valid and rep.certified, rep.summary()
    assert rep.area_range == r, "n=7 certified area range must equal r_7 identically"
    return nf, tris, rep


def certify_n9_tilted_strip() -> Dict:
    """Exact algebraic + mpmath + rational-witness certification of n=9 r_tilt baseline."""
    nf = RealNumberField(
        R9_POLY_COEFFS_ASC,
        R9_ISOLATING_INTERVAL[0],
        R9_ISOLATING_INTERVAL[1],
    )
    r = nf.generator()
    z, one, two = nf.rational(0), nf.rational(1), nf.rational(2)

    H = (one + nf.rational(4) * r) / nf.rational(9)
    L = (one - nf.rational(5) * r) / nf.rational(9)
    c = H
    e = one - two * H
    f = one - two * L

    P = (z, z)
    Q = (one, z)
    T = (one, one)
    S = (z, one)
    E = (e, z)
    F = (f, one)

    Y = one - (two * c) / f
    R = (e + (f - e) * Y, Y)

    D_val = e - f + (f * f) / (two * c)
    C_val = D_val / two
    O = (D_val, z)

    signs = [-1, +1, -1, +1, +1, -1]
    area_seq = [H, L, H, L, L, H]
    tri_names = ["a1", "a2", "a3", "a4", "a5", "a6"]

    B_nodes = [P]
    U_nodes = [S]
    B_cur = P
    U_cur = S
    q_cur = C_val
    tris: List[Tuple[Tuple[NFElement, NFElement], ...]] = []
    labels: List[str] = []
    expected_levels: List[str] = []

    for s_i, a_i, nm in zip(signs, area_seq, tri_names):
        q_next = q_cur - a_i
        rho = q_next / q_cur
        if s_i == -1:
            B_next = _lerp_pt(O, B_cur, rho)
            tris.append((B_cur, B_next, U_cur))
            B_cur = B_next
            B_nodes.append(B_cur)
        else:
            U_next = _lerp_pt(O, U_cur, rho)
            tris.append((B_cur, U_next, U_cur))
            U_cur = U_next
            U_nodes.append(U_cur)
        labels.append(nm)
        expected_levels.append("H" if a_i == H else "L")
        q_cur = q_next

    # Exact algebraic closure check in Q(r_9)!
    assert B_cur == E, f"n=9 lower rail failed to close at E: {B_cur} != {E}"
    assert U_cur == R, f"n=9 upper rail failed to close at R: {U_cur} != {R}"

    # Remaining 3 triangles: cap SFR (H), right strip b1=EQT (H), b2=ETF (L)
    tris.append((S, R, F))
    labels.append("cap")
    expected_levels.append("H")

    tris.append((E, Q, T))
    labels.append("b1")
    expected_levels.append("H")

    tris.append((E, T, F))
    labels.append("b2")
    expected_levels.append("L")

    # 1. Exact algebraic certification in Q(r_9)
    rep_alg = verify_exact_algebraic(tris, nf, expected_n=9, display_dps=35)
    assert rep_alg.valid and rep_alg.certified, rep_alg.summary()
    assert rep_alg.area_range == r, "Certified range must equal r_9 identically"
    assert rep_alg.beats_r9 is False, "Baseline equals r_9, so strictly beats_r9 must be False"
    for nm, lvl, area in zip(labels, expected_levels, rep_alg.areas):
        target = H if lvl == "H" else L
        assert area == target, f"Triangle {nm} area mismatch!"

    # Verify T-junction collinearities identically in Q(r_9):
    # R on EF, U1 and U2 on SR
    def orient(p, q, w):
        return (q[0] - p[0]) * (w[1] - p[1]) - (q[1] - p[1]) * (w[0] - p[0])

    assert orient(E, F, R) == z, "R not collinear with EF!"
    assert orient(S, R, U_nodes[1]) == z, "U1 not collinear with SR!"
    assert orient(S, R, U_nodes[2]) == z, "U2 not collinear with SR!"

    # 2. 80-digit mpmath independent cross-check
    mp_tris = [
        tuple((v[0].to_mpf(dps=90), v[1].to_mpf(dps=90)) for v in tri)
        for tri in tris
    ]
    rep_mp = verify_mpmath(mp_tris, expected_n=9, dps=80, tol_exp=-65)
    assert rep_mp.valid, rep_mp.summary()

    # 3. Fast float64 cross-check
    float_tris = [
        [(v[0].to_float(), v[1].to_float()) for v in tri]
        for tri in tris
    ]
    rep_fl = verify_float_fast(float_tris, expected_n=9, tol=1e-12)
    assert rep_fl.valid, rep_fl.summary()

    # 4. Construct an EXACT RATIONAL dissection witness via the 7 affine parameters
    # Parameters: e, f, lam_R (on EF), x_B1, x_B2 (on PQ), lam_U1, lam_U2 (on SR)
    scale = 10**18

    def round_nf(el: NFElement) -> Fraction:
        val = el.to_mpf(dps=40)
        return Fraction(int(mp.nint(val * scale)), scale)

    e_q = round_nf(e)
    f_q = round_nf(f)
    lam_R_q = round_nf(Y)  # Since y(E)=0, y(F)=1, R = (1-Y)*E + Y*F
    x_B1_q = round_nf(B_nodes[1][0])
    x_B2_q = round_nf(B_nodes[2][0])
    # For U1, U2 along S->R: U_k = (1 - lam_k)*S + lam_k*R => lam_k = (1 - y(U_k)) / (1 - Y)
    lam_U1_q = round_nf((one - U_nodes[1][1]) / (one - Y))
    lam_U2_q = round_nf((one - U_nodes[2][1]) / (one - Y))

    P_q = (Fraction(0), Fraction(0))
    Q_q = (Fraction(1), Fraction(0))
    T_q = (Fraction(1), Fraction(1))
    S_q = (Fraction(0), Fraction(1))
    E_q = (e_q, Fraction(0))
    F_q = (f_q, Fraction(1))
    R_q = (e_q + (f_q - e_q) * lam_R_q, lam_R_q)
    B1_q = (x_B1_q, Fraction(0))
    B2_q = (x_B2_q, Fraction(0))
    U1_q = (S_q[0] + lam_U1_q * (R_q[0] - S_q[0]), S_q[1] + lam_U1_q * (R_q[1] - S_q[1]))
    U2_q = (S_q[0] + lam_U2_q * (R_q[0] - S_q[0]), S_q[1] + lam_U2_q * (R_q[1] - S_q[1]))

    rat_tris = [
        (P_q, B1_q, S_q),
        (B1_q, U1_q, S_q),
        (B1_q, B2_q, U1_q),
        (B2_q, U2_q, U1_q),
        (B2_q, R_q, U2_q),
        (B2_q, E_q, R_q),
        (S_q, R_q, F_q),
        (E_q, Q_q, T_q),
        (E_q, T_q, F_q),
    ]
    rep_rat = verify_exact_rational(rat_tris, expected_n=9, display_dps=30)
    assert rep_rat.valid and rep_rat.certified, rep_rat.summary()
    assert rep_rat.beats_r9 is False  # Cannot beat optimal within same topology!

    nodes_named = {
        "P": P,
        "Q": Q,
        "T": T,
        "S": S,
        "B1": B_nodes[1],
        "B2": B_nodes[2],
        "E": E,
        "F": F,
        "R": R,
        "U1": U_nodes[1],
        "U2": U_nodes[2],
    }

    return {
        "field": nf,
        "r9": r,
        "H": H,
        "L": L,
        "nodes": nodes_named,
        "triangles": tris,
        "labels": labels,
        "levels": expected_levels,
        "rep_alg": rep_alg,
        "rep_mp": rep_mp,
        "rep_fl": rep_fl,
        "rep_rat": rep_rat,
        "rat_params": {
            "e": str(e_q),
            "f": str(f_q),
            "lam_R": str(lam_R_q),
            "x_B1": str(x_B1_q),
            "x_B2": str(x_B2_q),
            "lam_U1": str(lam_U1_q),
            "lam_U2": str(lam_U2_q),
        },
    }


def save_outputs(res9: Dict, out_dir: str) -> None:
    os.makedirs(out_dir, exist_ok=True)
    fig_dir = os.path.join(out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    # Export certified JSON
    nodes_json = {}
    for k, (vx, vy) in res9["nodes"].items():
        nodes_json[k] = {
            "x_35dps": mp.nstr(vx.to_mpf(dps=40), 35),
            "y_35dps": mp.nstr(vy.to_mpf(dps=40), 35),
            "x_float": vx.to_float(),
            "y_float": vy.to_float(),
        }

    tris_json = []
    for nm, lvl, tri, area in zip(
        res9["labels"], res9["levels"], res9["triangles"], res9["rep_alg"].areas
    ):
        tris_json.append(
            {
                "name": nm,
                "level": lvl,
                "area_35dps": mp.nstr(area.to_mpf(dps=40), 35),
                "vertices_float": [(v[0].to_float(), v[1].to_float()) for v in tri],
            }
        )

    payload = {
        "reference": "arXiv:2609.22693 (M. Li, Sep 2026)",
        "topology": "tilted_strip_7plus2",
        "polynomial_asc": [int(c) for c in R9_POLY_COEFFS_ASC],
        "r9_exact_40dps": mp.nstr(res9["r9"].to_mpf(dps=45), 40),
        "H_exact_35dps": mp.nstr(res9["H"].to_mpf(dps=40), 35),
        "L_exact_35dps": mp.nstr(res9["L"].to_mpf(dps=40), 35),
        "certified_algebraic": res9["rep_alg"].certified,
        "certified_rational_witness_range": res9["rep_rat"].area_range_str,
        "rational_witness_7params": res9["rat_params"],
        "nodes": nodes_json,
        "triangles": tris_json,
    }
    json_path = os.path.join(out_dir, "baseline_n9_tilted_strip.json")
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)

    # Render figure
    fig, ax = plt.subplots(figsize=(7.5, 8.2), dpi=160)
    color_map = {"H": "#cfe3f2", "L": "#f6d7b0"}
    for nm, lvl, tri in zip(res9["labels"], res9["levels"], res9["triangles"]):
        pts = [(v[0].to_float(), v[1].to_float()) for v in tri]
        poly = Polygon(pts, closed=True, facecolor=color_map[lvl], edgecolor="#1b3042", linewidth=1.6)
        ax.add_patch(poly)
        cx = sum(p[0] for p in pts) / 3.0
        cy = sum(p[1] for p in pts) / 3.0
        ax.text(cx, cy, f"{nm}: {lvl}", ha="center", va="center", fontsize=10, color="#102030", weight="bold")

    offsets = {
        "P": (-0.03, -0.035),
        "Q": (0.025, -0.035),
        "T": (0.025, 0.025),
        "S": (-0.03, 0.025),
        "B1": (0.0, -0.04),
        "B2": (0.0, -0.04),
        "E": (0.0, -0.04),
        "F": (0.0, 0.035),
        "R": (0.03, 0.0),
        "U1": (0.01, 0.035),
        "U2": (0.01, 0.035),
    }
    t_nodes = {"R", "U1", "U2"}
    for k, (vx, vy) in res9["nodes"].items():
        x, y = vx.to_float(), vy.to_float()
        is_t = k in t_nodes
        ax.plot(
            x,
            y,
            marker="o",
            markersize=6.5 if is_t else 5.0,
            color="#c0392b" if is_t else "#1b3042",
            zorder=5,
        )
        dx, dy = offsets[k]
        ax.text(x + dx, y + dy, k, ha="center", va="center", fontsize=9.5, color="#c0392b" if is_t else "#1b3042")

    ax.set_xlim(-0.08, 1.08)
    ax.set_ylim(-0.09, 1.08)
    ax.set_aspect("equal")
    ax.axis("off")
    r_str = mp.nstr(res9["r9"].to_mpf(dps=25), 18)
    ax.set_title(
        f"Certified n=9 Tilted-Strip Baseline (arXiv:2609.22693)\n"
        f"Exact Algebraic Certificate PASS | r_9 = {r_str}\n"
        f"(Red nodes = interior T-junctions: b=4, t=3, j=0, DoF=7)",
        fontsize=11,
        pad=10,
    )
    fig.tight_layout()
    fig_path = os.path.join(fig_dir, "baseline_n9_verified.png")
    fig.savefig(fig_path, dpi=160)
    plt.close(fig)
    print(f"\nSaved certified JSON -> {json_path}")
    print(f"Saved verification figure -> {fig_path}")


def main() -> None:
    print("=" * 72)
    print("Reproducing & Certifying Quantitative Monsky Baselines (arXiv:2609.22693)")
    print("=" * 72)

    _, _, rep5 = certify_n5_baseline()
    print("\n--- n = 5 Exact Optimum ---")
    print(rep5.summary())

    _, _, rep7 = certify_n7_baseline()
    print("\n--- n = 7 Exact Optimum ---")
    print(rep7.summary())

    res9 = certify_n9_tilted_strip()
    print("\n--- n = 9 Tilted-Strip Benchmark (Exact Algebraic Q(r_9)) ---")
    print(res9["rep_alg"].summary())
    print("\n--- n = 9 Tilted-Strip Benchmark (80-digit mpmath Cross-Check) ---")
    print(res9["rep_mp"].summary())
    print("\n--- n = 9 Tilted-Strip Benchmark (Exact Rational 18-digit Witness) ---")
    print(res9["rep_rat"].summary())

    print("\n--- n = 9 Certified Vertex Coordinates (20 digits) ---")
    for k, (vx, vy) in res9["nodes"].items():
        print(f"  {k:>2s} = ({mp.nstr(vx.to_mpf(dps=25), 20)}, {mp.nstr(vy.to_mpf(dps=25), 20)})")

    out_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "results"))
    save_outputs(res9, out_dir)


if __name__ == "__main__":
    main()
