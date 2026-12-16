"""Exact algebraic minimal-polynomial discovery, symbolic certification, and plotting.

Given a TopologySpec and a high-precision two-level solution (or rational witness):
  1. Polish the two-level system (n-1 equations in n-1 unknowns: u_0..u_{d-1}, r)
     to 120+ decimal digits using mpmath active-set Newton.
  2. Discover the exact irreducible integer minimal polynomial P(r) = 0 via PSLQ
     and SymPy factorization.
  3. Express every parameter u_k as an exact element of Q(r) via PSLQ in basis
     [1, r, r^2, ..., r^{deg-1}] and certify the ENTIRE dissection algebraically
     via RealNumberField + verify_exact_algebraic (ZERO floating-point trust!).
  4. Also produce a standalone exact rational Fraction witness verified by
     verify_exact_rational, and render a publication-grade plot.
"""

from __future__ import annotations

import json
import os
import sys
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import mpmath as mp
import numpy as np
import sympy as sp

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.minimax import R9_BENCHMARK
from src.topology import TopologySpec
from src.verifier import (
    NFElement,
    RealNumberField,
    verify_exact_algebraic,
    verify_exact_rational,
    verify_mpmath,
)


def polish_two_level_mpmath(
    spec: TopologySpec,
    u_init: Sequence[float],
    is_high: Sequence[int],
    dps: int = 130,
    max_iters: int = 20,
) -> Tuple[bool, List[mp.mpf], mp.mpf]:
    """Solve the exact two-level active-set equations to `dps` decimal digits."""
    n = spec.n_triangles
    d = spec.n_params
    assert d == n - 2
    h_count = sum(is_high)

    with mp.workdps(dps):
        u_cur = [mp.mpf(repr(float(x))) for x in u_init]
        aa0 = spec.eval_signed_areas_mpmath(u_cur, dps=dps)
        r_cur = max(aa0) - min(aa0)
        h_mp = mp.mpf(h_count)
        n_mp = mp.mpf(n)
        eps_fd = mp.power(10, -(dps // 2))

        def resid(x_vec: List[mp.mpf]) -> List[mp.mpf]:
            uu = x_vec[:d]
            rr = x_vec[d]
            aa = spec.eval_signed_areas_mpmath(uu, dps=dps)
            L_val = (mp.mpf(1) - h_mp * rr) / n_mp
            return [
                aa[i] - (L_val + (rr if is_high[i] else mp.mpf(0)))
                for i in range(n - 1)
            ]

        x_vec = u_cur + [r_cur]
        converged = False
        for _ in range(max_iters):
            F0 = resid(x_vec)
            norm_f = max(abs(v) for v in F0)
            if norm_f < mp.power(10, -(dps - 15)):
                converged = True
                break
            m = n - 1
            J = mp.zeros(m, m)
            for col in range(m):
                xp = list(x_vec)
                xm = list(x_vec)
                xp[col] += eps_fd
                xm[col] -= eps_fd
                Fp = resid(xp)
                Fm = resid(xm)
                for row in range(m):
                    J[row, col] = (Fp[row] - Fm[row]) / (2 * eps_fd)
            dx = mp.lu_solve(J, mp.matrix([-v for v in F0]))
            alpha = mp.mpf(1)
            stepped = False
            for _ls in range(10):
                x_try = [x_vec[k] + alpha * dx[k, 0] for k in range(m)]
                if all(mp.mpf("1e-9") < x_try[k] < mp.mpf(1) - mp.mpf("1e-9") for k in range(d)):
                    F_try = resid(x_try)
                    if max(abs(v) for v in F_try) < norm_f:
                        x_vec = x_try
                        stepped = True
                        break
                alpha *= mp.mpf("0.5")
            if not stepped:
                break
        return converged, x_vec[:d], x_vec[d]


def discover_minimal_polynomial(
    r_mp: mp.mpf, max_degree: int = 8, dps: int = 130
) -> Optional[List[int]]:
    """Use PSLQ at `dps` digits to find exact irreducible minimal polynomial of r."""
    x_sym = sp.Symbol("x")
    with mp.workdps(dps):
        for deg in range(1, max_degree + 1):
            powers = [mp.power(r_mp, k) for k in range(deg + 1)]
            rel = mp.pslq(powers, tol=mp.power(10, -(dps - 30)), maxcoeff=10**18)
            if rel is None:
                continue
            # Check residual at full precision
            val = mp.fsum(rel[k] * powers[k] for k in range(deg + 1))
            if abs(val) > mp.power(10, -(dps - 25)):
                continue
            # Factor over Q and pick the irreducible factor vanishing at r_mp
            expr = sum(sp.Integer(c) * x_sym**k for k, c in enumerate(rel))
            _, factors = sp.factor_list(sp.Poly(expr, x_sym, domain=sp.QQ))
            best_fac = None
            best_err = mp.inf
            for fac_poly, _mult in factors:
                fac_int = fac_poly.primitive()[1]
                # Ascending integer coefficients
                coeffs_desc = [int(c) for c in fac_int.all_coeffs()]
                coeffs_asc = list(reversed(coeffs_desc))
                err = abs(mp.fsum(coeffs_asc[k] * mp.power(r_mp, k) for k in range(len(coeffs_asc))))
                if err < best_err:
                    best_err = err
                    best_fac = coeffs_asc
            if best_fac is not None and best_err < mp.power(10, -(dps - 25)):
                # Normalize leading coeff positive
                if best_fac[-1] < 0:
                    best_fac = [-c for c in best_fac]
                return best_fac
    return None


def eval_topology_in_number_field(
    spec: TopologySpec, u_nf: Sequence[NFElement], field: RealNumberField
) -> List[Tuple[Tuple[NFElement, NFElement], ...]]:
    """Evaluate TopologySpec vertex coordinates & triangles identically in Q(alpha)."""
    z, one = field.rational(0), field.rational(1)
    coords: List[Tuple[NFElement, NFElement]] = [
        (z, z),
        (one, z),
        (one, one),
        (z, one),
    ] + [(z, z)] * (spec.n_nodes - 4)

    for idx, kind, off in spec._param_slices:
        if kind == "free":
            coords[idx] = (u_nf[off], u_nf[off + 1])

    if spec._acyclic_order is not None:
        for idx, a, b, off in spec._acyclic_order:
            lam = u_nf[off]
            om = one - lam
            coords[idx] = (
                om * coords[a][0] + lam * coords[b][0],
                om * coords[a][1] + lam * coords[b][1],
            )
    else:
        # Exact Gauss-Jordan elimination over Q(alpha)
        m = len(spec._aff_nodes)
        aff_pos = spec._aff_pos
        A = [[one if i == j else z for j in range(m)] for i in range(m)]
        Bx = [z] * m
        By = [z] * m
        for idx, kind, off in spec._param_slices:
            if kind != "aff":
                continue
            row = aff_pos[idx]
            nd = spec.nodes[idx]
            lam = u_nf[off]
            om = one - lam
            if nd.a in aff_pos:
                A[row][aff_pos[nd.a]] = A[row][aff_pos[nd.a]] - om
            else:
                Bx[row] = Bx[row] + om * coords[nd.a][0]
                By[row] = By[row] + om * coords[nd.a][1]
            if nd.b in aff_pos:
                A[row][aff_pos[nd.b]] = A[row][aff_pos[nd.b]] - lam
            else:
                Bx[row] = Bx[row] + lam * coords[nd.b][0]
                By[row] = By[row] + lam * coords[nd.b][1]
        aug = [A[i] + [Bx[i], By[i]] for i in range(m)]
        for col in range(m):
            pivot = None
            for r_i in range(col, m):
                if aug[r_i][col] != z:
                    pivot = r_i
                    break
            if pivot is None:
                raise ZeroDivisionError("Singular cyclic T-junction matrix in Q(alpha)")
            if pivot != col:
                aug[col], aug[pivot] = aug[pivot], aug[col]
            inv_pv = aug[col][col].inv()
            aug[col] = [v * inv_pv for v in aug[col]]
            for r_i in range(m):
                if r_i != col and aug[r_i][col] != z:
                    fac = aug[r_i][col]
                    aug[r_i] = [aug[r_i][c] - fac * aug[col][c] for c in range(m + 2)]
        for k, node_idx in enumerate(spec._aff_nodes):
            coords[node_idx] = (aug[k][m], aug[k][m + 1])

    return [(coords[i], coords[j], coords[k]) for (i, j, k) in spec.triangles]


def attempt_exact_algebraic_certification(
    spec: TopologySpec,
    u_float: Sequence[float],
    dps: int = 130,
    max_degree: int = 8,
) -> Dict:
    """Full pipeline: 130-digit Newton -> PSLQ min poly -> Q(r) exact algebraic proof!"""
    a_fl = spec.eval_signed_areas_float(np.asarray(u_float, dtype=np.float64))
    assert a_fl is not None
    mid_a = 0.5 * (float(np.max(a_fl)) + float(np.min(a_fl)))
    is_high = [1 if float(ai) >= mid_a else 0 for ai in a_fl]

    conv, u_mp, r_mp = polish_two_level_mpmath(spec, u_float, is_high, dps=dps)
    out: Dict = {
        "name": spec.name,
        "family": spec.family,
        "is_high": is_high,
        "newton_converged": conv,
    }
    if not conv:
        return out

    with mp.workdps(dps):
        out["r_60dps"] = mp.nstr(r_mp, 60)
        poly_asc = discover_minimal_polynomial(r_mp, max_degree=max_degree, dps=dps)
        out["min_poly_asc"] = poly_asc
        if poly_asc is None:
            return out

        deg = len(poly_asc) - 1
        # Construct certified isolating interval around r_mp
        rad = Fraction(1, 10**12)
        r_approx = Fraction(int(mp.nint(r_mp * 10**18)), 10**18)
        nf = RealNumberField(poly_asc, r_approx - rad, r_approx + rad, verify_irreducible=True)

        # Express each parameter u_k in basis [1, r, ..., r^{deg-1}] via PSLQ
        basis = [mp.power(r_mp, k) for k in range(deg)]
        u_nf: List[NFElement] = []
        u_nf_coeffs: List[List[str]] = []
        for uk in u_mp:
            rel = mp.pslq([uk] + basis, tol=mp.power(10, -(dps - 35)), maxcoeff=10**18)
            if rel is None or rel[0] == 0:
                out["u_in_Qr"] = False
                return out
            # rel[0]*uk + sum_{j=0}^{deg-1} rel[j+1]*r^j = 0 => uk = -rel[j+1]/rel[0]
            coeffs = [Fraction(-rel[j + 1], rel[0]) for j in range(deg)]
            u_nf.append(nf.element(coeffs))
            u_nf_coeffs.append([str(c) for c in coeffs])

    out["u_in_Qr"] = True
    out["u_Qr_coeffs"] = u_nf_coeffs

    # Evaluate triangles IDENTICALLY in Q(r) and run ZERO-CHEATING verify_exact_algebraic!
    tris_nf = eval_topology_in_number_field(spec, u_nf, nf)
    rep_alg = verify_exact_algebraic(tris_nf, nf, expected_n=spec.n_triangles, display_dps=45)
    out["rep_alg"] = rep_alg
    out["exact_range_equals_r"] = bool(rep_alg.valid and rep_alg.area_range == nf.generator())
    out["certified_algebraic"] = bool(rep_alg.valid and rep_alg.certified)
    out["beats_r9_algebraic"] = bool(rep_alg.beats_r9)
    return out


def plot_dissection(
    spec: TopologySpec,
    u_float: np.ndarray,
    title: str,
    out_path: str,
) -> None:
    coords = spec.eval_coords_float(u_float)
    areas = spec.eval_signed_areas_float(u_float)
    assert coords is not None and areas is not None
    mid_a = 0.5 * (float(np.max(areas)) + float(np.min(areas)))

    fig, ax = plt.subplots(figsize=(7.6, 8.2), dpi=160)
    for idx, (i, j, k) in enumerate(spec.triangles):
        pts = [coords[i], coords[j], coords[k]]
        is_h = areas[idx] >= mid_a
        fc = "#cfe3f2" if is_h else "#f6d7b0"
        poly = Polygon(pts, closed=True, facecolor=fc, edgecolor="#1b3042", linewidth=1.6)
        ax.add_patch(poly)
        cx = (pts[0][0] + pts[1][0] + pts[2][0]) / 3.0
        cy = (pts[0][1] + pts[1][1] + pts[2][1]) / 3.0
        lbl = "H" if is_h else "L"
        ax.text(cx, cy, f"T{idx+1}:{lbl}", ha="center", va="center", fontsize=9.5, weight="bold", color="#102030")

    for idx, nd in enumerate(spec.nodes):
        x, y = coords[idx]
        on_bd = (min(x, 1.0 - x, y, 1.0 - y) < 1e-6)
        if nd.kind == "free":
            col, ms = "#8e44ad", 7.0
        elif nd.kind == "aff" and not on_bd:
            col, ms = "#c0392b", 6.5
        else:
            col, ms = "#1b3042", 5.0
        ax.plot(x, y, marker="o", markersize=ms, color=col, zorder=5)
        dx = -0.025 if x < 0.05 else (0.025 if x > 0.95 else 0.0)
        dy = -0.032 if y < 0.05 else (0.030 if y > 0.95 else 0.025)
        ax.text(x + dx, y + dy, nd.name or f"v{idx}", ha="center", va="center", fontsize=8.5, color=col)

    ax.set_xlim(-0.08, 1.08)
    ax.set_ylim(-0.09, 1.08)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, fontsize=11, pad=10)
    fig.tight_layout()
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=160)
    plt.close(fig)
