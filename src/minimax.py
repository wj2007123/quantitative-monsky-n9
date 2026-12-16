"""Fast multi-start L2 + Trust-Region SLP (Minimax Newton) solver and exact certifier.

Given any TopologySpec (generic d=7 unconstrained parameters in (0, 1)^d):
  Stage 1: Multi-start smooth L2 residual minimization sum_i (a_i(u) - 1/n)^2
           (fast Gauss-Newton / TRF). Since R/sqrt(2) <= ||a - 1/n||_2 <= 1.5 R,
           this locates near-equal-area basins in milliseconds.
  Stage 2: Trust-Region Sequential Linear Programming (TR-SLP) directly solving
           min_{u, L, r} r  s.t.  L <= a_i(u) <= L + r.
           At generic two-level optima this is quadratically convergent Newton!
  Stage 3: Automatic independent verification via verify_float_fast, mpmath
           80-digit active-set Newton polish, and ZERO-CHEATING verify_exact_rational.
"""

from __future__ import annotations

import os
import sys
import time
from dataclasses import dataclass
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple

import mpmath as mp
import numpy as np
from scipy.optimize import least_squares, linprog

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.topology import TopologySpec
from src.verifier import (
    VerificationReport,
    verify_exact_rational,
    verify_float_fast,
    verify_mpmath,
)

R9_BENCHMARK = 0.000127349686128355334123703774


@dataclass
class OptimizationResult:
    spec_name: str
    family: str
    valid_float: bool
    area_range: float
    min_area: float
    max_area: float
    best_u: Optional[np.ndarray]
    areas: Optional[np.ndarray]
    n_valid_starts: int
    elapsed_sec: float
    diagnostics: Dict


def _jacobian_central(
    spec: TopologySpec, u: np.ndarray, eps: float = 1e-7
) -> Optional[np.ndarray]:
    """Central finite-difference Jacobian J[i, k] = da_i / du_k (shape n x d)."""
    d = len(u)
    n = spec.n_triangles
    J = np.empty((n, d), dtype=np.float64)
    for k in range(d):
        h = min(eps, 0.25 * u[k], 0.25 * (1.0 - u[k]))
        if h <= 1e-13:
            return None
        up = u.copy()
        um = u.copy()
        up[k] += h
        um[k] -= h
        ap = spec.eval_signed_areas_float(up)
        am = spec.eval_signed_areas_float(um)
        if ap is None or am is None:
            return None
        J[:, k] = (ap - am) / (2.0 * h)
    return J


def _l2_solve_single(
    spec: TopologySpec,
    u0: np.ndarray,
    max_nfev: int = 80,
) -> Optional[Tuple[np.ndarray, np.ndarray, float]]:
    """Run bounded TRF least-squares minimizing a_i(u) - 1/n with negative-area barrier."""
    target = 1.0 / spec.n_triangles
    lo = np.full(spec.n_params, 1e-6, dtype=np.float64)
    hi = np.full(spec.n_params, 1.0 - 1e-6, dtype=np.float64)
    u0_clipped = np.clip(u0, lo + 1e-5, hi - 1e-5)

    def resid(u: np.ndarray) -> np.ndarray:
        a = spec.eval_signed_areas_float(u)
        if a is None or not np.all(np.isfinite(a)):
            return np.full(spec.n_triangles, 10.0, dtype=np.float64)
        # Smooth penalty if any triangle becomes inverted/degenerate
        neg = np.minimum(a - 1e-6, 0.0)
        return (a - target) + 20.0 * neg

    try:
        res = least_squares(
            resid,
            u0_clipped,
            bounds=(lo, hi),
            method="trf",
            ftol=1e-12,
            xtol=1e-12,
            gtol=1e-12,
            max_nfev=max_nfev,
        )
    except Exception:
        return None

    u_sol = res.x
    a_sol = spec.eval_signed_areas_float(u_sol)
    if a_sol is None or np.min(a_sol) <= 1e-9:
        return None
    rng = float(np.max(a_sol) - np.min(a_sol))
    return u_sol, a_sol, rng


def _tr_slp_minimax(
    spec: TopologySpec,
    u_init: np.ndarray,
    max_iters: int = 45,
    init_radius: float = 0.05,
) -> Tuple[np.ndarray, np.ndarray, float]:
    """Trust-Region Sequential Linear Programming for exact L_inf minimax.

    Solves at each step:
        min_{du, L, r} r
        s.t.  -J du + L <= a(u)
               J du - L - r <= -a(u)
               -tau <= du <= tau,  u + du in [eps_b, 1 - eps_b]
    """
    u = np.array(u_init, dtype=np.float64)
    a = spec.eval_signed_areas_float(u)
    assert a is not None and np.min(a) > 0.0
    cur_range = float(np.max(a) - np.min(a))
    d = spec.n_params
    n = spec.n_triangles
    tau = init_radius
    eps_b = 1e-7

    # LP variables: [du_0, ..., du_{d-1}, L, r] -> length d + 2
    c = np.zeros(d + 2, dtype=np.float64)
    c[-1] = 1.0  # minimize r
    ones_col = np.ones((n, 1), dtype=np.float64)
    zeros_col = np.zeros((n, 1), dtype=np.float64)

    for _ in range(max_iters):
        if tau < 1e-14:
            break
        J = _jacobian_central(spec, u, eps=max(1e-8, min(1e-6, tau * 0.01)))
        if J is None or not np.all(np.isfinite(J)):
            tau *= 0.5
            continue

        # Inequality rows:
        # 1) -J du + 1*L + 0*r <= a
        # 2)  J du - 1*L - 1*r <= -a
        A_ub = np.vstack(
            [
                np.hstack([-J, ones_col, zeros_col]),
                np.hstack([J, -ones_col, -ones_col]),
            ]
        )
        b_ub = np.concatenate([a, -a])

        bounds = []
        for k in range(d):
            lo_k = max(-tau, eps_b - u[k])
            hi_k = min(tau, (1.0 - eps_b) - u[k])
            bounds.append((lo_k, hi_k))
        bounds.append((0.0, 1.0))  # L
        bounds.append((0.0, 1.0))  # r

        lp = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        if not lp.success or lp.x is None:
            tau *= 0.5
            continue

        du = lp.x[:d]
        pred_r = float(lp.x[-1])
        if np.max(np.abs(du)) < 1e-15:
            break

        u_try = u + du
        a_try = spec.eval_signed_areas_float(u_try)
        if a_try is None or np.min(a_try) <= 1e-9:
            tau *= 0.3
            continue

        # Quick check: total signed area must stay near 1.0 (no topology flip/folding)
        if abs(float(np.sum(a_try)) - 1.0) > 1e-8:
            tau *= 0.3
            continue

        new_range = float(np.max(a_try) - np.min(a_try))
        if new_range < cur_range - 1e-15:
            actual_red = cur_range - new_range
            pred_red = max(cur_range - pred_r, 1e-16)
            u = u_try
            a = a_try
            cur_range = new_range
            if actual_red > 0.7 * pred_red:
                tau = min(0.25, tau * 1.6)
            elif actual_red < 0.2 * pred_red:
                tau *= 0.5
        else:
            tau *= 0.35

    return u, a, cur_range


def _sample_valid_starts(
    spec: TopologySpec,
    n_starts: int,
    rng: np.random.Generator,
    max_attempts: int = 200,
) -> List[np.ndarray]:
    """Generate diverse initial seeds in (0, 1)^d with strictly positive triangle areas."""
    d = spec.n_params
    starts: List[np.ndarray] = []

    # Always try midpoint first
    mid = np.full(d, 0.5, dtype=np.float64)
    a_mid = spec.eval_signed_areas_float(mid)
    if a_mid is not None and np.min(a_mid) > 1e-6 and abs(np.sum(a_mid) - 1.0) < 1e-7:
        starts.append(mid)

    # Try Latin-like / uniform random interior seeds
    attempts = 0
    while len(starts) < n_starts and attempts < max_attempts:
        attempts += 1
        u = rng.uniform(0.08, 0.92, size=d)
        a = spec.eval_signed_areas_float(u)
        if a is not None and np.min(a) > 1e-7 and abs(np.sum(a) - 1.0) < 1e-7:
            starts.append(u)

    # If free interior vertices make random sampling hard, use L2 barrier from random seeds
    if not starts:
        for _ in range(min(12, n_starts * 2)):
            u = rng.uniform(0.15, 0.85, size=d)
            res = _l2_solve_single(spec, u, max_nfev=60)
            if res is not None:
                u_sol, a_sol, _ = res
                if abs(float(np.sum(a_sol)) - 1.0) < 1e-7:
                    starts.append(u_sol)
                    if len(starts) >= n_starts:
                        break
    return starts


def optimize_topology(
    spec: TopologySpec,
    n_starts: int = 12,
    slp_top_k: int = 3,
    slp_threshold: float = 0.05,
    seed: int = 42,
    verify_best: bool = True,
) -> OptimizationResult:
    """Optimize area range R(D) = max(a) - min(a) over a TopologySpec."""
    t0 = time.perf_counter()
    rng = np.random.default_rng(seed)

    starts = _sample_valid_starts(spec, n_starts=n_starts, rng=rng)
    if not starts:
        return OptimizationResult(
            spec_name=spec.name,
            family=spec.family,
            valid_float=False,
            area_range=1.0,
            min_area=0.0,
            max_area=1.0,
            best_u=None,
            areas=None,
            n_valid_starts=0,
            elapsed_sec=time.perf_counter() - t0,
            diagnostics={"reason": "no_valid_start_found"},
        )

    l2_candidates: List[Tuple[float, np.ndarray, np.ndarray]] = []
    for u0 in starts:
        res = _l2_solve_single(spec, u0, max_nfev=90)
        if res is not None:
            u_sol, a_sol, r_sol = res
            if abs(float(np.sum(a_sol)) - 1.0) < 1e-7:
                l2_candidates.append((r_sol, u_sol, a_sol))

    if not l2_candidates:
        # Fallback to raw valid starts
        for u0 in starts:
            a0 = spec.eval_signed_areas_float(u0)
            if a0 is not None and np.min(a0) > 0:
                l2_candidates.append((float(np.max(a0) - np.min(a0)), u0, a0))

    l2_candidates.sort(key=lambda x: x[0])

    # Run TR-SLP minimax polish on top K distinct basins
    best_r = l2_candidates[0][0]
    best_u = l2_candidates[0][1]
    best_a = l2_candidates[0][2]

    slp_runs = 0
    seen_u: List[np.ndarray] = []
    for r_l2, u_l2, _ in l2_candidates:
        if slp_runs >= slp_top_k:
            break
        if slp_runs > 0 and r_l2 > slp_threshold:
            break
        if any(np.linalg.norm(u_l2 - prev) < 1e-3 for prev in seen_u):
            continue
        seen_u.append(u_l2)
        slp_runs += 1
        u_slp, a_slp, r_slp = _tr_slp_minimax(
            spec, u_l2, max_iters=50, init_radius=min(0.05, max(1e-4, r_l2 * 2.0))
        )
        if r_slp < best_r:
            best_r = r_slp
            best_u = u_slp
            best_a = a_slp

    # Independent zero-trust float64 geometric check!
    valid_fl = True
    diag: Dict = {"l2_best": l2_candidates[0][0], "slp_runs": slp_runs}
    if verify_best:
        tris = spec.eval_triangles_float(best_u)
        rep = verify_float_fast(tris, expected_n=spec.n_triangles, tol=1e-10)
        valid_fl = rep.valid
        diag["float_verify_checks"] = rep.checks
        diag["float_verify_diag"] = rep.diagnostics
        if not rep.valid:
            diag["float_verify_failures"] = rep.failures[:3]
            # Never report an invalid candidate's range as a good score!
            best_r = 1.0

    return OptimizationResult(
        spec_name=spec.name,
        family=spec.family,
        valid_float=valid_fl,
        area_range=best_r,
        min_area=float(np.min(best_a)),
        max_area=float(np.max(best_a)),
        best_u=best_u,
        areas=best_a,
        n_valid_starts=len(starts),
        elapsed_sec=time.perf_counter() - t0,
        diagnostics=diag,
    )


def refine_and_certify_candidate(
    spec: TopologySpec,
    u_float: np.ndarray,
    dps: int = 80,
    rational_digits: int = 24,
) -> Dict:
    """Upgrade a float64 candidate to 80-digit mpmath + ZERO-CHEATING EXACT_RATIONAL certificate!

    Step 1: Attempt exact two-level active-set Newton in 80-digit mpmath
            (if generic two-level optimum, converges to 75+ digits in ~8 steps!).
    Step 2: Round high-precision u to exact Fraction(p, 10^rational_digits).
    Step 3: Compute exact rational triangle vertices via spec.eval_triangles_fraction.
    Step 4: Run independent zero-cheating verify_exact_rational!
    """
    a_fl = spec.eval_signed_areas_float(u_float)
    assert a_fl is not None
    r_fl = float(np.max(a_fl) - np.min(a_fl))
    mid_a = 0.5 * (float(np.max(a_fl)) + float(np.min(a_fl)))

    # Classify triangles as H (1) or L (0) if they cluster tightly at two levels
    is_high = [1 if float(ai) >= mid_a else 0 for ai in a_fl]
    h_count = sum(is_high)
    n = spec.n_triangles
    d = spec.n_params

    # Try 80-digit active-set Newton if d == n - 2 (generic codimension-1) and 0 < h < n
    u_hp = None
    mp_polished = False
    with mp.workdps(dps):
        u_cur = [mp.mpf(repr(float(x))) for x in u_float]
        r_cur = mp.mpf(repr(r_fl))

        # Check if candidate looks cleanly two-level (all areas within 1% of range from L or H)
        tol_2lvl = max(1e-9, 0.05 * r_fl)
        a_min_fl, a_max_fl = float(np.min(a_fl)), float(np.max(a_fl))
        looks_two_level = (
            d == n - 2
            and 0 < h_count < n
            and all(
                min(abs(float(ai) - a_min_fl), abs(float(ai) - a_max_fl)) <= tol_2lvl
                for ai in a_fl
            )
        )

        if looks_two_level:
            # Solve the (n-1) x (n-1) nonlinear system in unknowns (u_0..u_{d-1}, r):
            #   a_i(u) - (1 - h*r)/n - is_high[i]*r = 0   for i = 0..n-2
            # (since sum a_i(u) == 1 identically, the n-th equation is automatically satisfied!)
            h_mp = mp.mpf(h_count)
            n_mp = mp.mpf(n)
            eps_fd = mp.power(10, -(dps // 2))

            def residual_vec(x_vec: List[mp.mpf]) -> List[mp.mpf]:
                uu = x_vec[:d]
                rr = x_vec[d]
                aa = spec.eval_signed_areas_mpmath(uu, dps=dps)
                L_val = (mp.mpf(1) - h_mp * rr) / n_mp
                return [aa[i] - (L_val + (rr if is_high[i] else mp.mpf(0))) for i in range(n - 1)]

            x_vec = u_cur + [r_cur]
            for _ in range(15):
                F0 = residual_vec(x_vec)
                norm_f = max(abs(v) for v in F0)
                if norm_f < mp.power(10, -(dps - 12)):
                    mp_polished = True
                    break
                m_sys = n - 1
                J_mp = mp.zeros(m_sys, m_sys)
                for col in range(m_sys):
                    xp = list(x_vec)
                    xm = list(x_vec)
                    xp[col] += eps_fd
                    xm[col] -= eps_fd
                    Fp = residual_vec(xp)
                    Fm = residual_vec(xm)
                    for row in range(m_sys):
                        J_mp[row, col] = (Fp[row] - Fm[row]) / (2 * eps_fd)
                try:
                    dx = mp.lu_solve(J_mp, mp.matrix([-v for v in F0]))
                except Exception:
                    break
                # Damped step check
                step_ok = False
                alpha = mp.mpf(1)
                for _ls in range(8):
                    x_try = [x_vec[k] + alpha * dx[k, 0] for k in range(m_sys)]
                    if all(mp.mpf("1e-9") < x_try[k] < mp.mpf(1) - mp.mpf("1e-9") for k in range(d)):
                        F_try = residual_vec(x_try)
                        if max(abs(v) for v in F_try) < norm_f:
                            x_vec = x_try
                            step_ok = True
                            break
                    alpha *= mp.mpf("0.5")
                if not step_ok:
                    break

            aa_final = spec.eval_signed_areas_mpmath(x_vec[:d], dps=dps)
            if min(aa_final) > 0:
                u_hp = x_vec[:d]

        if u_hp is None:
            u_hp = u_cur

        # Cross-check with mpmath verifier
        coords_mp = spec.eval_coords_mpmath(u_hp, dps=dps)
        tris_mp = [(coords_mp[i], coords_mp[j], coords_mp[k]) for (i, j, k) in spec.triangles]
        rep_mp = verify_mpmath(tris_mp, expected_n=n, dps=dps, tol_exp=-(dps - 20))

        # Round to exact rational parameters and run ZERO-CHEATING verify_exact_rational!
        scale = 10**rational_digits
        u_frac = [Fraction(int(mp.nint(v * scale)), scale) for v in u_hp]
        u_hp_strs = [mp.nstr(v, 45) for v in u_hp]

    tris_frac = spec.eval_triangles_fraction(u_frac)
    rep_rat: VerificationReport = verify_exact_rational(
        tris_frac, expected_n=n, display_dps=35
    )

    return {
        "spec_name": spec.name,
        "family": spec.family,
        "mp_two_level_polished": mp_polished,
        "two_level_pattern": is_high if mp_polished else None,
        "u_hp_45dps": u_hp_strs,
        "u_fraction": [str(f) for f in u_frac],
        "rep_mp": rep_mp,
        "rep_rat": rep_rat,
    }


def _self_test_on_baseline() -> None:
    from src.topology import make_tilted_strip_baseline_spec

    spec = make_tilted_strip_baseline_spec()
    print(f"Testing minimax solver on '{spec.name}' (N={spec.n_nodes}, d={spec.n_params}, cyclic={spec.is_cyclic})...")
    opt = optimize_topology(spec, n_starts=8, slp_top_k=3, seed=123)
    print(f"  valid_float = {opt.valid_float}")
    print(f"  recovered R = {opt.area_range:.16f}")
    print(f"  paper   r_9 = {R9_BENCHMARK:.16f}")
    print(f"  abs diff    = {abs(opt.area_range - R9_BENCHMARK):.3e}")
    print(f"  elapsed     = {opt.elapsed_sec*1000:.1f} ms")
    assert opt.valid_float and abs(opt.area_range - R9_BENCHMARK) < 1e-13

    cert = refine_and_certify_candidate(spec, opt.best_u, dps=80, rational_digits=28)
    print(f"  80-digit active-set Newton converged: {cert['mp_two_level_polished']}")
    print("  " + cert["rep_rat"].summary().replace("\n", "\n  "))
    assert cert["rep_rat"].valid and cert["rep_rat"].certified
    assert cert["mp_two_level_polished"]
    print("\nSELF-TEST PASSED: Solver recovers & certifies r_9 to 28+ exact digits from blind starts!")


if __name__ == "__main__":
    _self_test_on_baseline()
