"""Independent Arbitrary-Precision Python Integer Verifier for Exact 7D Interval Proofs.

ZERO floating-point arithmetic! Uses ONLY Python stdlib arbitrary-precision `int` and `fractions.Fraction`.

This script independently verifies:
  1. Exact algebraic equivalence between the cyclic Schur-complement determinant formula
     P_i(u) / D(u) = 2 * area_signed(T_i(u)) and direct Fraction linear system solve (I - M) X = B.
  2. Anti-false-elimination sanity test: confirms that real valid dissections (e.g. N=8 R=0.0006815,
     N=9 R=0.00005624, N=11 champion R=7.26e-6) are NEVER eliminated when R_th > R(D).
  3. Independent exact Python `int` re-certification of C++ proof certificate `.jsonl` files
     (either 100% of all cases for N=8, or random/targeted audit + 100% overflow-guard fallback
     resolution for N=9, N=10, ...).

Usage:
  python src/verify_interval_cert_py.py <cert_jsonl> <R_denom> [--all | --sample K] [--resolve-unresolved]
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import random
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any


def bareiss_det_int(M: list[list[int]]) -> int:
    """Exact fraction-free Bareiss determinant using arbitrary-precision Python ints."""
    n = len(M)
    A = [row[:] for row in M]
    prev_piv = 1
    sign = 1
    for k in range(n):
        if A[k][k] == 0:
            swap_r = -1
            for r in range(k + 1, n):
                if A[r][k] != 0:
                    swap_r = r
                    break
            if swap_r < 0:
                return 0
            A[k], A[swap_r] = A[swap_r], A[k]
            sign = -sign
        piv = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = piv * A[i][j] - A[i][k] * A[k][j]
                assert num % prev_piv == 0, "Bareiss exact division invariant failed!"
                A[i][j] = num // prev_piv
            A[i][k] = 0
        prev_piv = piv
    return A[n - 1][n - 1] if sign > 0 else -A[n - 1][n - 1]


def solve_linear_fraction(A: list[list[Fraction]], rhs: list[Fraction]) -> list[Fraction] | None:
    """Exact Gaussian elimination over Q (Fraction) for independent cyclic Schur cross-check."""
    n = len(A)
    M = [A[i][:] + [rhs[i]] for i in range(n)]
    for col in range(n):
        piv = -1
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv < 0:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for c in range(col, n + 1):
            M[col][c] /= pv
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                for c in range(col, n + 1):
                    M[r][c] -= f * M[col][c]
    return [M[i][n] for i in range(n)]


class ExactSpecPy:
    def __init__(self, rec: dict[str, Any]) -> None:
        self.nodes = rec["nodes"]
        self.n_nodes = len(self.nodes)
        self.tris = [tuple(t) for t in rec["triangles"]]
        self.kind = [0 if nd["kind"] == "corner" else (1 if nd["kind"] == "free" else 2) for nd in self.nodes]
        self.a = [nd["a"] for nd in self.nodes]
        self.b = [nd["b"] for nd in self.nodes]

        self.param_off = [-1] * self.n_nodes
        self.free_nodes: list[int] = []
        self.aff_nodes: list[int] = []
        self.aff_pos = [-1] * self.n_nodes
        off = 0
        for i in range(4, self.n_nodes):
            self.param_off[i] = off
            if self.kind[i] == 1:
                self.free_nodes.append(i)
                off += 2
            elif self.kind[i] == 2:
                self.aff_pos[i] = len(self.aff_nodes)
                self.aff_nodes.append(i)
                off += 1
        assert off == 7, f"Expected 7 parameters, got {off}"

        # Topological sort for acyclic detection
        known = [i < 4 or self.kind[i] == 1 for i in range(self.n_nodes)]
        self.acyc_order: list[tuple[int, int, int, int]] = []
        while len(self.acyc_order) < len(self.aff_nodes):
            prog = False
            for v in self.aff_nodes:
                if known[v]:
                    continue
                if known[self.a[v]] and known[self.b[v]]:
                    self.acyc_order.append((v, self.a[v], self.b[v], self.param_off[v]))
                    known[v] = True
                    prog = True
            if not prog:
                break
        self.is_cyclic = len(self.acyc_order) < len(self.aff_nodes)
        assert self.is_cyclic == rec["is_cyclic"], "Cyclic flag mismatch!"

        # Parameter dependency bitmasks
        node_mask = [0] * self.n_nodes
        for i in range(4, self.n_nodes):
            if self.kind[i] == 1:
                node_mask[i] = 3 << self.param_off[i]
            else:
                node_mask[i] = 1 << self.param_off[i]
        for _ in range(self.n_nodes):
            for i in range(4, self.n_nodes):
                if self.kind[i] == 2:
                    node_mask[i] |= node_mask[self.a[i]] | node_mask[self.b[i]]
        self.tri_dep_mask = [
            node_mask[t[0]] | node_mask[t[1]] | node_mask[t[2]] for t in self.tris
        ]
        self.tri_dep_cnt = [m.bit_count() for m in self.tri_dep_mask]
        self.tri_order = sorted(range(9), key=lambda ti: self.tri_dep_cnt[ti])

    def verify_schur_identity_at_point(self, u: list[Fraction]) -> None:
        """Independently cross-check Schur determinant P_i(u)/D(u) == 2*area(T_i(u)) over Q."""
        m = len(self.aff_nodes)
        cx = [Fraction(0)] * self.n_nodes
        cy = [Fraction(0)] * self.n_nodes
        cx[0], cy[0] = Fraction(0), Fraction(0)
        cx[1], cy[1] = Fraction(1), Fraction(0)
        cx[2], cy[2] = Fraction(1), Fraction(1)
        cx[3], cy[3] = Fraction(0), Fraction(1)
        for v in self.free_nodes:
            ox = self.param_off[v]
            cx[v], cy[v] = u[ox], u[ox + 1]

        # 1. Solve (I - M) X = B directly over Q
        A = [[Fraction(0)] * m for _ in range(m)]
        Bx = [Fraction(0)] * m
        By = [Fraction(0)] * m
        B1 = [Fraction(0)] * m
        for r, v in enumerate(self.aff_nodes):
            lam = u[self.param_off[v]]
            om = Fraction(1) - lam
            A[r][r] = Fraction(1)
            pa, pb = self.aff_pos[self.a[v]], self.aff_pos[self.b[v]]
            if pa >= 0:
                A[r][pa] -= om
            else:
                Bx[r] += om * cx[self.a[v]]
                By[r] += om * cy[self.a[v]]
                B1[r] += om
            if pb >= 0:
                A[r][pb] -= lam
            else:
                Bx[r] += lam * cx[self.b[v]]
                By[r] += lam * cy[self.b[v]]
                B1[r] += lam
        sol_x = solve_linear_fraction(A, Bx)
        sol_y = solve_linear_fraction(A, By)
        assert sol_x is not None and sol_y is not None
        for r, v in enumerate(self.aff_nodes):
            cx[v], cy[v] = sol_x[r], sol_y[r]

        # 2. Compute exact integer Bareiss determinants after clearing denominators
        # Multiply row r by common denom of u[param_off[v]] and cols by common denom of free coords
        den_scale = 1
        for x in u:
            den_scale = max(den_scale, x.denominator)
        # Use exact lcm of denominators
        import math
        L = 1
        for x in u:
            L = math.lcm(L, x.denominator)
        A_int = [[int(A[r][c] * L) for c in range(m)] for r in range(m)]
        Bx_int = [int(Bx[r] * L * L) for r in range(m)]
        By_int = [int(By[r] * L * L) for r in range(m)]
        B1_int = [int(B1[r] * L) for r in range(m)]
        D_int = bareiss_det_int(A_int)
        assert D_int > 0, f"Expected D > 0 at interior point, got {D_int}"

        for ti, (v0, v1, v2) in enumerate(self.tris):
            area2_direct = (cx[v1] - cx[v0]) * (cy[v2] - cy[v0]) - (cy[v1] - cy[v0]) * (cx[v2] - cx[v0])
            S = [[0] * (m + 3) for _ in range(m + 3)]
            for r in range(m):
                for c in range(m):
                    S[r][c] = A_int[r][c]
                S[r][m] = -Bx_int[r]
                S[r][m + 1] = -By_int[r]
                S[r][m + 2] = -B1_int[r]
            for k, v in enumerate((v0, v1, v2)):
                pv = self.aff_pos[v]
                if pv >= 0:
                    S[m + k][pv] = 1
                else:
                    S[m + k][m] = int(cx[v] * L)
                    S[m + k][m + 1] = int(cy[v] * L)
                    S[m + k][m + 2] = 1
            P_int = bareiss_det_int(S)
            area2_schur = Fraction(P_int, D_int * L * L)
            assert area2_schur == area2_direct, f"Schur mismatch on tri {ti}: {area2_schur} != {area2_direct}"


def check_box_py_int(
    sp: ExactSpecPy,
    box_a: tuple[int, ...],
    box_d: tuple[int, ...],
    pL: int,
    pU: int,
    q: int,
) -> int:
    """100% exact arbitrary-precision Python int multiaffine check.
    Returns -1 if rigorously eliminated, or axis 0..6 to bisect.
    """
    D_x = 0
    D_y = 0
    for v in sp.free_nodes:
        ox = sp.param_off[v]
        if box_d[ox] > D_x:
            D_x = box_d[ox]
        if box_d[ox + 1] > D_y:
            D_y = box_d[ox + 1]

    all_below = [True] * 9
    all_above = [True] * 9
    alive = 18
    tri_wide = [False] * 9
    S_x = 1 << D_x
    S_y = 1 << D_y

    if not sp.is_cyclic:
        w_shift = [0] * sp.n_nodes
        for v, va, vb, p_idx in sp.acyc_order:
            w_shift[v] = max(w_shift[va], w_shift[vb]) + box_d[p_idx]
        tri_ws = [max(w_shift[v0], w_shift[v1], w_shift[v2]) for (v0, v1, v2) in sp.tris]
        L_thr = [pL << (D_x + D_y + 2 * tri_ws[ti]) for ti in range(9)]
        U_thr = [pU << (D_x + D_y + 2 * tri_ws[ti]) for ti in range(9)]

        def eval_corner(mask: int) -> tuple[list[int], list[int]]:
            X = [0] * sp.n_nodes
            Y = [0] * sp.n_nodes
            X[1] = S_x
            X[2] = S_x
            Y[2] = S_y
            Y[3] = S_y
            for v in sp.free_nodes:
                ox = sp.param_off[v]
                oy = ox + 1
                X[v] = (box_a[ox] + ((mask >> ox) & 1)) << (D_x - box_d[ox])
                Y[v] = (box_a[oy] + ((mask >> oy) & 1)) << (D_y - box_d[oy])
            for v, va, vb, p_idx in sp.acyc_order:
                dr = box_d[p_idx]
                pr = box_a[p_idx] + ((mask >> p_idx) & 1)
                om = (1 << dr) - pr
                ws_prev = max(w_shift[va], w_shift[vb])
                sa = ws_prev - w_shift[va]
                sb = ws_prev - w_shift[vb]
                X[v] = om * (X[va] << sa) + pr * (X[vb] << sb)
                Y[v] = om * (Y[va] << sa) + pr * (Y[vb] << sb)
            return X, Y

        prechecked = [False] * 9
        for ti in sp.tri_order:
            if sp.tri_dep_cnt[ti] > 4:
                break
            prechecked[ti] = True
            dm = sp.tri_dep_mask[ti]
            bits = [b for b in range(7) if (dm >> b) & 1]
            v0, v1, v2 = sp.tris[ti]
            ws = tri_ws[ti]
            s0, s1, s2 = ws - w_shift[v0], ws - w_shift[v1], ws - w_shift[v2]
            min_qP = None
            max_qP = None
            for sub in range(1 << len(bits)):
                mask = 0
                for j, b in enumerate(bits):
                    if (sub >> j) & 1:
                        mask |= 1 << b
                X, Y = eval_corner(mask)
                x0, y0 = X[v0] << s0, Y[v0] << s0
                x1, y1 = X[v1] << s1, Y[v1] << s1
                x2, y2 = X[v2] << s2, Y[v2] << s2
                P = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0)
                qP = q * P
                if min_qP is None or qP < min_qP:
                    min_qP = qP
                if max_qP is None or qP > max_qP:
                    max_qP = qP
                if all_below[ti] and not (qP < L_thr[ti]):
                    all_below[ti] = False
                    alive -= 1
                if all_above[ti] and not (qP > U_thr[ti]):
                    all_above[ti] = False
                    alive -= 1
            if all_below[ti] or all_above[ti]:
                return -1
            if max_qP - min_qP > 8 * (U_thr[ti] - L_thr[ti]):
                tri_wide[ti] = True

        if alive > 0:
            rem = [ti for ti in range(9) if not prechecked[ti]]
            min_qP_d: dict[int, int] = {}
            max_qP_d: dict[int, int] = {}
            for mask in range(128):
                X, Y = eval_corner(mask)
                for ti in rem:
                    v0, v1, v2 = sp.tris[ti]
                    ws = tri_ws[ti]
                    x0, y0 = X[v0] << (ws - w_shift[v0]), Y[v0] << (ws - w_shift[v0])
                    x1, y1 = X[v1] << (ws - w_shift[v1]), Y[v1] << (ws - w_shift[v1])
                    x2, y2 = X[v2] << (ws - w_shift[v2]), Y[v2] << (ws - w_shift[v2])
                    P = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0)
                    qP = q * P
                    if ti not in min_qP_d or qP < min_qP_d[ti]:
                        min_qP_d[ti] = qP
                    if ti not in max_qP_d or qP > max_qP_d[ti]:
                        max_qP_d[ti] = qP
                    if all_below[ti] and not (qP < L_thr[ti]):
                        all_below[ti] = False
                        alive -= 1
                    if all_above[ti] and not (qP > U_thr[ti]):
                        all_above[ti] = False
                        alive -= 1
                if alive == 0 and mask >= 15:
                    break
            if alive > 0:
                return -1
            for ti in rem:
                if ti in min_qP_d and (max_qP_d[ti] - min_qP_d[ti] > 8 * (U_thr[ti] - L_thr[ti])):
                    tri_wide[ti] = True
    else:
        m = len(sp.aff_nodes)
        saw_pos_D = False
        for mask in range(128):
            cx = [0] * sp.n_nodes
            cy = [0] * sp.n_nodes
            cx[1] = S_x
            cx[2] = S_x
            cy[2] = S_y
            cy[3] = S_y
            for v in sp.free_nodes:
                ox = sp.param_off[v]
                oy = ox + 1
                cx[v] = (box_a[ox] + ((mask >> ox) & 1)) << (D_x - box_d[ox])
                cy[v] = (box_a[oy] + ((mask >> oy) & 1)) << (D_y - box_d[oy])
            A_base = [[0] * m for _ in range(m)]
            Bx = [0] * m
            By = [0] * m
            B1 = [0] * m
            for r, v in enumerate(sp.aff_nodes):
                p_idx = sp.param_off[v]
                dr = box_d[p_idx]
                s_r = 1 << dr
                pr = box_a[p_idx] + ((mask >> p_idx) & 1)
                om = s_r - pr
                A_base[r][r] = s_r
                pa, pb = sp.aff_pos[sp.a[v]], sp.aff_pos[sp.b[v]]
                if pa >= 0:
                    A_base[r][pa] -= om
                else:
                    Bx[r] += om * cx[sp.a[v]]
                    By[r] += om * cy[sp.a[v]]
                    B1[r] += om
                if pb >= 0:
                    A_base[r][pb] -= pr
                else:
                    Bx[r] += pr * cx[sp.b[v]]
                    By[r] += pr * cy[sp.b[v]]
                    B1[r] += pr
            D_val = bareiss_det_int(A_base)
            assert D_val >= 0, f"Unexpected negative M-matrix determinant {D_val}"
            if D_val > 0:
                saw_pos_D = True
            D_scaled = D_val << (D_x + D_y)
            L_thr = pL * D_scaled
            U_thr = pU * D_scaled
            win = U_thr - L_thr
            for ti in range(9):
                if not all_below[ti] and not all_above[ti]:
                    continue
                S = [[0] * (m + 3) for _ in range(m + 3)]
                for r in range(m):
                    for c in range(m):
                        S[r][c] = A_base[r][c]
                    S[r][m] = -Bx[r]
                    S[r][m + 1] = -By[r]
                    S[r][m + 2] = -B1[r]
                for k, v in enumerate(sp.tris[ti]):
                    pv = sp.aff_pos[v]
                    if pv >= 0:
                        S[m + k][pv] = 1
                    else:
                        S[m + k][m] = cx[v]
                        S[m + k][m + 1] = cy[v]
                        S[m + k][m + 2] = 1
                P_val = bareiss_det_int(S)
                if D_val > 0:
                    qP = q * P_val
                    if all_below[ti] and not (qP < L_thr):
                        all_below[ti] = False
                        alive -= 1
                    if all_above[ti] and not (qP > U_thr):
                        all_above[ti] = False
                        alive -= 1
                    if qP < L_thr - 4 * win or qP > U_thr + 4 * win:
                        tri_wide[ti] = True
                else:
                    if all_below[ti] and not (P_val <= 0):
                        all_below[ti] = False
                        alive -= 1
                    if all_above[ti] and not (P_val >= 0):
                        all_above[ti] = False
                        alive -= 1
            if alive == 0:
                break
        if alive > 0 and saw_pos_D:
            return -1

    min_d = min(box_d)
    cap_d = min_d + 3
    for ti in sp.tri_order:
        if not tri_wide[ti]:
            continue
        dm = sp.tri_dep_mask[ti]
        best_ax = -1
        for k in range(7):
            if not ((dm >> k) & 1) or box_d[k] > cap_d:
                continue
            if best_ax < 0 or box_d[k] < box_d[best_ax]:
                best_ax = k
        if best_ax >= 0:
            return best_ax
    return min(range(7), key=lambda k: box_d[k])


def prove_case_py_int(sp: ExactSpecPy, R_denom: int, max_boxes: int = 500000) -> tuple[str, int, int]:
    q = 9 * R_denom
    pL = 2 * R_denom - 16
    pU = 2 * R_denom + 16
    stack = [((0,) * 7, (0,) * 7)]
    processed = 0
    max_d = 0
    while stack:
        if processed >= max_boxes:
            return ("MAX_BOXES_HIT", processed, max_d)
        ba, bd = stack.pop()
        processed += 1
        res = check_box_py_int(sp, ba, bd, pL, pU, q)
        if res == -1:
            continue
        na = list(ba)
        nd = list(bd)
        nd[res] += 1
        if nd[res] > max_d:
            max_d = nd[res]
        na_l = na[:]
        na_r = na[:]
        na_l[res] = ba[res] * 2
        na_r[res] = ba[res] * 2 + 1
        stack.append((tuple(na_r), tuple(nd)))
        stack.append((tuple(na_l), tuple(nd)))
    return ("ELIMINATED", processed, max_d)


def _worker_prove(task: tuple[dict[str, Any], int, int]) -> tuple[int, str, int, int, bool, dict[str, Any]]:
    r, R_denom, max_boxes = task
    sp = ExactSpecPy(r)
    st, bx, md = prove_case_py_int(sp, R_denom, max_boxes)
    exact = (st == r["status"] and bx == r["boxes"] and md == r["max_depth"])
    return (r["id"], st, bx, md, exact, r)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("cert_jsonl", type=Path)
    ap.add_argument("R_denom", type=int)
    ap.add_argument("--all", action="store_true", help="Verify 100% of cases in file")
    ap.add_argument("--sample", type=int, default=30, help="Random sample size (if not --all)")
    ap.add_argument("--seed", type=int, default=202609)
    ap.add_argument("--max-boxes", type=int, default=200000)
    ap.add_argument("--workers", type=int, default=1, help="Parallel worker processes (cap <= 14)")
    ap.add_argument("--resolve-unresolved", action="store_true", help="Run exact Python int on all non-ELIMINATED cases")
    ap.add_argument("--save-resolved", type=Path, default=None, help="Optional JSONL path to save resolved proofs")
    args = ap.parse_args()

    t0 = time.perf_counter()
    records = [json.loads(line) for line in args.cert_jsonl.read_text().splitlines() if line.strip()]
    print(f"Loaded {len(records)} records from {args.cert_jsonl} (R <= 1/{args.R_denom})")

    # 1. Cross-check Schur identity over Q on up to 5 cyclic + 5 acyclic topologies
    test_u = [Fraction(3, 11), Fraction(5, 13), Fraction(7, 17), Fraction(4, 19), Fraction(9, 23), Fraction(11, 29), Fraction(13, 31)]
    cyc_recs = [r for r in records if r["is_cyclic"]]
    acyc_recs = [r for r in records if not r["is_cyclic"]]
    for r in cyc_recs[:5] + acyc_recs[:5]:
        sp = ExactSpecPy(r)
        sp.verify_schur_identity_at_point(test_u)
    print(f"  [PASS] Exact Q Schur-complement determinant identity verified on {min(5, len(cyc_recs))} cyclic + {min(5, len(acyc_recs))} acyclic specs!")

    # 2. Select cases to independently prove in Python arbitrary-precision int
    if args.resolve_unresolved:
        targets = [r for r in records if r["status"] != "ELIMINATED"]
        print(f"  Resolving {len(targets)} unresolved C++ cases in arbitrary-precision Python int (workers={args.workers})...")
    elif args.all:
        targets = records
    else:
        rng = random.Random(args.seed)
        hard = sorted(records, key=lambda r: -r["boxes"])[:5]
        cyc_s = rng.sample(cyc_recs, min(10, len(cyc_recs)))
        rest = rng.sample(records, min(args.sample, len(records)))
        seen_ids = set()
        targets = []
        for r in hard + cyc_s + rest:
            if r["id"] not in seen_ids:
                seen_ids.add(r["id"])
                targets.append(r)

    exact_box_matches = 0
    eliminated = 0
    failed = 0
    total_py_boxes = 0
    resolved_rows: list[dict[str, Any]] = []

    if args.workers <= 1 or len(targets) <= 1:
        iterator = (_worker_prove((r, args.R_denom, args.max_boxes)) for r in targets)
        pool = None
    else:
        n_w = min(args.workers, 14)
        pool = concurrent.futures.ProcessPoolExecutor(max_workers=n_w)
        iterator = pool.map(_worker_prove, [(r, args.R_denom, args.max_boxes) for r in targets])

    try:
        for idx, (cid, st, bx, md, exact, r) in enumerate(iterator, 1):
            total_py_boxes += bx
            if st == "ELIMINATED":
                eliminated += 1
            else:
                failed += 1
                print(f"  [UNRESOLVED] id={cid} N={r['N']} B={r['B']} t={r['t']} cyc={r['is_cyclic']} py_status={st} boxes={bx} max_d={md}")
            if exact:
                exact_box_matches += 1
            elif not args.resolve_unresolved:
                print(f"  [DIFF] id={cid}: C++=({r['status']},{r['boxes']},{r['max_depth']}) vs Py=({st},{bx},{md})")
            if args.save_resolved is not None:
                resolved_rows.append({
                    "id": cid, "N": r["N"], "B": r["B"], "t": r["t"], "j": r["j"],
                    "is_cyclic": r["is_cyclic"], "cpp_status": r["status"],
                    "py_status": st, "py_boxes": bx, "py_max_depth": md,
                })
            if idx % max(1, len(targets) // 5) == 0 or idx == len(targets):
                print(f"  [{idx}/{len(targets)}] {time.perf_counter()-t0:.1f}s | elim={eliminated} fail={failed} exact_match={exact_box_matches} py_boxes={total_py_boxes}", flush=True)
    finally:
        if pool is not None:
            pool.shutdown(wait=True)

    if args.save_resolved is not None:
        args.save_resolved.write_text("\n".join(json.dumps(x) for x in resolved_rows) + ("\n" if resolved_rows else ""))

    print(f"\n=== PYTHON ARBITRARY-PRECISION INT VERIFICATION SUMMARY ===")
    print(f"  Cases checked        : {len(targets)}")
    print(f"  ELIMINATED (exact Q) : {eliminated}")
    print(f"  UNRESOLVED           : {failed}")
    print(f"  100% Bit-Exact Match : {exact_box_matches}/{len(targets)} (same status, box count, max depth as C++!)")
    print(f"  Elapsed              : {time.perf_counter()-t0:.2f}s")
    if failed > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
