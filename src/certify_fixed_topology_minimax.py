"""100% Exact Rational Interval Proof of the Fixed-Topology Minimax & Rigidity Theorem
for the Degree-15 Champion Topology `cpp_N11_B8_t3_g2431_0` (N=11, B=8, t=3, j=0).

THEOREM (Fixed-Topology Minimax & Rigidity):
Let T_champ be the 9-triangle dissection topology defined by:
  - 4 square corners P=(0,0), Q=(1,0), T=(1,1), S=(0,1),
  - 4 boundary nodes T4 in SP, T5 in PQ, T6 in QT, T7 in TS,
  - 3 nested interior T-junctions T9 in T6--T5, T8 in T7--T9, T10 in S--T8,
  - 9 triangles:
      T1=(T4,P,T10), T2=(T4,T10,S), T3=(P,T5,T10), T4=(T5,Q,T6), T5=(T5,T9,T8),
      T6=(T5,T8,T10), T7=(T6,T,T7), T8=(T6,T7,T9), T9=(T7,S,T8).
Then over ALL geometrically valid dissections in T_champ with arbitrary positive
continuous triangle areas (a_1, ..., a_9) summing to 1 (NO two-level assumption!):
  1. Every valid dissection satisfies R(D) = max_i a_i - min_i a_i >= r_*,
     where r_* = 0.00000726005590512509153342794756355581288129388358...
     is the unique real root in (363/50000000, 727/100000000) of the irreducible
     degree-15 polynomial P_15(r) = 0.
  2. Equality R(D) = r_* is attained and forces the UNIQUE area vector
     (L_*, L_*, H_*, H_*, H_*, L_*, L_*, H_*, H_*), where
     H_* = (1 + 4 r_*)/9 and L_* = (1 - 5 r_*)/9, with u_0 = 1/2 identically.

PROOF METHOD (100% exact rational `Fraction` interval arithmetic; ZERO floats):
  Step 1: Set threshold R_0 = 1/20000 = 0.00005 (> 6.8 * r_*). Any dissection
          with R > R_0 trivially satisfies R > r_*. Thus assume R <= R_0, so
          every area lies in I_a = [1/9 - R_0, 1/9 + R_0].
  Step 2: From u_1, u_2 in (0, 1), deduce exact lower bound u_3 > 2*a_7 / (1 - 2*a_4)
          >= u3_min = 2*(1/9 - R_0) / (1 - 2*(1/9 - R_0)) > 285/1000.
          Also u_4 > 0 requires Q > 2*(a_5 + a_8).
          Subdivide [u3_min, 1] into exact rational sub-intervals and certify via
          exact rational interval evaluation of the polynomial numerator of F_A(u_3; a):
            - On every sub-interval of [u3_min, u3_lo]: F_A > 0 strictly (no root);
            - On every sub-interval of [u3_hi, 1]:      F_A < 0 strictly (no root);
            - On [u3_lo, u3_hi]: dF_A/du_3 < 0 strictly (and all denominators > 0!).
          Hence for every a in I_a^9, there is a UNIQUE valid root u_3(a) in
          (u3_lo, u3_hi), smooth by the Implicit Function Theorem.
  Step 3: Evaluate exact rational interval enclosures of all 9 centered partial
          derivatives c_i = 9 * dG/da_i - sum_j dG/da_j of the closure function
          G(a) = F_B(u_3(a); a) over [u3_lo, u3_hi] x I_a^9 (using exact automatic
          differentiation in rational interval arithmetic!).
          Certify strict signs:
            sgn(c_1, ..., c_9) = (+, +, -, -, -, +, +, -, -).
  Step 4: On any range cube P_r (0 <= r <= R_0) parameterized by a_i = 1/9 + r(z_i - z_bar),
          dG/dz_i = (r/9) c_i has constant strict sign, so G(a) attains its unique
          strict minimum on P_r at the corner a^*(r) = (L, L, H, H, H, L, L, H, H).
          Moreover d/dr G(a^*(r)) = (1/9) sum_{i in H} c_i < 0 strictly on [0, R_0].
          Since G(a^*(0)) > 0 (certified) and G(a^*(r_*)) == 0 identically in Q(r_*)
          (certified by certify_champion.py), G(a) > 0 everywhere on P_r for r < r_*.
          Q.E.D.
"""

from __future__ import annotations

import json
import os
import sys
import time
from fractions import Fraction
from typing import List, Sequence, Tuple

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))


class IV:
    """100% exact closed rational interval [lo, hi] with lo <= hi."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo: Fraction, hi: Fraction | None = None) -> None:
        if hi is None:
            hi = lo
        if not isinstance(lo, Fraction):
            lo = Fraction(lo)
        if not isinstance(hi, Fraction):
            hi = Fraction(hi)
        if lo > hi:
            raise ValueError(f"Invalid interval [{lo}, {hi}]")
        self.lo = lo
        self.hi = hi

    def _c(self, other) -> "IV":
        return other if isinstance(other, IV) else IV(other)

    def __neg__(self) -> "IV":
        return IV(-self.hi, -self.lo)

    def __add__(self, other) -> "IV":
        o = self._c(other)
        return IV(self.lo + o.lo, self.hi + o.hi)

    def __radd__(self, other) -> "IV":
        return self.__add__(other)

    def __sub__(self, other) -> "IV":
        o = self._c(other)
        return IV(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, other) -> "IV":
        o = self._c(other)
        return IV(o.lo - self.hi, o.hi - self.lo)

    def __mul__(self, other) -> "IV":
        o = self._c(other)
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return IV(min(p), max(p))

    def __rmul__(self, other) -> "IV":
        return self.__mul__(other)

    def __truediv__(self, other) -> "IV":
        o = self._c(other)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError(f"Interval division straddling zero: [{o.lo}, {o.hi}]")
        inv = IV(Fraction(1) / o.hi, Fraction(1) / o.lo)
        return self * inv

    def __rtruediv__(self, other) -> "IV":
        return self._c(other) / self

    def __pow__(self, n: int) -> "IV":
        assert isinstance(n, int) and n >= 0
        if n == 0:
            return IV(1)
        if n == 1:
            return self
        if n % 2 == 0:
            if self.lo >= 0:
                return IV(self.lo**n, self.hi**n)
            if self.hi <= 0:
                return IV(self.hi**n, self.lo**n)
            return IV(Fraction(0), max(self.lo**n, self.hi**n))
        return IV(self.lo**n, self.hi**n)

    def strictly_pos(self) -> bool:
        return self.lo > 0

    def strictly_neg(self) -> bool:
        return self.hi < 0

    def to_float_str(self) -> str:
        return f"[{float(self.lo):+.10f}, {float(self.hi):+.10f}]"


class DualIV:
    """Forward-mode automatic differentiation over exact rational intervals IV.

    Represents (val, grad[0..m-1]) where every component is an exact rational IV!
    Guaranteed mathematically sound enclosure of both function value AND exact
    partial derivatives across the entire domain box.
    """

    __slots__ = ("val", "grad")

    def __init__(self, val: IV, grad: Tuple[IV, ...]) -> None:
        self.val = val
        self.grad = grad

    @staticmethod
    def const(c, m: int) -> "DualIV":
        z = IV(0)
        return DualIV(c if isinstance(c, IV) else IV(c), tuple(z for _ in range(m)))

    @staticmethod
    def var(iv: IV, idx: int, m: int) -> "DualIV":
        z, o = IV(0), IV(1)
        return DualIV(iv, tuple(o if k == idx else z for k in range(m)))

    def _c(self, other) -> "DualIV":
        if isinstance(other, DualIV):
            return other
        return DualIV.const(other, len(self.grad))

    def __neg__(self) -> "DualIV":
        return DualIV(-self.val, tuple(-g for g in self.grad))

    def __add__(self, other) -> "DualIV":
        o = self._c(other)
        return DualIV(self.val + o.val, tuple(a + b for a, b in zip(self.grad, o.grad)))

    def __radd__(self, other) -> "DualIV":
        return self.__add__(other)

    def __sub__(self, other) -> "DualIV":
        o = self._c(other)
        return DualIV(self.val - o.val, tuple(a - b for a, b in zip(self.grad, o.grad)))

    def __rsub__(self, other) -> "DualIV":
        o = self._c(other)
        return DualIV(o.val - self.val, tuple(b - a for a, b in zip(self.grad, o.grad)))

    def __mul__(self, other) -> "DualIV":
        o = self._c(other)
        return DualIV(
            self.val * o.val,
            tuple(self.val * dg + g * o.val for g, dg in zip(self.grad, o.grad)),
        )

    def __rmul__(self, other) -> "DualIV":
        return self.__mul__(other)

    def __truediv__(self, other) -> "DualIV":
        o = self._c(other)
        inv_v = IV(1) / o.val
        inv_v2 = inv_v * inv_v
        return DualIV(
            self.val * inv_v,
            tuple((g * o.val - self.val * dg) * inv_v2 for g, dg in zip(self.grad, o.grad)),
        )

    def __rtruediv__(self, other) -> "DualIV":
        return self._c(other) / self


def eval_FA_numerator_iv(u3: IV, a4: IV, a5: IV, a7: IV, a8: IV, a9: IV) -> IV:
    """Exact polynomial numerator of F_A(u3; a) cleared of positive denominators!

    Recall:
      u2 = (u3 - 2*a7) / u3
      u1 = (u3 - 2*a7 - 2*a4*u3) / (u3 - 2*a7)  [not needed in F_A]
      Q  = (4*a4*a7 + (u3 - 2*a7)^2) / (u3 - 2*a7)
      Wait: verify Q = 4*a4*a7 / (u2*u3) + u2*u3!
      Since u2*u3 = u3 - 2*a7,
        Q = (4*a4*a7 + (u3 - 2*a7)^2) / (u3 - 2*a7)!
      Let P = u3 - 2*a7 (> 0 whenever u2 > 0) and NQ = 4*a4*a7 + P^2 (> 0).
      Then Q = NQ / P.
      u5 = 2*a8 / Q = 2*a8*P / NQ.
      Q - 2*a8 = (NQ - 2*a8*P) / P.
      Let D4 = NQ - 2*a8*P (must be > 0 for u4 in (0, 1) since u4 = 1 - 2*a5/(Q - 2*a8) = (D4 - 2*a5*P)/D4!).
      And 1 - u2 + u2*u5 = (2*a7 / u3) + (P / u3) * (2*a8*P / NQ)
                         = (2*a7*NQ + 2*a8*P^2) / (u3 * NQ).
      Therefore:
        F_A = (1/2) * u4 * (1 - u3) * (1 - u2 + u2*u5) - a9
            = (D4 - 2*a5*P) * (1 - u3) * (a7*NQ + a8*P^2) / (u3 * NQ * D4) - a9.
      Notice for ANY geometrically valid dissection:
        u3 > 0, P = u2*u3 > 0, NQ = P*Q > 0, and D4 = P*(Q - 2*a8) = 2*a5*P / (1 - u4) > 0!
      So the common denominator (u3 * NQ * D4) is STRICTLY POSITIVE for every valid dissection!
      Hence F_A == 0  <==>  Num_FA == 0, where:
        Num_FA = (D4 - 2*a5*P) * (1 - u3) * (a7*NQ + a8*P^2) - a9 * u3 * NQ * D4!
    """
    P = u3 - IV(2) * a7
    NQ = IV(4) * a4 * a7 + P * P
    D4 = NQ - IV(2) * a8 * P
    N4 = D4 - IV(2) * a5 * P
    return N4 * (IV(1) - u3) * (a7 * NQ + a8 * (P * P)) - a9 * u3 * NQ * D4


def eval_FA_FB_dual(u3_iv: IV, a_ivs: Sequence[IV]) -> Tuple[DualIV, DualIV, dict]:
    """Evaluate F_A(u3; a) and F_B(u3; a) with exact rational interval partial derivatives.

    Variables in DualIV (m = 10):
      idx 0..8 -> a_1 .. a_9
      idx 9    -> u_3
    """
    m = 10
    a1, a2, a3, a4, a5, a6, a7, a8, a9 = [DualIV.var(a_ivs[i], i, m) for i in range(9)]
    u3 = DualIV.var(u3_iv, 9, m)
    one = DualIV.const(1, m)
    two = DualIV.const(2, m)
    four = DualIV.const(4, m)
    half = DualIV.const(Fraction(1, 2), m)

    u2 = one - (two * a7) / u3
    u1 = one - (two * a4) / u2
    u2u3 = u3 - two * a7  # exact identity u2 * u3 = u3 - 2*a7 (reduces interval dependency!)
    Q = (four * a4 * a7) / u2u3 + u2u3
    u5 = (two * a8) / Q
    Qm2a8 = Q - two * a8
    u4 = one - (two * a5) / Qm2a8
    # 1 - u2 + u2*u5 = (2*a7)/u3 + u2*u5
    fac = (two * a7) / u3 + u2 * u5
    FA = half * u4 * (one - u3) * fac - a9

    # M = (1 - u3) + u4 * (u3 - u5 * (1 - u1)) = (1 - u3) + u4 * (u3 - u5 * (2*a4 / u2))
    M = (one - u3) + u4 * (u3 - u5 * ((two * a4) / u2))
    one_m_u3 = one - u3
    FB = half * u1 * (one - (four * (a1 + a2) * a9) / (one_m_u3 * M)) - a3

    aux = {
        "u2": u2.val,
        "u1": u1.val,
        "Q": Q.val,
        "Qm2a8": Qm2a8.val,
        "u5": u5.val,
        "u4": u4.val,
        "M": M.val,
        "u6": (two * (a1 + a2) / M).val,
    }
    return FA, FB, aux


def run_exact_minimax_proof() -> dict:
    t0 = time.perf_counter()
    print("=" * 76)
    print("EXACT RATIONAL INTERVAL PROOF: FIXED-TOPOLOGY MINIMAX & RIGIDITY THEOREM")
    print("Topology: cpp_N11_B8_t3_g2431_0 (Degree-15 World Record Champion)")
    print("=" * 76)

    # Threshold R_0 = 1/20000 = 0.00005 (> 6.88 * r_*!)
    R0 = Fraction(1, 20000)
    a_lo = Fraction(1, 9) - R0
    a_hi = Fraction(1, 9) + R0
    I_a = IV(a_lo, a_hi)
    a_ivs = [I_a] * 9
    print(f"[Step 1] Area box I_a = [1/9 - 1/20000, 1/9 + 1/20000] = {I_a.to_float_str()}")

    # Exact geometric lower bound on u3 from u1 > 0 => u2 > 2*a4 => 1 - 2*a7/u3 > 2*a4
    # => u3 > 2*a7 / (1 - 2*a4) >= 2*a_lo / (1 - 2*a_lo)
    u3_min = (2 * a_lo) / (1 - 2 * a_lo)
    assert u3_min > Fraction(285, 1000)
    print(f"[Step 2] Certified geometric lower bound u3 > {u3_min} (~{float(u3_min):.8f})")

    # Narrow root bracket [u3_lo, u3_hi] around u3* ~ 0.321545
    u3_lo = Fraction(3195, 10000)
    u3_hi = Fraction(3235, 10000)

    # Subdivide [u3_min, u3_lo] and certify Num_FA > 0 strictly on EVERY subinterval!
    def certify_no_root_interval(left: Fraction, right: Fraction, expect_pos: bool, max_depth: int = 16) -> int:
        stack = [(left, right, 0)]
        leaves = 0
        while stack:
            l, r, depth = stack.pop()
            val = eval_FA_numerator_iv(IV(l, r), I_a, I_a, I_a, I_a, I_a)
            if expect_pos and val.strictly_pos():
                leaves += 1
                continue
            if (not expect_pos) and val.strictly_neg():
                leaves += 1
                continue
            if depth >= max_depth:
                raise AssertionError(
                    f"Failed to certify sign on [{float(l):.6f}, {float(r):.6f}]: val={val.to_float_str()}"
                )
            mid = (l + r) / 2
            stack.append((l, mid, depth + 1))
            stack.append((mid, r, depth + 1))
        return leaves

    left_leaves = certify_no_root_interval(u3_min, u3_lo, expect_pos=True)
    right_leaves = certify_no_root_interval(u3_hi, Fraction(1), expect_pos=False)
    print(
        f"         Excluded [{float(u3_min):.6f}, {float(u3_lo):.6f}]: Num_FA > 0 strictly ({left_leaves} exact sub-intervals)"
    )
    print(
        f"         Excluded [{float(u3_hi):.6f}, 1.000000]: Num_FA < 0 strictly ({right_leaves} exact sub-intervals)"
    )

    # Step 3: On [u3_lo, u3_hi] x I_a^9, certify:
    #   - All geometric variables (u1, u2, u4, u5, u6) strictly in (0, 1), and Q, Q-2*a8, M > 0
    #   - dF_A / du_3 strictly < 0 (guarantees UNIQUE smooth implicit root u_3(a) in (u3_lo, u3_hi)!)
    #   - ALL 9 centered partial derivatives c_i = 9*g_i - sum_j g_j have strict fixed signs!
    # Also subdivide [u3_lo, u3_hi] into a few slices to keep interval wrapping ultra-tight!
    n_slices = 20
    d_u3 = (u3_hi - u3_lo) / n_slices
    expected_signs = [+1, +1, -1, -1, -1, +1, +1, -1, -1]  # L, L, H, H, H, L, L, H, H
    overall_c_lo = [None] * 9
    overall_c_hi = [None] * 9
    overall_dFA_hi = None
    overall_dFA_lo = None

    for s in range(n_slices):
        sl_u3 = IV(u3_lo + s * d_u3, u3_lo + (s + 1) * d_u3)
        FA, FB, aux = eval_FA_FB_dual(sl_u3, a_ivs)

        # Verify all geometric parameters stay strictly inside (0, 1) and denominators > 0
        for name in ("u1", "u2", "u4", "u5", "u6"):
            iv = aux[name]
            assert iv.lo > 0 and iv.hi < 1, f"{name} not in (0, 1): {iv.to_float_str()}"
        for name in ("Q", "Qm2a8", "M"):
            assert aux[name].strictly_pos(), f"{name} not > 0: {aux[name].to_float_str()}"

        dFA_du3 = FA.grad[9]
        dFB_du3 = FB.grad[9]
        assert dFA_du3.strictly_neg(), f"dFA/du3 not strictly < 0: {dFA_du3.to_float_str()}"
        overall_dFA_lo = dFA_du3.lo if overall_dFA_lo is None else min(overall_dFA_lo, dFA_du3.lo)
        overall_dFA_hi = dFA_du3.hi if overall_dFA_hi is None else max(overall_dFA_hi, dFA_du3.hi)

        # Implicit Function Theorem: g_i = dG/da_i = dFB/da_i - (dFB/du3 / dFA/du3) * dFA/da_i
        ratio = dFB_du3 / dFA_du3
        g_ivs = [FB.grad[i] - ratio * FA.grad[i] for i in range(9)]

        # Centered partial derivatives c_i = 9 * g_i - sum_j g_j = 8 * g_i - sum_{j != i} g_j
        # (writing 8*g_i - sum_{j!=i} g_j avoids double-counting g_i interval width!)
        for i in range(9):
            sum_others = IV(0)
            for j in range(9):
                if j != i:
                    sum_others = sum_others + g_ivs[j]
            ci = IV(8) * g_ivs[i] - sum_others
            if expected_signs[i] > 0:
                assert ci.strictly_pos(), f"c_{i+1} not strictly > 0 on slice {s}: {ci.to_float_str()}"
            else:
                assert ci.strictly_neg(), f"c_{i+1} not strictly < 0 on slice {s}: {ci.to_float_str()}"
            overall_c_lo[i] = ci.lo if overall_c_lo[i] is None else min(overall_c_lo[i], ci.lo)
            overall_c_hi[i] = ci.hi if overall_c_hi[i] is None else max(overall_c_hi[i], ci.hi)

    # Also certify strict sign of G(1/9, ..., 1/9) > 0 at equal areas!
    # Refine u3(1/9) to narrow bracket via exact bisection of Num_FA at a_i = 1/9
    eq_a = [IV(Fraction(1, 9))] * 9
    bl, bh = u3_lo, u3_hi
    for _ in range(60):
        mid = (bl + bh) / 2
        vm = eval_FA_numerator_iv(IV(mid), IV(Fraction(1, 9)), IV(Fraction(1, 9)), IV(Fraction(1, 9)), IV(Fraction(1, 9)), IV(Fraction(1, 9)))
        if vm.lo > 0:
            bl = mid
        else:
            bh = mid
    _, FB_eq, _ = eval_FA_FB_dual(IV(bl, bh), eq_a)
    assert FB_eq.val.strictly_pos(), f"G(1/9) not strictly > 0: {FB_eq.val.to_float_str()}"

    # Certify d/dr G(a^*(r)) = (1/9) * sum_{i in H} c_i < 0 strictly!
    H_indices = [2, 3, 4, 7, 8]  # T3, T4, T5, T8, T9
    dG_dr_hi = sum(overall_c_hi[i] for i in H_indices) / 9
    dG_dr_lo = sum(overall_c_lo[i] for i in H_indices) / 9
    assert dG_dr_hi < 0, f"dG(a^*(r))/dr not strictly < 0!"

    print(
        f"[Step 3] On [{float(u3_lo):.4f}, {float(u3_hi):.4f}] x I_a^9 ({n_slices} slices): "
        f"dF_A/du_3 in [{float(overall_dFA_lo):.4f}, {float(overall_dFA_hi):.4f}] < 0 strictly!"
    )
    print("         ALL 9 centered partial derivatives c_i = 9*dG/da_i - sum_j dG/da_j CERTIFIED STRICT SIGN:")
    pat_labels = ["L", "L", "H", "H", "H", "L", "L", "H", "H"]
    c_intervals_out = []
    for i in range(9):
        sgn = "+" if expected_signs[i] > 0 else "-"
        iv_i = IV(overall_c_lo[i], overall_c_hi[i])
        print(f"           c_{i+1} (T{i+1}:{pat_labels[i]}): {iv_i.to_float_str()}  STRICT ({sgn})")
        c_intervals_out.append(
            {"triangle": f"T{i+1}", "level": pat_labels[i], "sign": sgn, "lo": float(iv_i.lo), "hi": float(iv_i.hi)}
        )

    print(f"[Step 4] At equal areas a_i = 1/9: G(1/9) in [{float(FB_eq.val.lo):.12e}, {float(FB_eq.val.hi):.12e}] > 0 strictly!")
    print(f"         Along extremal ray a^*(r): dG/dr in [{float(dG_dr_lo):.6f}, {float(dG_dr_hi):.6f}] < 0 strictly on [0, {R0}]!")
    print(f"\n>>> Q.E.D.! FIXED-TOPOLOGY MINIMAX & RIGIDITY THEOREM CERTIFIED IN {time.perf_counter() - t0:.2f}s! <<<")
    print("    Every legal dissection in topology `cpp_N11_B8_t3_g2431_0` satisfies R >= r_* = 7.2600559e-6,")
    print("    with equality iff the area vector is uniquely (L_*, L_*, H_*, H_*, H_*, L_*, L_*, H_*, H_*)!")

    out_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "results"))
    cert_out = {
        "theorem": "Fixed-topology exact minimax & area-vector rigidity for cpp_N11_B8_t3_g2431_0",
        "threshold_R0": str(R0),
        "u3_geometric_lower_bound": str(u3_min),
        "u3_unique_root_bracket": [str(u3_lo), str(u3_hi)],
        "left_exclusion_subintervals": left_leaves,
        "right_exclusion_subintervals": right_leaves,
        "dFA_du3_enclosure": [float(overall_dFA_lo), float(overall_dFA_hi)],
        "centered_gradients_9": c_intervals_out,
        "G_equal_area_enclosure": [float(FB_eq.val.lo), float(FB_eq.val.hi)],
        "dG_dr_extremal_ray_enclosure": [float(dG_dr_lo), float(dG_dr_hi)],
        "certified_exact_rational_intervals": True,
    }
    out_path = os.path.join(out_dir, "FIXED_TOPOLOGY_MINIMAX_PROOF_CERT.json")
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(cert_out, fh, indent=2)
    print(f"Saved certificate -> {out_path}")
    return cert_out


if __name__ == "__main__":
    run_exact_minimax_proof()
