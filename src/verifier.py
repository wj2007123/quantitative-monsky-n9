"""Zero-cheating exact geometric verifier for unit-square triangle dissections.

Mathematical theorem (necessary and sufficient condition):
A collection of n triangles T_1, ..., T_n in R^2 is a genuine dissection of the
unit square Q = [0, 1]^2 (allowing T-junctions / non-edge-to-edge dissections)
if and only if:
  1. Containment: every vertex (x, y) satisfies 0 <= x <= 1 and 0 <= y <= 1.
  2. Nondegeneracy: every triangle has strictly positive area (> 0).
  3. Disjoint interiors: for every pair i < j, int(T_i) cap int(T_j) = empty.
     By the Minkowski-difference Separating Axis Theorem in R^2, for two CCW
     triangles T_1, T_2 with positive area, int(T_1) cap int(T_2) = empty iff
     at least one directed edge (P -> Q) of T_1 satisfies orient(P, Q, W) <= 0
     for all vertices W of T_2, OR symmetrically for an edge of T_2.
  4. Exact coverage: sum_{i=1}^n area(T_i) = 1. (Since Q \ union(T_i) is
     relatively open in Q and has Lebesgue measure 0, it must be empty.)

Verification tiers:
  - EXACT_RATIONAL:  Python fractions.Fraction (100% certified, zero rounding).
  - EXACT_ALGEBRAIC: Exact number field Q(alpha) with irreducible minimal
                     polynomial p(alpha) = 0 and certified rational isolating
                     interval (100% certified, zero floating-point trust).
  - MPMATH:          Arbitrary-precision floating point (default 80 digits);
                     diagnostic only, never counts as formal proof.
  - FAST_FLOAT:      IEEE 754 float64 screening + exact float64 overlap area
                     diagnostic; never counts as formal proof.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from typing import Any, Iterable, List, Optional, Sequence, Tuple, Union

import mpmath as mp
import numpy as np


# ---------------------------------------------------------------------------
# World-record benchmark polynomial from M. Li (2026), arXiv:2609.22693
# p_9(r) = 4864 r^4 - 824 r^3 - 18804 r^2 - 7850 r + 1
# Unique root r_9 in (0.000127, 0.000128); strictly decreasing on [0, 1/100].
# ---------------------------------------------------------------------------
R9_POLY_COEFFS_ASC: Tuple[Fraction, ...] = (
    Fraction(1),
    Fraction(-7850),
    Fraction(-18804),
    Fraction(-824),
    Fraction(4864),
)
R9_ISOLATING_INTERVAL: Tuple[Fraction, Fraction] = (
    Fraction(127, 10**6),
    Fraction(128, 10**6),
)


def eval_poly_asc(coeffs: Sequence[Fraction], x: Fraction) -> Fraction:
    """Evaluate polynomial sum_k coeffs[k] * x^k using Horner's method."""
    acc = Fraction(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def rational_beats_r9(r: Fraction) -> bool:
    """Certify exact rational inequality 0 <= r < r_9.

    Proof: On [0, 1/100], p_9'(r) = 19456 r^3 - 2472 r^2 - 37608 r - 7850
    satisfies 19456 r^3 <= 0.019456 < 7850, so p_9'(r) < 0 strictly.
    Moreover p_9(0) = 1 > 0 and p_9(1/100) < 0, with unique root r_9 in
    (0.000127, 0.000128). Hence for r >= 0, r < r_9 iff r < 1/100 and p_9(r) > 0.
    """
    if r < 0:
        return False
    if r >= Fraction(1, 100):
        return False
    return eval_poly_asc(R9_POLY_COEFFS_ASC, r) > 0


# ---------------------------------------------------------------------------
# Exact univariate polynomial arithmetic over Q for NumberField Q(alpha)
# ---------------------------------------------------------------------------
def _poly_trim(p: List[Fraction]) -> List[Fraction]:
    out = list(p)
    while out and out[-1] == 0:
        out.pop()
    return out


def _poly_add(a: Sequence[Fraction], b: Sequence[Fraction]) -> List[Fraction]:
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] += b[i]
    return _poly_trim(res)


def _poly_sub(a: Sequence[Fraction], b: Sequence[Fraction]) -> List[Fraction]:
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] -= b[i]
    return _poly_trim(res)


def _poly_mul(a: Sequence[Fraction], b: Sequence[Fraction]) -> List[Fraction]:
    if not a or not b:
        return []
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca == 0:
            continue
        for j, cb in enumerate(b):
            if cb != 0:
                res[i + j] += ca * cb
    return _poly_trim(res)


def _poly_divmod(
    a: Sequence[Fraction], b: Sequence[Fraction]
) -> Tuple[List[Fraction], List[Fraction]]:
    rem = _poly_trim(list(a))
    div = _poly_trim(list(b))
    if not div:
        raise ZeroDivisionError("Polynomial division by zero")
    deg_b = len(div) - 1
    lc_b = div[-1]
    if len(rem) - 1 < deg_b:
        return [], rem
    quot = [Fraction(0)] * (len(rem) - deg_b)
    while rem and len(rem) - 1 >= deg_b:
        deg_r = len(rem) - 1
        coeff = rem[-1] / lc_b
        shift = deg_r - deg_b
        quot[shift] = coeff
        for i in range(deg_b + 1):
            rem[shift + i] -= coeff * div[i]
        rem = _poly_trim(rem)
    return _poly_trim(quot), rem


def _poly_egcd(
    a: Sequence[Fraction], b: Sequence[Fraction]
) -> Tuple[List[Fraction], List[Fraction], List[Fraction]]:
    """Extended Euclidean algorithm returning monic gcd g and u, v with u*a + v*b = g."""
    r0, r1 = _poly_trim(list(a)), _poly_trim(list(b))
    s0, s1 = [Fraction(1)], []
    t0, t1 = [], [Fraction(1)]
    while r1:
        q, r2 = _poly_divmod(r0, r1)
        r0, r1 = r1, r2
        s0, s1 = s1, _poly_sub(s0, _poly_mul(q, s1))
        t0, t1 = t1, _poly_sub(t0, _poly_mul(q, t1))
    if r0:
        inv_lc = Fraction(1) / r0[-1]
        r0 = [c * inv_lc for c in r0]
        s0 = [c * inv_lc for c in s0]
        t0 = [c * inv_lc for c in t0]
    return r0, s0, t0


def _poly_deriv(p: Sequence[Fraction]) -> List[Fraction]:
    if len(p) <= 1:
        return []
    return _poly_trim([p[i] * i for i in range(1, len(p))])


def _sturm_sign_changes(seq: List[List[Fraction]], x: Fraction) -> int:
    vals = []
    for poly in seq:
        v = eval_poly_asc(poly, x)
        if v != 0:
            vals.append(1 if v > 0 else -1)
    changes = 0
    for i in range(len(vals) - 1):
        if vals[i] * vals[i + 1] < 0:
            changes += 1
    return changes


def _count_real_roots_sturm(
    p: Sequence[Fraction], lo: Fraction, hi: Fraction
) -> int:
    """Count distinct real roots of square-free p in (lo, hi] via Sturm's theorem."""
    p0 = _poly_trim(list(p))
    p1 = _poly_deriv(p0)
    seq = [p0, p1]
    while seq[-1]:
        _, rem = _poly_divmod(seq[-2], seq[-1])
        if not rem:
            break
        seq.append([-c for c in rem])
    return _sturm_sign_changes(seq, lo) - _sturm_sign_changes(seq, hi)


def _interval_eval_poly(
    coeffs: Sequence[Fraction], lo: Fraction, hi: Fraction
) -> Tuple[Fraction, Fraction]:
    """Rigorous exact rational interval enclosure of poly(x) for x in [lo, hi]."""
    if not coeffs:
        return Fraction(0), Fraction(0)
    # Horner interval evaluation: exact, monotonic-free, guaranteed sound enclosure.
    acc_lo = coeffs[-1]
    acc_hi = coeffs[-1]
    for c in reversed(coeffs[:-1]):
        prods = (acc_lo * lo, acc_lo * hi, acc_hi * lo, acc_hi * hi)
        acc_lo = min(prods) + c
        acc_hi = max(prods) + c
    return acc_lo, acc_hi


class RealNumberField:
    """Exact real algebraic number field Q(alpha) with certified root isolation.

    Represents the field generated by the unique real root `alpha` of a
    square-free (typically irreducible) polynomial `min_poly` in Q[x] inside
    the open rational interval `(lo, hi)`.

    Note on irreducibility: if `min_poly` is irreducible over Q, every nonzero
    reduced polynomial g(x) with deg(g) < deg(min_poly) has gcd(g, min_poly) = 1
    and is therefore guaranteed nonzero at alpha. Even if a reducible square-free
    polynomial were passed, we check gcd(g, min_poly) == 1 before inverting and
    raise ValueError if a nontrivial factor is hit.
    """

    def __init__(
        self,
        min_poly_asc: Sequence[Union[int, Fraction]],
        lo: Union[int, Fraction],
        hi: Union[int, Fraction],
        verify_irreducible: bool = True,
    ) -> None:
        self.min_poly = _poly_trim([Fraction(c) for c in min_poly_asc])
        if len(self.min_poly) < 2:
            raise ValueError("Minimal polynomial must have degree >= 1")
        # Normalize to monic for clean reductions
        lc = self.min_poly[-1]
        self.min_poly = [c / lc for c in self.min_poly]
        self.degree = len(self.min_poly) - 1

        # Verify square-free: gcd(p, p') == 1
        g, _, _ = _poly_egcd(self.min_poly, _poly_deriv(self.min_poly))
        if len(g) != 1:
            raise ValueError("Polynomial must be square-free")

        if verify_irreducible:
            import sympy as sp

            x_sym = sp.Symbol("x")
            expr = sum(
                sp.Rational(c.numerator, c.denominator) * x_sym**i
                for i, c in enumerate(self.min_poly)
            )
            poly_sp = sp.Poly(expr, x_sym, domain=sp.QQ)
            if not poly_sp.is_irreducible:
                raise ValueError(
                    f"Minimal polynomial is NOT irreducible over Q: {poly_sp.factor_list()}"
                )

        self.lo = Fraction(lo)
        self.hi = Fraction(hi)
        if not (self.lo < self.hi):
            raise ValueError("Isolating interval must satisfy lo < hi")

        v_lo = eval_poly_asc(self.min_poly, self.lo)
        v_hi = eval_poly_asc(self.min_poly, self.hi)
        if v_lo == 0 or v_hi == 0 or v_lo * v_hi > 0:
            raise ValueError(
                "Endpoints must strictly bracket a sign change of min_poly"
            )
        n_roots = _count_real_roots_sturm(self.min_poly, self.lo, self.hi)
        if n_roots != 1:
            raise ValueError(
                f"Expected exactly 1 real root in ({self.lo}, {self.hi}), found {n_roots}"
            )
        self._sign_lo = 1 if v_lo > 0 else -1

    def refine(self, steps: int = 16) -> None:
        """Tighten isolating interval [lo, hi] by exact rational bisection."""
        for _ in range(steps):
            mid = (self.lo + self.hi) / 2
            vm = eval_poly_asc(self.min_poly, mid)
            if vm == 0:
                # Impossible for irreducible degree >= 2, but handle degree 1
                self.lo = mid
                self.hi = mid
                return
            sm = 1 if vm > 0 else -1
            if sm == self._sign_lo:
                self.lo = mid
            else:
                self.hi = mid

    def element(self, coeffs_asc: Sequence[Union[int, Fraction]]) -> "NFElement":
        raw = [Fraction(c) for c in coeffs_asc]
        _, rem = _poly_divmod(raw, self.min_poly)
        return NFElement(self, rem)

    def rational(self, val: Union[int, Fraction]) -> "NFElement":
        f = Fraction(val)
        return NFElement(self, [f] if f != 0 else [])

    def generator(self) -> "NFElement":
        return self.element([0, 1])

    def sign_of(self, coeffs: Sequence[Fraction]) -> int:
        """Certified exact sign in {-1, 0, +1} of element represented by `coeffs`."""
        poly = _poly_trim(list(coeffs))
        if not poly:
            return 0
        if len(poly) == 1:
            return 1 if poly[0] > 0 else -1

        # Guarantee gcd(poly, min_poly) == 1 so poly(alpha) != 0
        g, _, _ = _poly_egcd(poly, self.min_poly)
        if len(g) != 1:
            raise ValueError(
                "Zero divisor encountered; minimal polynomial is not irreducible"
            )

        # Refine isolating interval until exact interval enclosure excludes 0
        for _ in range(500):
            elo, ehi = _interval_eval_poly(poly, self.lo, self.hi)
            if elo > 0:
                return 1
            if ehi < 0:
                return -1
            self.refine(16)
        raise RuntimeError("Failed to certify sign within bisection limit")

    def to_mpf(self, coeffs: Sequence[Fraction], dps: int = 60) -> mp.mpf:
        """High-precision decimal approximation of an element."""
        target_width = Fraction(1, 10 ** (dps + 5))
        while self.hi - self.lo > target_width:
            self.refine(32)
        with mp.workdps(dps + 15):
            mid = (self.lo + self.hi) / 2
            x_mp = mp.mpf(mid.numerator) / mp.mpf(mid.denominator)
            acc = mp.mpf(0)
            for c in reversed(coeffs):
                acc = acc * x_mp + mp.mpf(c.numerator) / mp.mpf(c.denominator)
        with mp.workdps(dps):
            return +acc


class NFElement:
    """Exact element of a RealNumberField Q(alpha)."""

    __slots__ = ("field", "coeffs")

    def __init__(self, field: RealNumberField, coeffs: Sequence[Fraction]) -> None:
        self.field = field
        self.coeffs = tuple(_poly_trim(list(coeffs)))

    def _coerce(self, other: Any) -> "NFElement":
        if isinstance(other, NFElement):
            if other.field is not self.field:
                raise TypeError("Cannot mix elements from different number fields")
            return other
        if isinstance(other, (int, Fraction)):
            return self.field.rational(other)
        return NotImplemented

    def __neg__(self) -> "NFElement":
        return NFElement(self.field, [-c for c in self.coeffs])

    def __add__(self, other: Any) -> "NFElement":
        o = self._coerce(other)
        if o is NotImplemented:
            return NotImplemented
        return NFElement(self.field, _poly_add(self.coeffs, o.coeffs))

    def __radd__(self, other: Any) -> "NFElement":
        return self.__add__(other)

    def __sub__(self, other: Any) -> "NFElement":
        o = self._coerce(other)
        if o is NotImplemented:
            return NotImplemented
        return NFElement(self.field, _poly_sub(self.coeffs, o.coeffs))

    def __rsub__(self, other: Any) -> "NFElement":
        o = self._coerce(other)
        if o is NotImplemented:
            return NotImplemented
        return NFElement(self.field, _poly_sub(o.coeffs, self.coeffs))

    def __mul__(self, other: Any) -> "NFElement":
        o = self._coerce(other)
        if o is NotImplemented:
            return NotImplemented
        prod = _poly_mul(self.coeffs, o.coeffs)
        _, rem = _poly_divmod(prod, self.field.min_poly)
        return NFElement(self.field, rem)

    def __rmul__(self, other: Any) -> "NFElement":
        return self.__mul__(other)

    def inv(self) -> "NFElement":
        if not self.coeffs:
            raise ZeroDivisionError("Division by zero in number field")
        g, u, _ = _poly_egcd(self.coeffs, self.field.min_poly)
        if len(g) != 1:
            raise ZeroDivisionError("Element is a zero divisor")
        _, rem = _poly_divmod(u, self.field.min_poly)
        return NFElement(self.field, rem)

    def __truediv__(self, other: Any) -> "NFElement":
        o = self._coerce(other)
        if o is NotImplemented:
            return NotImplemented
        return self * o.inv()

    def __rtruediv__(self, other: Any) -> "NFElement":
        o = self._coerce(other)
        if o is NotImplemented:
            return NotImplemented
        return o * self.inv()

    def sign(self) -> int:
        return self.field.sign_of(self.coeffs)

    def __eq__(self, other: Any) -> bool:
        o = self._coerce(other)
        if o is NotImplemented:
            return False
        return self.coeffs == o.coeffs

    def __lt__(self, other: Any) -> bool:
        o = self._coerce(other)
        if o is NotImplemented:
            return NotImplemented
        return (self - o).sign() < 0

    def __le__(self, other: Any) -> bool:
        o = self._coerce(other)
        if o is NotImplemented:
            return NotImplemented
        return (self - o).sign() <= 0

    def __gt__(self, other: Any) -> bool:
        o = self._coerce(other)
        if o is NotImplemented:
            return NotImplemented
        return (self - o).sign() > 0

    def __ge__(self, other: Any) -> bool:
        o = self._coerce(other)
        if o is NotImplemented:
            return NotImplemented
        return (self - o).sign() >= 0

    def to_mpf(self, dps: int = 60) -> mp.mpf:
        return self.field.to_mpf(self.coeffs, dps=dps)

    def to_float(self) -> float:
        return float(self.to_mpf(dps=25))

    def __repr__(self) -> str:
        return f"NFElement({self.to_mpf(dps=20)})"


# ---------------------------------------------------------------------------
# Verification Report
# ---------------------------------------------------------------------------
@dataclass
class VerificationReport:
    valid: bool
    certified: bool
    level: str
    n_triangles: int
    areas: List[Any]
    area_sum: Any
    area_min: Any
    area_max: Any
    area_range: Any
    area_range_str: str
    checks: dict
    failures: List[str] = field(default_factory=list)
    diagnostics: dict = field(default_factory=dict)
    beats_r9: Optional[bool] = None

    def summary(self) -> str:
        status = "PASS" if self.valid else "FAIL"
        cert = "CERTIFIED" if self.certified else "UNVERIFIED-NUMERIC"
        lines = [
            f"[{status} | {cert} | {self.level}] n={self.n_triangles}",
            f"  range = {self.area_range_str}",
            f"  checks = {self.checks}",
        ]
        if self.beats_r9 is not None:
            lines.append(f"  beats_r9 = {self.beats_r9}")
        if self.diagnostics:
            lines.append(f"  diagnostics = {self.diagnostics}")
        if self.failures:
            lines.append("  failures:")
            for f in self.failures[:10]:
                lines.append(f"    - {f}")
            if len(self.failures) > 10:
                lines.append(f"    ... and {len(self.failures) - 10} more")
        return "\n".join(lines)


# ---------------------------------------------------------------------------
# Core Exact Geometry Predicates (generic over Fraction or NFElement)
# ---------------------------------------------------------------------------
def _orient2d(p: Tuple[Any, Any], q: Tuple[Any, Any], r: Tuple[Any, Any]) -> Any:
    """Signed 2x area of triangle (p, q, r): > 0 iff CCW."""
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])


def _triangles_disjoint_interiors_exact(
    t1: Tuple[Tuple[Any, Any], Tuple[Any, Any], Tuple[Any, Any]],
    t2: Tuple[Tuple[Any, Any], Tuple[Any, Any], Tuple[Any, Any]],
    zero: Any,
) -> bool:
    """Exact Separating Axis Theorem for two CCW positive-area triangles.

    Returns True iff int(t1) cap int(t2) == empty.
    """
    for i in range(3):
        p = t1[i]
        q = t1[(i + 1) % 3]
        if (
            _orient2d(p, q, t2[0]) <= zero
            and _orient2d(p, q, t2[1]) <= zero
            and _orient2d(p, q, t2[2]) <= zero
        ):
            return True
    for i in range(3):
        p = t2[i]
        q = t2[(i + 1) % 3]
        if (
            _orient2d(p, q, t1[0]) <= zero
            and _orient2d(p, q, t1[1]) <= zero
            and _orient2d(p, q, t1[2]) <= zero
        ):
            return True
    return False


def _verify_exact_ordered_field(
    triangles: Sequence[Sequence[Tuple[Any, Any]]],
    zero: Any,
    one: Any,
    two: Any,
    level: str,
    expected_n: Optional[int],
    format_val,
    beats_r9_fn=None,
) -> VerificationReport:
    n = len(triangles)
    failures: List[str] = []
    checks = {
        "count": True,
        "bounds": True,
        "positive_areas": True,
        "area_sum_eq_1": True,
        "pairwise_disjoint_interiors": True,
    }

    if expected_n is not None and n != expected_n:
        checks["count"] = False
        failures.append(f"Expected {expected_n} triangles, got {n}")
    if n == 0:
        checks["count"] = False
        failures.append("Empty triangle list")
        return VerificationReport(
            valid=False,
            certified=False,
            level=level,
            n_triangles=0,
            areas=[],
            area_sum=zero,
            area_min=zero,
            area_max=zero,
            area_range=zero,
            area_range_str="0",
            checks=checks,
            failures=failures,
        )

    ccw_tris: List[Tuple[Tuple[Any, Any], Tuple[Any, Any], Tuple[Any, Any]]] = []
    areas: List[Any] = []

    for idx, tri in enumerate(triangles):
        if len(tri) != 3:
            checks["count"] = False
            failures.append(f"Triangle {idx} does not have 3 vertices")
            continue
        p0, p1, p2 = tri[0], tri[1], tri[2]
        for v_i, (vx, vy) in enumerate((p0, p1, p2)):
            if not (zero <= vx <= one and zero <= vy <= one):
                checks["bounds"] = False
                failures.append(
                    f"Triangle {idx} vertex {v_i} out of [0,1]^2: ({format_val(vx)}, {format_val(vy)})"
                )
        darea = _orient2d(p0, p1, p2)
        if darea == zero:
            checks["positive_areas"] = False
            failures.append(f"Triangle {idx} is degenerate (zero area)")
            ccw_tris.append((p0, p1, p2))
            areas.append(zero)
        elif darea > zero:
            ccw_tris.append((p0, p1, p2))
            areas.append(darea / two)
        else:
            # Flip to CCW orientation
            ccw_tris.append((p0, p2, p1))
            areas.append((-darea) / two)

    area_sum = zero
    for a in areas:
        area_sum = area_sum + a
    if area_sum != one:
        checks["area_sum_eq_1"] = False
        failures.append(
            f"Area sum != 1: sum = {format_val(area_sum)}, diff = {format_val(area_sum - one)}"
        )

    # Check pairwise disjoint interiors for all positive-area triangle pairs
    if checks["positive_areas"]:
        for i in range(len(ccw_tris)):
            for j in range(i + 1, len(ccw_tris)):
                if not _triangles_disjoint_interiors_exact(ccw_tris[i], ccw_tris[j], zero):
                    checks["pairwise_disjoint_interiors"] = False
                    failures.append(
                        f"Triangles {i} and {j} have overlapping interiors"
                    )
    else:
        checks["pairwise_disjoint_interiors"] = False

    area_min = areas[0]
    area_max = areas[0]
    for a in areas[1:]:
        if a < area_min:
            area_min = a
        if a > area_max:
            area_max = a
    area_range = area_max - area_min

    valid = all(checks.values()) and len(failures) == 0
    beats = None
    if valid and beats_r9_fn is not None and n == 9:
        beats = bool(beats_r9_fn(area_range))

    return VerificationReport(
        valid=valid,
        certified=valid,  # Exact field check IS a mathematical certificate
        level=level,
        n_triangles=n,
        areas=areas,
        area_sum=area_sum,
        area_min=area_min,
        area_max=area_max,
        area_range=area_range,
        area_range_str=format_val(area_range),
        checks=checks,
        failures=failures,
        beats_r9=beats,
    )


def verify_exact_rational(
    triangles: Sequence[Sequence[Tuple[Union[int, Fraction], Union[int, Fraction]]]],
    expected_n: Optional[int] = 9,
    display_dps: int = 30,
) -> VerificationReport:
    """100% certified exact rational verifier using Python `fractions.Fraction`."""
    frac_tris = [
        tuple((Fraction(vx), Fraction(vy)) for (vx, vy) in tri)
        for tri in triangles
    ]

    def fmt(v: Fraction) -> str:
        with mp.workdps(display_dps + 5):
            val = mp.mpf(v.numerator) / mp.mpf(v.denominator)
        with mp.workdps(display_dps):
            return mp.nstr(val, display_dps)

    return _verify_exact_ordered_field(
        triangles=frac_tris,
        zero=Fraction(0),
        one=Fraction(1),
        two=Fraction(2),
        level="EXACT_RATIONAL",
        expected_n=expected_n,
        format_val=fmt,
        beats_r9_fn=rational_beats_r9,
    )


def verify_exact_algebraic(
    triangles: Sequence[Sequence[Tuple[NFElement, NFElement]]],
    field: RealNumberField,
    expected_n: Optional[int] = 9,
    display_dps: int = 35,
) -> VerificationReport:
    """100% certified exact algebraic verifier over Q(alpha)."""
    zero = field.rational(0)
    one = field.rational(1)
    two = field.rational(2)

    nf_tris = [
        tuple(
            (
                vx if isinstance(vx, NFElement) else field.rational(vx),
                vy if isinstance(vy, NFElement) else field.rational(vy),
            )
            for (vx, vy) in tri
        )
        for tri in triangles
    ]

    def fmt(v: NFElement) -> str:
        with mp.workdps(display_dps):
            return mp.nstr(v.to_mpf(dps=display_dps), display_dps)

    def beats_r9_nf(r: NFElement) -> bool:
        if r < zero:
            return False
        if r >= field.rational(Fraction(1, 100)):
            return False
        # Evaluate p_9(r) in Q(alpha): strictly > 0 iff r < r_9
        acc = field.rational(0)
        for c in reversed(R9_POLY_COEFFS_ASC):
            acc = acc * r + field.rational(c)
        return acc > zero

    return _verify_exact_ordered_field(
        triangles=nf_tris,
        zero=zero,
        one=one,
        two=two,
        level="EXACT_ALGEBRAIC",
        expected_n=expected_n,
        format_val=fmt,
        beats_r9_fn=beats_r9_nf,
    )


# ---------------------------------------------------------------------------
# High-precision mpmath diagnostic verifier (never counts as formal proof)
# ---------------------------------------------------------------------------
def verify_mpmath(
    triangles: Sequence[Sequence[Tuple[Any, Any]]],
    expected_n: Optional[int] = 9,
    dps: int = 80,
    tol_exp: int = -60,
) -> VerificationReport:
    """High-precision arbitrary-precision check (diagnostic; not a formal proof)."""
    with mp.workdps(dps):
        tol = mp.power(10, tol_exp)
        zero = mp.mpf(0)
        one = mp.mpf(1)
        two = mp.mpf(2)
        n = len(triangles)
        failures: List[str] = []
        checks = {
            "count": (expected_n is None or n == expected_n) and n > 0,
            "bounds": True,
            "positive_areas": True,
            "area_sum_eq_1": True,
            "pairwise_disjoint_interiors": True,
        }
        if not checks["count"]:
            failures.append(f"Expected {expected_n} triangles, got {n}")

        mp_tris = []
        areas = []
        max_oob = zero
        for idx, tri in enumerate(triangles):
            pts = [(mp.mpf(vx), mp.mpf(vy)) for vx, vy in tri]
            for v_i, (vx, vy) in enumerate(pts):
                oob = max(zero, -vx, vx - one, -vy, vy - one)
                if oob > max_oob:
                    max_oob = oob
                if oob > tol:
                    checks["bounds"] = False
                    failures.append(f"Triangle {idx} vertex {v_i} out of bounds by {mp.nstr(oob, 6)}")
            darea = _orient2d(pts[0], pts[1], pts[2])
            if abs(darea) <= tol:
                checks["positive_areas"] = False
                failures.append(f"Triangle {idx} near-degenerate: 2*area={mp.nstr(darea, 6)}")
                mp_tris.append(tuple(pts))
                areas.append(abs(darea) / two)
            elif darea > zero:
                mp_tris.append((pts[0], pts[1], pts[2]))
                areas.append(darea / two)
            else:
                mp_tris.append((pts[0], pts[2], pts[1]))
                areas.append((-darea) / two)

        area_sum = mp.fsum(areas)
        sum_err = abs(area_sum - one)
        if sum_err > tol:
            checks["area_sum_eq_1"] = False
            failures.append(f"|sum(areas) - 1| = {mp.nstr(sum_err, 6)} > {mp.nstr(tol, 4)}")

        max_sat_violation = zero
        for i in range(len(mp_tris)):
            for j in range(i + 1, len(mp_tris)):
                t1, t2 = mp_tris[i], mp_tris[j]
                best_sep = mp.inf
                for k in range(3):
                    m1 = max(
                        _orient2d(t1[k], t1[(k + 1) % 3], t2[0]),
                        _orient2d(t1[k], t1[(k + 1) % 3], t2[1]),
                        _orient2d(t1[k], t1[(k + 1) % 3], t2[2]),
                    )
                    if m1 < best_sep:
                        best_sep = m1
                    m2 = max(
                        _orient2d(t2[k], t2[(k + 1) % 3], t1[0]),
                        _orient2d(t2[k], t2[(k + 1) % 3], t1[1]),
                        _orient2d(t2[k], t2[(k + 1) % 3], t1[2]),
                    )
                    if m2 < best_sep:
                        best_sep = m2
                if best_sep > max_sat_violation:
                    max_sat_violation = best_sep
                if best_sep > tol:
                    checks["pairwise_disjoint_interiors"] = False
                    failures.append(
                        f"Triangles {i} and {j} overlap: min_edge_violation={mp.nstr(best_sep, 6)}"
                    )

        area_min = min(areas) if areas else zero
        area_max = max(areas) if areas else zero
        area_range = area_max - area_min
        valid = all(checks.values()) and len(failures) == 0

        return VerificationReport(
            valid=valid,
            certified=False,  # Numerical precision check is NEVER marked certified
            level=f"MPMATH_{dps}DPS",
            n_triangles=n,
            areas=areas,
            area_sum=area_sum,
            area_min=area_min,
            area_max=area_max,
            area_range=area_range,
            area_range_str=mp.nstr(area_range, min(40, dps)),
            checks=checks,
            failures=failures,
            diagnostics={
                "area_sum_err": mp.nstr(sum_err, 8),
                "max_oob": mp.nstr(max_oob, 8),
                "max_sat_violation": mp.nstr(max_sat_violation, 8),
            },
        )


# ---------------------------------------------------------------------------
# Fast float64 diagnostic verifier + Sutherland-Hodgman intersection area
# ---------------------------------------------------------------------------
def _clip_polygon_halfplane(
    poly: List[Tuple[float, float]],
    p: Tuple[float, float],
    q: Tuple[float, float],
) -> List[Tuple[float, float]]:
    """Clip CCW convex polygon to left half-plane of directed edge p -> q."""
    if not poly:
        return []
    out: List[Tuple[float, float]] = []
    px, py = p
    dx, dy = q[0] - px, q[1] - py

    def side(v: Tuple[float, float]) -> float:
        return dx * (v[1] - py) - dy * (v[0] - px)

    n = len(poly)
    for i in range(n):
        a = poly[i]
        b = poly[(i + 1) % n]
        sa = side(a)
        sb = side(b)
        if sa >= 0.0:
            if sb >= 0.0:
                out.append(b)
            else:
                denom = sa - sb
                if denom != 0.0:
                    t = sa / denom
                    out.append((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))
        elif sb >= 0.0:
            denom = sa - sb
            if denom != 0.0:
                t = sa / denom
                out.append((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))
            out.append(b)
    return out


def _polygon_area_float(poly: Sequence[Tuple[float, float]]) -> float:
    if len(poly) < 3:
        return 0.0
    s = 0.0
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        s += x1 * y2 - x2 * y1
    return 0.5 * abs(s)


def triangle_intersection_area_float(
    t1: Sequence[Tuple[float, float]],
    t2: Sequence[Tuple[float, float]],
) -> float:
    """Compute exact-formula float64 area of intersection of two CCW triangles."""
    poly = list(t1)
    for i in range(3):
        poly = _clip_polygon_halfplane(poly, t2[i], t2[(i + 1) % 3])
        if len(poly) < 3:
            return 0.0
    return _polygon_area_float(poly)


def verify_float_fast(
    triangles: Union[np.ndarray, Sequence[Sequence[Tuple[float, float]]]],
    expected_n: Optional[int] = 9,
    tol: float = 1e-11,
) -> VerificationReport:
    """Fast float64 screening check (NEVER counts as certification)."""
    arr = np.asarray(triangles, dtype=np.float64)
    if arr.ndim != 3 or arr.shape[1:] != (3, 2):
        raise ValueError(f"Expected shape (n, 3, 2), got {arr.shape}")
    n = int(arr.shape[0])
    failures: List[str] = []
    checks = {
        "count": (expected_n is None or n == expected_n) and n > 0,
        "bounds": True,
        "positive_areas": True,
        "area_sum_eq_1": True,
        "pairwise_disjoint_interiors": True,
    }
    if not checks["count"]:
        failures.append(f"Expected {expected_n} triangles, got {n}")

    max_oob = float(max(0.0, -np.min(arr), np.max(arr) - 1.0))
    if max_oob > tol:
        checks["bounds"] = False
        failures.append(f"Out-of-bounds violation: max_oob={max_oob:.3e}")

    ccw_tris: List[Tuple[Tuple[float, float], Tuple[float, float], Tuple[float, float]]] = []
    areas: List[float] = []
    for idx in range(n):
        p0 = (float(arr[idx, 0, 0]), float(arr[idx, 0, 1]))
        p1 = (float(arr[idx, 1, 0]), float(arr[idx, 1, 1]))
        p2 = (float(arr[idx, 2, 0]), float(arr[idx, 2, 1]))
        darea = _orient2d(p0, p1, p2)
        if abs(darea) <= tol:
            checks["positive_areas"] = False
            failures.append(f"Triangle {idx} near-degenerate: 2*area={darea:.3e}")
            ccw_tris.append((p0, p1, p2))
            areas.append(0.5 * abs(darea))
        elif darea > 0.0:
            ccw_tris.append((p0, p1, p2))
            areas.append(0.5 * darea)
        else:
            ccw_tris.append((p0, p2, p1))
            areas.append(-0.5 * darea)

    area_sum = float(sum(areas))
    sum_err = abs(area_sum - 1.0)
    if sum_err > tol:
        checks["area_sum_eq_1"] = False
        failures.append(f"|sum(areas) - 1| = {sum_err:.3e}")

    total_overlap = 0.0
    max_pair_overlap = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            ov = triangle_intersection_area_float(ccw_tris[i], ccw_tris[j])
            if ov > max_pair_overlap:
                max_pair_overlap = ov
            total_overlap += ov
            if ov > tol:
                checks["pairwise_disjoint_interiors"] = False
                failures.append(f"Triangles {i} & {j} overlap area = {ov:.3e}")

    area_min = min(areas) if areas else 0.0
    area_max = max(areas) if areas else 0.0
    area_range = area_max - area_min
    valid = all(checks.values()) and len(failures) == 0

    return VerificationReport(
        valid=valid,
        certified=False,
        level="FAST_FLOAT",
        n_triangles=n,
        areas=areas,
        area_sum=area_sum,
        area_min=area_min,
        area_max=area_max,
        area_range=area_range,
        area_range_str=f"{area_range:.16e}",
        checks=checks,
        failures=failures,
        diagnostics={
            "area_sum_err": sum_err,
            "max_oob": max_oob,
            "max_pair_overlap": max_pair_overlap,
            "total_overlap": total_overlap,
        },
    )
