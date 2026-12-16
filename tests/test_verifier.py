"""Adversarial test suite for the zero-cheating geometric verifier."""

from __future__ import annotations

import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.verifier import (
    RealNumberField,
    rational_beats_r9,
    verify_exact_algebraic,
    verify_exact_rational,
    verify_float_fast,
    verify_mpmath,
)


def test_valid_simple_dissections() -> None:
    # 2-triangle dissection
    t2 = [
        ((0, 0), (1, 0), (1, 1)),
        ((0, 0), (1, 1), (0, 1)),
    ]
    r2 = verify_exact_rational(t2, expected_n=2)
    assert r2.valid and r2.certified and r2.area_range == 0, r2.summary()

    # 3-triangle T-junction dissection (non-edge-to-edge!)
    # Split square diagonally into (0,0)-(1,0)-(1,1) and (0,0)-(1,1)-(0,1),
    # then subdivide the upper triangle at midpoint (1/2, 1/2) on the diagonal!
    # That midpoint is a T-junction on the diagonal edge of triangle 0.
    t3 = [
        ((0, 0), (1, 0), (1, 1)),
        ((0, 0), (Fraction(1, 2), Fraction(1, 2)), (0, 1)),
        ((Fraction(1, 2), Fraction(1, 2)), (1, 1), (0, 1)),
    ]
    r3 = verify_exact_rational(t3, expected_n=3)
    assert r3.valid and r3.certified, r3.summary()
    assert r3.area_range == Fraction(1, 4), r3.area_range


def test_valid_pinwheel_cyclic_t_junction() -> None:
    """Valid 5-triangle cyclic T-junction pinwheel (4 outer right triangles + 1 inner square split into 2? Wait: 4+2=6)."""
    # Inner square [1/4, 3/4] x [1/4, 3/4] surrounded by 4 right triangles:
    # Wait: (0,0)-(3/4,0)-(3/4,1/4)? No, standard 4-way pinwheel around inner square:
    # Vertices of inner square: A=(1/3,1/3), B=(2/3,1/3), C=(2/3,2/3), D=(1/3,2/3)
    # Wait: pinwheel around a square uses 4 trapezoids/right triangles:
    # Let inner square corners be:
    #   I1 = (1/4, 1/4), I2 = (3/4, 1/4), I3 = (3/4, 3/4), I4 = (1/4, 3/4)
    # No, for triangles around an inner square: extend each side of inner square to boundary!
    # E.g. square corners P=(0,0), Q=(1,0), T=(1,1), S=(0,1):
    #   T1 = P(0,0), Q(1,0), I2(3/4, 1/4) -> Wait, P-I2 is not horizontal.
    # Let's make a genuine cyclic T-junction 6-triangle dissection:
    # Use 4 triangles around a central rotated square!
    # Corner (0,0) -> (1,0) -> (3/4, 1/4) ... wait: if line from (0,0) goes through (3/4, 1/4) it hits (1, 1/3).
    # Rotate by 90 deg:
    #   L1: (0,0) to (1, 1/3)
    #   L2: (1,0) to (2/3, 1)
    #   L3: (1,1) to (0, 2/3)
    #   L4: (0,1) to (1/3, 0)
    # Intersections:
    #   L1: y = x/3; L2: x = 1 - y/3 -> x = 1 - x/9 -> 10x/9 = 1 -> x = 9/10, y = 3/10.
    # Wait: let's solve exact intersections of:
    #   L1 from (0,0) to (1, 1/2): y = x/2
    #   L2 from (1,0) to (1/2, 1): x = 1 - y/2
    #   L3 from (1,1) to (0, 1/2): 1-y = (1-x)/2 -> y = (1+x)/2
    #   L4 from (0,1) to (1/2, 0): x = (1-y)/2
    # Intersections:
    #   V1 = L1 cap L2: y = x/2, x = 1 - x/4 -> 5x/4 = 1 -> V1 = (4/5, 2/5)
    #   V2 = L2 cap L3: x = 1 - y/2, y = (1 + 1 - y/2)/2 = 1 - y/4 -> 5y/4 = 1 -> V2 = (3/5, 4/5)
    #   V3 = L3 cap L4: y = (1+x)/2, x = (1 - (1+x)/2)/2 = (1-x)/4 -> 5x = 1 -> V3 = (1/5, 3/5)
    #   V4 = L4 cap L1: x = (1 - x/2)/2 -> 5x/4 = 1/2 -> V4 = (2/5, 1/5)
    # Notice V1 lies on segment (0,0)-(1,1/2)? Wait: (0,0)->V1->... Actually V4 lies on (0,0)-V1!
    # The 4 right triangles:
    #   (0,0)-(1,0)-V1(4/5,2/5) has V4 on (0,0)-V1? Wait: (1,0)-V1 continues to V2!
    #   YES! V1 lies on (1,0)-V2, V2 on (1,1)-V3, V3 on (0,1)-V4, V4 on (0,0)-V1!
    #   That is a TRUE 4-CYCLE OF T-JUNCTIONS!!
    # Plus inner square V1-V2-V3-V4 split into 2 triangles! Total = 6 triangles.
    V1 = (Fraction(4, 5), Fraction(2, 5))
    V2 = (Fraction(3, 5), Fraction(4, 5))
    V3 = (Fraction(1, 5), Fraction(3, 5))
    V4 = (Fraction(2, 5), Fraction(1, 5))
    t6_pinwheel = [
        ((0, 0), (1, 0), V1),
        ((1, 0), (1, 1), V2),
        ((1, 1), (0, 1), V3),
        ((0, 1), (0, 0), V4),
        (V1, V2, V3),
        (V1, V3, V4),
    ]
    r6 = verify_exact_rational(t6_pinwheel, expected_n=6)
    assert r6.valid and r6.certified, r6.summary()
    # Areas: 4 outer = 1/5 each, 2 inner = 1/10 each -> sum = 4/5 + 2/10 = 1!
    assert r6.area_range == Fraction(1, 10), r6.area_range


def test_cheat_microscopic_overlap_with_exact_sum_1() -> None:
    """Cheat attempt: 10^-30 overlap compensated by 10^-30 gap so sum(areas) == 1!"""
    eps = Fraction(1, 10**30)
    # Start with 3 triangles covering [0,1]^2:
    # Left half split horizontally into [0,1/2]x[0,1] -> 2 triangles, right half -> 2 triangles = 4 tris
    # Perturb triangle 0 right by +eps (overlapping tri 2), shrink tri 3 by -eps (leaving gap)
    # so sum of areas is STILL EXACTLY 1!
    t_cheat = [
        ((0, 0), (Fraction(1, 2) + eps, 0), (0, 1)),  # area = 1/4 + eps/2
        ((Fraction(1, 2), 0), (Fraction(1, 2), 1), (0, 1)),  # area = 1/4 (overlaps tri 0!)
        ((Fraction(1, 2), 0), (1, 0), (1, 1)),  # area = 1/4
        ((Fraction(1, 2) + eps, 1), (Fraction(1, 2), 0), (1, 1)),  # wait: let's compute exact area
    ]
    # Make exact area sum = 1:
    # Tri 0: (0,0), (1/2 + eps, 0), (0, 1) -> area = (1/2 + eps)/2 = 1/4 + eps/2
    # Tri 1: (1/2, 0), (1/2, 1), (0, 1) -> area = 1/4  (overlaps Tri 0 near (1/2, 0)!)
    # Tri 2: (1/2, 0), (1, 0), (1, 1) -> area = 1/4
    # Tri 3: (1/2 + eps, 1), (1, 1), (1/2, 0) -> base on y=1 has length 1/2 - eps, height = 1 -> area = 1/4 - eps/2!
    t_cheat = [
        ((0, 0), (Fraction(1, 2) + eps, 0), (0, 1)),
        ((Fraction(1, 2), 0), (Fraction(1, 2), 1), (0, 1)),
        ((Fraction(1, 2), 0), (1, 0), (1, 1)),
        ((Fraction(1, 2) + eps, 1), (Fraction(1, 2), 0), (1, 1)),
    ]
    r_exact = verify_exact_rational(t_cheat, expected_n=4)
    assert r_exact.checks["bounds"] is True
    assert r_exact.checks["positive_areas"] is True
    assert r_exact.checks["area_sum_eq_1"] is True  # Cheat fooled area sum!
    assert r_exact.checks["pairwise_disjoint_interiors"] is False  # CAUGHT!
    assert r_exact.valid is False and r_exact.certified is False

    # Note: float64 CANNOT even represent 1/2 + 10^-30, proving why exact verification is mandatory!
    r_float = verify_float_fast(
        [[(float(x), float(y)) for (x, y) in tri] for tri in t_cheat], expected_n=4
    )
    assert r_float.certified is False  # Float mode NEVER claims certified!


def test_cheat_duplicate_triangles_sum_1() -> None:
    """Two identical half-square triangles: sum=1, bounds ok, positive areas, MUST fail overlap."""
    t_dup = [
        ((0, 0), (1, 0), (1, 1)),
        ((0, 0), (1, 0), (1, 1)),
    ]
    r = verify_exact_rational(t_dup, expected_n=2)
    assert not r.valid and not r.certified
    assert r.checks["area_sum_eq_1"] is True
    assert r.checks["pairwise_disjoint_interiors"] is False


def test_cheat_out_of_bounds_tiny() -> None:
    """Vertex 10^-30 outside [0,1]^2 must be rejected."""
    eps = Fraction(1, 10**30)
    # Parallelogram-like shift keeping sum = 1:
    # Tri 0: (-eps, 0), (1, 0), (1, 1) -> area = (1 + eps)/2
    # Tri 1: (0, 0), (1 - eps, 1), (0, 1) -> area = (1 - eps)/2
    t_oob = [
        ((-eps, 0), (1, 0), (1, 1)),
        ((0, 0), (1 - eps, 1), (0, 1)),
    ]
    r = verify_exact_rational(t_oob, expected_n=2)
    assert not r.valid and not r.certified
    assert r.checks["bounds"] is False


def test_cheat_degenerate_zero_area() -> None:
    """Valid 2-triangle dissection plus a zero-area degenerate triangle must FAIL."""
    t_deg = [
        ((0, 0), (1, 0), (1, 1)),
        ((0, 0), (1, 1), (0, 1)),
        ((0, 0), (Fraction(1, 2), Fraction(1, 2)), (1, 1)),  # collinear!
    ]
    r = verify_exact_rational(t_deg, expected_n=3)
    assert not r.valid and not r.certified
    assert r.checks["positive_areas"] is False


def test_cheat_tiny_gap() -> None:
    """Disjoint triangles with a 10^-30 area gap must FAIL area_sum_eq_1."""
    eps = Fraction(1, 10**30)
    t_gap = [
        ((0, 0), (1 - eps, 0), (1, 1)),
        ((0, 0), (1, 1), (0, 1)),
    ]
    r = verify_exact_rational(t_gap, expected_n=2)
    assert not r.valid and not r.certified
    assert r.checks["pairwise_disjoint_interiors"] is True
    assert r.checks["area_sum_eq_1"] is False


def test_exact_algebraic_n5_optimum() -> None:
    """Certify exact n=5 optimum from arXiv:2609.22693 Section 3.1 in Q(sqrt(5))."""
    # tau = (3 - sqrt(5))/2 satisfies tau^2 - 3*tau + 1 = 0 in (0, 1)
    nf = RealNumberField([1, -3, 1], Fraction(3, 10), Fraction(4, 10))
    tau = nf.generator()
    zero = nf.rational(0)
    one = nf.rational(1)
    two = nf.rational(2)

    A = (zero, zero)
    B = (one, zero)
    C = (one, one)
    D = (zero, one)
    E = (one, tau)
    P = (tau, (one + tau * tau) / two)

    tris = [
        (D, A, P),
        (D, C, P),
        (C, E, P),
        (A, E, P),
        (A, B, E),
    ]
    rep = verify_exact_algebraic(tris, nf, expected_n=5)
    assert rep.valid and rep.certified, rep.summary()

    # Verify exact range equals R_5 = (5*sqrt(5) - 11)/8
    # Since tau = (3 - sqrt(5))/2 -> sqrt(5) = 3 - 2*tau
    sqrt5 = nf.rational(3) - two * tau
    expected_r5 = (nf.rational(5) * sqrt5 - nf.rational(11)) / nf.rational(8)
    assert rep.area_range == expected_r5, f"{rep.area_range} != {expected_r5}"

    # Cross-check with 80-digit mpmath verifier
    mp_tris = [
        tuple((v[0].to_mpf(dps=85), v[1].to_mpf(dps=85)) for v in tri)
        for tri in tris
    ]
    rep_mp = verify_mpmath(mp_tris, expected_n=5, dps=80)
    assert rep_mp.valid and not rep_mp.certified, rep_mp.summary()


def test_rational_beats_r9_helper() -> None:
    assert rational_beats_r9(Fraction(127349686, 10**12)) is True
    assert rational_beats_r9(Fraction(127349687, 10**12)) is False
    assert rational_beats_r9(Fraction(1, 10000)) is True
    assert rational_beats_r9(Fraction(1, 5000)) is False
    assert rational_beats_r9(Fraction(1, 50)) is False


def run_all() -> None:
    tests = [
        test_valid_simple_dissections,
        test_valid_pinwheel_cyclic_t_junction,
        test_cheat_microscopic_overlap_with_exact_sum_1,
        test_cheat_duplicate_triangles_sum_1,
        test_cheat_out_of_bounds_tiny,
        test_cheat_degenerate_zero_area,
        test_cheat_tiny_gap,
        test_exact_algebraic_n5_optimum,
        test_rational_beats_r9_helper,
    ]
    for fn in tests:
        fn()
        print(f"PASS: {fn.__name__}")
    print(f"\nAll {len(tests)} adversarial verifier tests PASSED!")


if __name__ == "__main__":
    run_all()
