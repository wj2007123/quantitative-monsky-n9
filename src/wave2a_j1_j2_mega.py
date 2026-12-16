"""Wave 2A: Deep systematic sweep of j=1 (N=10), j=2 (N=9), j=3 (N=8), and recursive-cap families.

Inspired by Wave 1's breakthrough (bent_j1_5_2_mpmmp_mp -> R = 0.0001050767, cubic poly!),
this systematically explores:
  1. W-corner-sector family (j=1): W free connected to S, T, Q (or S, T, R) leaving quad (P,Q,W,S)
     dissected by ALL 7-step / 6-step / 5-step zig-zags (both rail axes!) + cap-inside-quad,
     combined with ALL subdivisions of top tri (S,W,T) and right tri (W,Q,T) from ALL 3 apices!
  2. Bent-chord j=1 family: chord B(PQ)-W(free)-F(ST) splitting square into 2 pentagons, each
     cut into (cap + quad zig-zag) or (tri + quad) totaling 9 triangles!
  3. Double-bent j=2 family (N=9): TWO free interior vertices W1, W2 (4 params + 3 T/boundary):
     - Double-bent upper rail S - W1 - W2 - Q (or R on QT)
     - Opposite-corner interior vertices W1 (near T) and W2 (near P)
     - Central edge W1-W2 connected to all 4 corners + 3 T/boundary subdivisions!
     - Inner quad around W1, W2 with cyclic/acyclic T-junctions!
  4. Triple-interior j=3 family (N=8): THREE free interior vertices W1, W2, W3 (6 params + 1 param):
     - Central triangle (W1,W2,W3) + 1 boundary/T split!
     - Path P/S - W1 - W2 - W3 - Q/T ordinary triangulations (pure edge-to-edge + 1 T-node)!
  5. Recursive nested-cap & tilted-7+2-with-j1 hybrids (N=10/11)!
"""

from __future__ import annotations

import itertools
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, Iterator, List, Sequence, Tuple

for _env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_env, "1")

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.minimax import R9_BENCHMARK, optimize_topology, refine_and_certify_candidate
from src.topology import TopologyBuilder, TopologySpec


CURRENT_RECORD = 0.0001050767026518825676  # Our Wave 1 certified cubic record!


def _all_zz(m: int) -> List[Tuple[int, ...]]:
    return [b for b in itertools.product((-1, +1), repeat=m) if -1 in b and +1 in b]


def _tag(s: Sequence[int]) -> str:
    return "".join("m" if x == -1 else "p" for x in s)


def _dissect_tri_all_ways(
    tb: TopologyBuilder, a: int, b: int, c: int, k: int, mode: str, prefix: str
) -> None:
    """Dissect CCW triangle (a, b, c) into k triangles using k-1 parameters.

    Modes for k=2: 'ab', 'bc', 'ca' (which edge gets the split point).
    Modes for k=3: 'fan_a', 'fan_b', 'fan_c' (fan from vertex), OR
                   'rec_ab_0', 'rec_bc_0', 'rec_ca_0' (2-step recursive T-split!).
    """
    if k == 1:
        tb.add_tri(a, b, c)
        return
    if k == 2:
        if mode == "bc":
            m = tb.add_aff(b, c, f"{prefix}M")
            tb.add_tri(a, b, m)
            tb.add_tri(a, m, c)
        elif mode == "ca":
            m = tb.add_aff(c, a, f"{prefix}M")
            tb.add_tri(b, c, m)
            tb.add_tri(b, m, a)
        elif mode == "ab":
            m = tb.add_aff(a, b, f"{prefix}M")
            tb.add_tri(c, a, m)
            tb.add_tri(c, m, b)
        else:
            raise ValueError(mode)
        return
    if k == 3:
        if mode == "fan_a":
            tb.add_tri_fan(a, b, c, 3, prefix=prefix)
        elif mode == "fan_b":
            tb.add_tri_fan(b, c, a, 3, prefix=prefix)
        elif mode == "fan_c":
            tb.add_tri_fan(c, a, b, 3, prefix=prefix)
        elif mode == "rec_bc_1":
            # Split bc at m1 -> (a,b,m1) and (a,m1,c), then split (a,m1) at m2 into (a,b,m2),(m2,b,m1)
            m1 = tb.add_aff(b, c, f"{prefix}M1")
            m2 = tb.add_aff(a, m1, f"{prefix}M2")
            tb.add_tri(a, b, m2)
            tb.add_tri(m2, b, m1)
            tb.add_tri(a, m1, c)
        elif mode == "rec_bc_2":
            m1 = tb.add_aff(b, c, f"{prefix}M1")
            m2 = tb.add_aff(a, m1, f"{prefix}M2")
            tb.add_tri(a, b, m1)
            tb.add_tri(a, m2, c)
            tb.add_tri(m2, m1, c)
        elif mode == "rec_bc_ab":
            m1 = tb.add_aff(b, c, f"{prefix}M1")
            m2 = tb.add_aff(a, b, f"{prefix}M2")
            tb.add_tri(a, m2, m1)
            tb.add_tri(m2, b, m1)
            tb.add_tri(a, m1, c)
        else:
            raise ValueError(mode)
        return
    raise ValueError(f"Unsupported k={k}")


def gen_w_sector_j1() -> Iterator[TopologySpec]:
    """Family 1: Free W connected to S, T, Q -> top (S,W,T) [c1], right (W,Q,T) [c2], quad (P,Q,W,S) [k]."""
    zz7 = _all_zz(7)  # 126
    zz6 = _all_zz(6)  # 62
    zz5 = _all_zz(5)  # 30
    zz4 = _all_zz(4)  # 14

    # 1A: c1=1, c2=1, k=7 -> ALL 126 7-step zig-zags in quad (P, Q, W, S), BOTH rail axes!
    for axis in ("PQ_SW", "QW_PS"):
        for s in zz7:
            tb = TopologyBuilder(f"wsec_1_1_7_{axis}_{_tag(s)}", "w_sector_j1")
            W = tb.add_free("W")
            tb.add_tri(tb.S, W, tb.T)
            tb.add_tri(W, tb.Q, tb.T)
            if axis == "PQ_SW":
                tb.add_quad_zigzag(tb.P, tb.Q, tb.S, W, s, prefix="Z")
            else:
                tb.add_quad_zigzag(tb.Q, W, tb.P, tb.S, s, prefix="Z")
            yield tb.build()

    # 1B: c1=1, c2=1, k=7 with internal cap inside quad (P, Q, W, S) + 6-step zig-zag!
    # 4 corners of quad (P, Q, W, S) can host a cap triangle cutting off a T-node on an opposite edge!
    for cap_mode in ("cap_P_on_QW", "cap_S_on_QW", "cap_W_on_PQ", "cap_Q_on_SW", "cap_P_on_SW", "cap_Q_on_PS"):
        for s in zz6:
            tb = TopologyBuilder(f"wsec_1_1_cap6_{cap_mode}_{_tag(s)}", "w_sector_j1")
            W = tb.add_free("W")
            tb.add_tri(tb.S, W, tb.T)
            tb.add_tri(W, tb.Q, tb.T)
            if cap_mode == "cap_P_on_QW":
                R = tb.add_aff(tb.Q, W, "R")
                tb.add_tri(tb.P, tb.Q, R)
                tb.add_quad_zigzag(tb.P, R, tb.S, W, s, prefix="Z")
            elif cap_mode == "cap_S_on_QW":
                R = tb.add_aff(tb.Q, W, "R")
                tb.add_tri(tb.S, R, W)
                tb.add_quad_zigzag(tb.P, tb.Q, tb.S, R, s, prefix="Z")
            elif cap_mode == "cap_W_on_PQ":
                B = tb.add_aff(tb.P, tb.Q, "B")
                tb.add_tri(B, tb.Q, W)
                tb.add_quad_zigzag(tb.P, B, tb.S, W, s, prefix="Z")
            elif cap_mode == "cap_Q_on_SW":
                U = tb.add_aff(tb.S, W, "U")
                tb.add_tri(tb.Q, W, U)
                tb.add_quad_zigzag(tb.P, tb.Q, tb.S, U, s, prefix="Z")
            elif cap_mode == "cap_P_on_SW":
                U = tb.add_aff(tb.S, W, "U")
                tb.add_tri(tb.P, U, tb.S)
                tb.add_quad_zigzag(tb.P, tb.Q, U, W, s, prefix="Z")
            elif cap_mode == "cap_Q_on_PS":
                L0 = tb.add_aff(tb.P, tb.S, "L0")
                tb.add_tri(tb.P, tb.Q, L0)
                tb.add_quad_zigzag(L0, tb.Q, tb.S, W, s, prefix="Z")
            yield tb.build()

    # 1C: c1=1, c2=2 (split right tri (W, Q, T) on ALL 3 edges: QT, TW, WQ!) x ALL 62 6-step zig-zags (both axes)!
    # Notice: Wave 1's 0.0001050767 record is ONE of these (c2_mode='bc' i.e. QT, axis='PQ_SW', s='mpmmpm')!
    for c2_mode in ("bc", "ca", "ab"):  # on (W, Q, T): bc=QT, ca=TW, ab=WQ
        for axis in ("PQ_SW", "QW_PS"):
            for s in zz6:
                tb = TopologyBuilder(f"wsec_1_2_{c2_mode}_6_{axis}_{_tag(s)}", "w_sector_j1")
                W = tb.add_free("W")
                tb.add_tri(tb.S, W, tb.T)
                _dissect_tri_all_ways(tb, W, tb.Q, tb.T, 2, c2_mode, "R")
                if axis == "PQ_SW":
                    tb.add_quad_zigzag(tb.P, tb.Q, tb.S, W, s, prefix="Z")
                else:
                    tb.add_quad_zigzag(tb.Q, W, tb.P, tb.S, s, prefix="Z")
                yield tb.build()

    # 1D: c1=2, c2=2 (split BOTH (S,W,T) and (W,Q,T) on all edge combos!) x ALL 30 5-step zig-zags (both axes)!
    # By diagonal symmetry P<->T? No, S<->Q reflection swaps (S,W,T) and (W,Q,T), so take unordered/representative pairs!
    c12_pairs = [
        ("ca", "bc"),  # ST and QT (both boundary splits!)
        ("ca", "ab"),  # ST and WQ
        ("ca", "ca"),  # ST and WT
        ("ab", "bc"),  # SW and QT
        ("bc", "bc"),  # WT and QT
        ("ab", "ab"),  # SW and WQ
    ]
    for m1, m2 in c12_pairs:
        for axis in ("PQ_SW", "QW_PS"):
            for s in zz5:
                tb = TopologyBuilder(f"wsec_2_2_{m1}_{m2}_5_{axis}_{_tag(s)}", "w_sector_j1")
                W = tb.add_free("W")
                _dissect_tri_all_ways(tb, tb.S, W, tb.T, 2, m1, "C1")
                _dissect_tri_all_ways(tb, W, tb.Q, tb.T, 2, m2, "C2")
                if axis == "PQ_SW":
                    tb.add_quad_zigzag(tb.P, tb.Q, tb.S, W, s, prefix="Z")
                else:
                    tb.add_quad_zigzag(tb.Q, W, tb.P, tb.S, s, prefix="Z")
                yield tb.build()

    # 1E: c1=1, c2=3 (split (W,Q,T) into 3 tris: 6 modes) x ALL 30 5-step zig-zags (both axes)!
    for m2 in ("fan_a", "fan_b", "fan_c", "rec_bc_1", "rec_bc_2", "rec_bc_ab"):
        for axis in ("PQ_SW", "QW_PS"):
            for s in zz5:
                tb = TopologyBuilder(f"wsec_1_3_{m2}_5_{axis}_{_tag(s)}", "w_sector_j1")
                W = tb.add_free("W")
                tb.add_tri(tb.S, W, tb.T)
                _dissect_tri_all_ways(tb, W, tb.Q, tb.T, 3, m2, "C2")
                if axis == "PQ_SW":
                    tb.add_quad_zigzag(tb.P, tb.Q, tb.S, W, s, prefix="Z")
                else:
                    tb.add_quad_zigzag(tb.Q, W, tb.P, tb.S, s, prefix="Z")
                yield tb.build()

    # 1F: c1=1, c2=2 (on QT or WT or WQ) + CAP inside quad (P,Q,W,S) + 5-step zig-zag!
    for c2_mode in ("bc", "ca", "ab"):
        for cap_mode in ("cap_S_on_QW", "cap_W_on_PQ", "cap_Q_on_SW", "cap_P_on_QW"):
            for s in zz5:
                tb = TopologyBuilder(f"wsec_1_2_{c2_mode}_{cap_mode}_{_tag(s)}", "w_sector_j1")
                W = tb.add_free("W")
                tb.add_tri(tb.S, W, tb.T)
                _dissect_tri_all_ways(tb, W, tb.Q, tb.T, 2, c2_mode, "R")
                if cap_mode == "cap_S_on_QW":
                    M = tb.add_aff(tb.Q, W, "M")
                    tb.add_tri(tb.S, M, W)
                    tb.add_quad_zigzag(tb.P, tb.Q, tb.S, M, s, prefix="Z")
                elif cap_mode == "cap_W_on_PQ":
                    M = tb.add_aff(tb.P, tb.Q, "M")
                    tb.add_tri(M, tb.Q, W)
                    tb.add_quad_zigzag(tb.P, M, tb.S, W, s, prefix="Z")
                elif cap_mode == "cap_Q_on_SW":
                    M = tb.add_aff(tb.S, W, "M")
                    tb.add_tri(tb.Q, W, M)
                    tb.add_quad_zigzag(tb.P, tb.Q, tb.S, M, s, prefix="Z")
                elif cap_mode == "cap_P_on_QW":
                    M = tb.add_aff(tb.Q, W, "M")
                    tb.add_tri(tb.P, tb.Q, M)
                    tb.add_quad_zigzag(tb.P, M, tb.S, W, s, prefix="Z")
                yield tb.build()


def gen_w_on_boundary_fan_j1() -> Iterator[TopologySpec]:
    """Family 2: Free W connected to S, F(on ST), E(on PQ) -> bent chord E-W-F splitting square!"""
    zz5 = _all_zz(5)
    zz4 = _all_zz(4)
    zz3 = _all_zz(3)
    zz2 = [(-1, +1), (+1, -1)]
    bank = {2: zz2, 3: zz3, 4: zz4, 5: zz5}

    # Bent chord E(on PQ) -- W(free) -- F(on ST), PLUS chord W--T and W--S!
    # That divides square into:
    #   Top tri (S, W, F) [1] + (F, W, T) -> wait, (S, W, F) and (F, W, T) have F on ST!
    #   Left quad (P, E, W, S) [k1]
    #   Right quad (E, Q, T, W) [k2]
    # Count DoF: W(2) + E(1) + F(1) + (k1-2) + (k2-2) = k1 + k2 = 7! Since 2 top + k1 + k2 = 9!
    for k1, k2 in [(5, 2), (4, 3), (3, 4), (2, 5)]:
        for s1 in bank[k1]:
            for s2 in bank[k2][:6]:
                tb = TopologyBuilder(f"bent_ewf_{k1}_{k2}_{_tag(s1)}_{_tag(s2)}", "bent_chord_j1")
                W = tb.add_free("W")
                E = tb.add_aff(tb.P, tb.Q, "E")
                F = tb.add_aff(tb.S, tb.T, "F")
                tb.add_tri(tb.S, W, F)
                tb.add_tri(W, tb.T, F)
                tb.add_quad_zigzag(tb.P, E, tb.S, W, s1, prefix="QL")
                tb.add_quad_zigzag(E, tb.Q, W, tb.T, s2, prefix="QR")
                yield tb.build()

    # Bent-rail with cap on LEFT and RIGHT: W(free) connected to S, T, Q, P?
    # Wait: what about W(free) connected to B(on PQ), R(on QT), F(on ST), L(on PS) -> 4 quads?
    # Check DoF: W(2) + B(1) + R(1) + F(1) + L(1) = 6 params, 4 quads -> minimum 8 triangles (2 each),
    # so 1 quad gets 3 tris (1 param) -> 6 + 1 = 7 params, 9 triangles!
    for s3 in zz3:
        for s2a in zz2:
            for s2b in zz2:
                tb = TopologyBuilder(f"cross4_j1_{_tag(s3)}_{_tag(s2a)}_{_tag(s2b)}", "bent_chord_j1")
                W = tb.add_free("W")
                B = tb.add_aff(tb.P, tb.Q, "B")
                R = tb.add_aff(tb.Q, tb.T, "R")
                F = tb.add_aff(tb.S, tb.T, "F")
                L = tb.add_aff(tb.P, tb.S, "L")
                tb.add_quad_zigzag(tb.P, B, L, W, s3, prefix="Q1")
                tb.add_quad_zigzag(B, tb.Q, W, R, s2a, prefix="Q2")
                tb.add_quad_zigzag(W, R, F, tb.T, s2b, prefix="Q3")
                tb.add_quad_zigzag(L, W, tb.S, F, (-1, +1), prefix="Q4")
                yield tb.build()


def gen_double_interior_j2() -> Iterator[TopologySpec]:
    """Family 3: N=9 (j=2 TWO free interior vertices W1, W2 -> 4 free + 3 T/boundary = 7 params!)."""
    zz5 = _all_zz(5)  # 30
    zz4 = _all_zz(4)  # 14
    zz3 = _all_zz(3)  # 6
    zz2 = [(-1, +1), (+1, -1)]

    # 3A: Double-bent upper rail S -- W1 -- W2 -- Q (both W1, W2 free)!
    # Upper region above S-W1-W2-Q cut from T: 3 triangles (S, W1, T), (W1, W2, T), (W2, Q, T)!
    # Wait: remaining pentagon P-Q-W2-W1-S split into:
    #   Option i: edge P-W2 -> tri (P,Q,W2) + quad (P,W2,W1,S) [5 tris -> 3 params => 4+3=7!]
    #   Option ii: edge P-W1 -> tri (P,W1,S) + quad (P,Q,W2,W1) [5 tris -> 3 params => 4+3=7!]
    #   Option iii: edge B(PQ)-W1 -> quad (P,B,W1,S) [k1] + pentagon (B,Q,W2,W1) split by B-W2 into tri(B,Q,W2) + quad?
    #     No, B-W2 splits (B,Q,W2,W1) into tri (B,Q,W2) + tri (B,W2,W1) => 2 tris, leaving k1=4 tris in (P,B,W1,S)!
    #     Check DoF: W1(2) + W2(2) + B(1) + (4-2) = 7! Total tris: 3 top + 2 right + 4 left = 9!
    for opt in ("P_W2", "P_W1"):
        for axis in ("A", "B"):
            for s in zz5:
                tb = TopologyBuilder(f"j2_dblrail_{opt}_{axis}_{_tag(s)}", "double_interior_j2")
                W1 = tb.add_free("W1")
                W2 = tb.add_free("W2")
                tb.add_tri(tb.S, W1, tb.T)
                tb.add_tri(W1, W2, tb.T)
                tb.add_tri(W2, tb.Q, tb.T)
                if opt == "P_W2":
                    tb.add_tri(tb.P, tb.Q, W2)
                    if axis == "A":
                        tb.add_quad_zigzag(tb.P, W2, tb.S, W1, s, prefix="Z")
                    else:
                        tb.add_quad_zigzag(W2, W1, tb.P, tb.S, s, prefix="Z")
                else:
                    tb.add_tri(tb.P, W1, tb.S)
                    if axis == "A":
                        tb.add_quad_zigzag(tb.P, tb.Q, W1, W2, s, prefix="Z")
                    else:
                        tb.add_quad_zigzag(tb.Q, W2, tb.P, W1, s, prefix="Z")
                yield tb.build()

    # 3B: Double-bent rail with B on PQ (4-step zig-zag on left OR right, both split edges!)
    for side in ("left4", "right4", "mid_split"):
        for axis in ("A", "B"):
            for s in zz4:
                tb = TopologyBuilder(f"j2_dblrailB_{side}_{axis}_{_tag(s)}", "double_interior_j2")
                W1 = tb.add_free("W1")
                W2 = tb.add_free("W2")
                B = tb.add_aff(tb.P, tb.Q, "B")
                tb.add_tri(tb.S, W1, tb.T)
                tb.add_tri(W1, W2, tb.T)
                tb.add_tri(W2, tb.Q, tb.T)
                if side == "left4":
                    tb.add_tri(B, tb.Q, W2)
                    tb.add_tri(B, W2, W1)
                    if axis == "A":
                        tb.add_quad_zigzag(tb.P, B, tb.S, W1, s, prefix="Z")
                    else:
                        tb.add_quad_zigzag(B, W1, tb.P, tb.S, s, prefix="Z")
                elif side == "right4":
                    tb.add_tri(tb.P, B, tb.S)
                    tb.add_tri(B, W1, tb.S)
                    if axis == "A":
                        tb.add_quad_zigzag(B, tb.Q, W1, W2, s, prefix="Z")
                    else:
                        tb.add_quad_zigzag(tb.Q, W2, B, W1, s, prefix="Z")
                else:
                    # (P, B, W1, S) [2] + (B, Q, W2, W1) wait -> total 3 + 2 + 4 = 9!
                    tb.add_tri(tb.P, B, W1)
                    tb.add_tri(tb.P, W1, tb.S)
                    if axis == "A":
                        tb.add_quad_zigzag(B, tb.Q, W1, W2, s, prefix="Z")
                    else:
                        tb.add_quad_zigzag(tb.Q, W2, B, W1, s, prefix="Z")
                yield tb.build()

    # 3C: Double-bent rail with R on QT + W1, W2 free!
    # Top/right: (S, W1, T), (W1, W2, T), (W2, R, T), (W2, Q, R) = 4 tris!
    # Remaining pentagon (P, Q, W2, W1, S) split by P-W2 or P-W1 into 1 tri + 4-step zig-zag!
    # Check DoF: W1(2) + W2(2) + R(1) + (4-2) = 7! Total tris: 4 + 1 + 4 = 9!
    for opt in ("P_W2", "P_W1"):
        for axis in ("A", "B"):
            for s in zz4:
                tb = TopologyBuilder(f"j2_dblrailR_{opt}_{axis}_{_tag(s)}", "double_interior_j2")
                W1 = tb.add_free("W1")
                W2 = tb.add_free("W2")
                R = tb.add_aff(tb.Q, tb.T, "R")
                tb.add_tri(tb.S, W1, tb.T)
                tb.add_tri(W1, W2, tb.T)
                tb.add_tri(W2, R, tb.T)
                tb.add_tri(W2, tb.Q, R)
                if opt == "P_W2":
                    tb.add_tri(tb.P, tb.Q, W2)
                    if axis == "A":
                        tb.add_quad_zigzag(tb.P, W2, tb.S, W1, s, prefix="Z")
                    else:
                        tb.add_quad_zigzag(W2, W1, tb.P, tb.S, s, prefix="Z")
                else:
                    tb.add_tri(tb.P, W1, tb.S)
                    if axis == "A":
                        tb.add_quad_zigzag(tb.P, tb.Q, W1, W2, s, prefix="Z")
                    else:
                        tb.add_quad_zigzag(tb.Q, W2, tb.P, W1, s, prefix="Z")
                yield tb.build()

    # 3D: Two interior vertices W1, W2 connected by an interior edge W1-W2!
    # Classic 6-triangle triangulation of square with 2 interior vertices W1, W2:
    #   (P, Q, W1), (Q, T, W2), (T, S, W2), (S, P, W1), (Q, W2, W1), (S, W1, W2) = 6 triangles!
    # Now subdivide 1, 2, or 3 of those 6 triangles into 9 total triangles using 3 T/boundary params!
    # Allocations of extra splits summing to +3 across the 6 triangles:
    base_tris_6 = [
        (0, 1, "W1"),  # 0: (P, Q, W1)
        (1, 2, "W2"),  # 1: (Q, T, W2)
        (2, 3, "W2"),  # 2: (T, S, W2)
        (3, 0, "W1"),  # 3: (S, P, W1)
        (1, "W2", "W1"),  # 4: (Q, W2, W1)
        (3, "W1", "W2"),  # 5: (S, W1, W2)
    ]
    # Split 3 distinct triangles each into 2 (C(6,3)=20 combos x edge choices)
    for combo in itertools.combinations(range(6), 3):
        for edge_modes in itertools.product(("ab", "bc", "ca"), repeat=3):
            # Keep compact: only test representative combinations where edge is on boundary or shared
            if combo[0] > 2 and edge_modes[0] == "ca":
                continue
            tb = TopologyBuilder(
                f"j2_tri6_s111_{'_'.join(map(str, combo))}_{'_'.join(edge_modes)}",
                "double_interior_j2",
            )
            W1 = tb.add_free("W1")
            W2 = tb.add_free("W2")
            mp_v = {"W1": W1, "W2": W2}
            split_map = dict(zip(combo, edge_modes))
            for idx, (a, b, c) in enumerate(base_tris_6):
                va = mp_v[a] if isinstance(a, str) else a
                vb = mp_v[b] if isinstance(b, str) else b
                vc = mp_v[c] if isinstance(c, str) else c
                if idx in split_map:
                    _dissect_tri_all_ways(tb, va, vb, vc, 2, split_map[idx], f"S{idx}")
                else:
                    tb.add_tri(va, vb, vc)
            yield tb.build()

    # 3E: Opposite-corner two free interior vertices W1 (near T) and W2 (near P)!
    # Outer 4 triangles: (S, W1, T), (W1, Q, T), (P, Q, W2), (P, W2, S)!
    # Wait: remaining central quad is (W2, Q, W1, S) CCW!
    # Dissect central quad (W2, Q, W1, S) into 5 triangles (ALL 30 5-step zig-zags, BOTH rail axes)!
    # Check DoF: W1(2) + W2(2) + 3 zig-zag T-nodes = 7! Total tris: 4 + 5 = 9!
    for axis in ("W2Q_SW1", "QW1_W2S"):
        for s in zz5:
            tb = TopologyBuilder(f"j2_opp_w1w2_{axis}_{_tag(s)}", "double_interior_j2")
            W1 = tb.add_free("W1")
            W2 = tb.add_free("W2")
            tb.add_tri(tb.S, W1, tb.T)
            tb.add_tri(W1, tb.Q, tb.T)
            tb.add_tri(tb.P, tb.Q, W2)
            tb.add_tri(tb.P, W2, tb.S)
            if axis == "W2Q_SW1":
                tb.add_quad_zigzag(W2, tb.Q, tb.S, W1, s, prefix="Z")
            else:
                tb.add_quad_zigzag(tb.Q, W1, W2, tb.S, s, prefix="Z")
            yield tb.build()


def gen_triple_interior_j3() -> Iterator[TopologySpec]:
    """Family 4: N=8 (j=3 THREE free interior vertices W1, W2, W3 -> 6 free + 1 T/boundary = 7 params!)."""
    # Base 8-triangle edge-to-edge triangulations of the square with 3 interior vertices!
    # Pattern A: Central triangle (W1, W2, W3) CCW surrounded by 7 triangles covering the square!
    #   (P, Q, W1), (Q, W2, W1), (Q, T, W2), (T, W3, W2), (T, S, W3), (S, P, W3), (P, W1, W3), (W1, W2, W3) = 8 tris!
    # Pick ANY 1 of those 8 triangles and split ANY of its 3 edges -> 9 triangles, 7 params!
    base_8A = [
        (0, 1, "W1"),
        (1, "W2", "W1"),
        (1, 2, "W2"),
        (2, "W3", "W2"),
        (2, 3, "W3"),
        (3, 0, "W3"),
        (0, "W1", "W3"),
        ("W1", "W2", "W3"),
    ]
    for idx_s in range(8):
        for mode in ("ab", "bc", "ca"):
            tb = TopologyBuilder(f"j3_tri8A_s{idx_s}_{mode}", "triple_interior_j3")
            W1 = tb.add_free("W1")
            W2 = tb.add_free("W2")
            W3 = tb.add_free("W3")
            mp_v = {"W1": W1, "W2": W2, "W3": W3}
            for idx, (a, b, c) in enumerate(base_8A):
                va = mp_v[a] if isinstance(a, str) else a
                vb = mp_v[b] if isinstance(b, str) else b
                vc = mp_v[c] if isinstance(c, str) else c
                if idx == idx_s:
                    _dissect_tri_all_ways(tb, va, vb, vc, 2, mode, "M")
                else:
                    tb.add_tri(va, vb, vc)
            yield tb.build()

    # Pattern B: Diagonal path S - W1 - W2 - W3 - Q (4 tris above from T, 4 tris below from P) = 8 tris!
    base_8B = [
        (3, "W1", 2),
        ("W1", "W2", 2),
        ("W2", "W3", 2),
        ("W3", 1, 2),
        (0, "W1", 3),
        (0, "W2", "W1"),
        (0, "W3", "W2"),
        (0, 1, "W3"),
    ]
    for idx_s in range(8):
        for mode in ("ab", "bc", "ca"):
            tb = TopologyBuilder(f"j3_path8B_s{idx_s}_{mode}", "triple_interior_j3")
            W1 = tb.add_free("W1")
            W2 = tb.add_free("W2")
            W3 = tb.add_free("W3")
            mp_v = {"W1": W1, "W2": W2, "W3": W3}
            for idx, (a, b, c) in enumerate(base_8B):
                va = mp_v[a] if isinstance(a, str) else a
                vb = mp_v[b] if isinstance(b, str) else b
                vc = mp_v[c] if isinstance(c, str) else c
                if idx == idx_s:
                    _dissect_tri_all_ways(tb, va, vb, vc, 2, mode, "M")
                else:
                    tb.add_tri(va, vb, vc)
            yield tb.build()

    # Pattern C: Pure edge-to-edge triangulation with 3 interior vertices + 1 boundary node (NO T-junctions at all!)
    # Wait: Pattern A/B splitting a boundary edge (PQ, QT, TS, SP) ALREADY covers pure triangulations with b=1, t=0, j=3!


def build_wave2a_specs() -> List[TopologySpec]:
    gens = [
        gen_w_sector_j1,
        gen_w_on_boundary_fan_j1,
        gen_double_interior_j2,
        gen_triple_interior_j3,
    ]
    specs: List[TopologySpec] = []
    seen = set()
    for g in gens:
        for sp in g():
            assert sp.n_triangles == 9, f"{sp.name}: {sp.n_triangles} tris"
            assert sp.n_params == 7, f"{sp.name}: {sp.n_params} params"
            if sp.name not in seen:
                seen.add(sp.name)
                specs.append(sp)
    return specs


def _init_worker() -> None:
    for env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[env] = "1"


def _eval_batch(args: Tuple[List[TopologySpec], int, int, int]) -> List[Dict]:
    specs, n_starts, slp_top_k, base_seed = args
    out: List[Dict] = []
    for idx, spec in enumerate(specs):
        opt = optimize_topology(
            spec,
            n_starts=n_starts,
            slp_top_k=slp_top_k,
            slp_threshold=0.05,
            seed=base_seed + idx * 19,
            verify_best=True,
        )
        # Extra deep starts if promising (< 2.5e-4)
        if opt.valid_float and opt.area_range < 2.5e-4:
            opt2 = optimize_topology(
                spec,
                n_starts=24,
                slp_top_k=6,
                slp_threshold=0.08,
                seed=base_seed + idx * 19 + 77777,
                verify_best=True,
            )
            if opt2.valid_float and opt2.area_range < opt.area_range:
                opt = opt2
        out.append(
            {
                "name": spec.name,
                "family": spec.family,
                "n_nodes": spec.n_nodes,
                "is_cyclic": spec.is_cyclic,
                "valid_float": opt.valid_float,
                "area_range": opt.area_range,
                "best_u": opt.best_u.tolist() if opt.best_u is not None else None,
                "areas": opt.areas.tolist() if opt.areas is not None else None,
                "elapsed_sec": opt.elapsed_sec,
            }
        )
    return out


def main() -> None:
    max_workers = min(14, max(1, (os.cpu_count() or 4) - 4))
    out_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "results"))
    os.makedirs(out_dir, exist_ok=True)
    ckpt_path = os.path.join(out_dir, "wave2a_checkpoint.jsonl")

    specs = build_wave2a_specs()
    spec_by_name = {s.name: s for s in specs}

    done: Dict[str, Dict] = {}
    if os.path.exists(ckpt_path):
        with open(ckpt_path, "r", encoding="utf-8") as fh:
            for line in fh:
                if line.strip():
                    rec = json.loads(line)
                    done[rec["name"]] = rec

    todo = [s for s in specs if s.name not in done]
    print(f"=== WAVE 2A DEEP j=1/2/3 SEARCH ===")
    print(f"Total: {len(specs)} | Checkpointed: {len(done)} | Remaining: {len(todo)}")
    print(f"Workers: {max_workers} | Paper r_9 = {R9_BENCHMARK:.12f} | Wave1 best = {CURRENT_RECORD:.12f}")
    sys.stdout.flush()

    t0 = time.perf_counter()
    if todo:
        batch_size = 24
        batches = [
            (todo[i : i + batch_size], 8, 2, 50000 + i * 37)
            for i in range(0, len(todo), batch_size)
        ]
        completed = 0
        best_r = min((r["area_range"] for r in done.values() if r["valid_float"]), default=1.0)
        best_nm = ""

        with open(ckpt_path, "a", encoding="utf-8") as ckpt_fh:
            with ProcessPoolExecutor(max_workers=max_workers, initializer=_init_worker) as pool:
                futs = [pool.submit(_eval_batch, b) for b in batches]
                for fut in as_completed(futs):
                    for rec in fut.result():
                        done[rec["name"]] = rec
                        ckpt_fh.write(json.dumps(rec) + "\n")
                        completed += 1
                        if rec["valid_float"] and rec["area_range"] < best_r:
                            best_r = rec["area_range"]
                            best_nm = rec["name"]
                    ckpt_fh.flush()
                    if completed % 360 == 0 or completed == len(todo):
                        el = time.perf_counter() - t0
                        print(
                            f"  [{completed:4d}/{len(todo)}] {completed/max(el,1e-6):5.1f} topo/s | "
                            f"best={best_r:.12f} ({best_nm})"
                        )
                        sys.stdout.flush()

    valid_recs = sorted(
        (r for r in done.values() if r["valid_float"]), key=lambda r: r["area_range"]
    )
    print(f"\n=== WAVE 2A COMPLETE in {time.perf_counter() - t0:.1f}s (valid={len(valid_recs)}/{len(done)}) ===")
    print("Top 30 Overall:")
    for rank, r in enumerate(valid_recs[:30], 1):
        tag = ""
        if r["area_range"] < CURRENT_RECORD - 1e-10:
            tag = " *** NEW ALL-TIME RECORD ***"
        elif r["area_range"] < R9_BENCHMARK - 1e-10:
            tag = " ** BEATS r_9 **"
        print(
            f"  #{rank:2d}  R = {r['area_range']:.15f}  "
            f"[{r['family']:18s} | N={r['n_nodes']}]  {r['name']}{tag}"
        )

    # Best per family
    print("\nBest per Family:")
    fam_best: Dict[str, Dict] = {}
    for r in valid_recs:
        if r["family"] not in fam_best:
            fam_best[r["family"]] = r
    for fam, r in sorted(fam_best.items(), key=lambda kv: kv[1]["area_range"]):
        print(f"  {fam:20s}: R = {r['area_range']:.15f}  ({r['name']})")

    # Automatically certify ALL distinct top candidates below r_9!
    cert_targets = []
    seen_r = []
    for r in valid_recs:
        if r["area_range"] >= R9_BENCHMARK:
            break
        if any(abs(r["area_range"] - prev) < 1e-11 for prev in seen_r):
            continue
        seen_r.append(r["area_range"])
        cert_targets.append(r)
        if len(cert_targets) >= 20:
            break

    certified = []
    if cert_targets:
        print(f"\n=== AUTOMATIC EXACT RATIONAL CERTIFICATION ({len(cert_targets)} distinct sub-r_9 values) ===")
        for r in cert_targets:
            spec = spec_by_name[r["name"]]
            cert = refine_and_certify_candidate(
                spec, np.array(r["best_u"], dtype=np.float64), dps=80, rational_digits=28
            )
            rep_rat = cert["rep_rat"]
            print(
                f"  {spec.name}: valid={rep_rat.valid} cert={rep_rat.certified} "
                f"beats_r9={rep_rat.beats_r9} R={rep_rat.area_range_str} "
                f"(2lvl_mp={cert['mp_two_level_polished']})"
            )
            if rep_rat.valid and rep_rat.certified and rep_rat.beats_r9:
                rec_path = os.path.join(out_dir, f"WORLD_RECORD_CERTIFIED_{spec.name}.json")
                with open(rec_path, "w", encoding="utf-8") as fh:
                    json.dump(
                        {
                            "name": spec.name,
                            "family": spec.family,
                            "certified_exact_rational": True,
                            "beats_r9_certified": True,
                            "area_range_35dps": rep_rat.area_range_str,
                            "r9_benchmark": f"{R9_BENCHMARK:.18f}",
                            "mp_two_level_polished": cert["mp_two_level_polished"],
                            "two_level_pattern": cert["two_level_pattern"],
                            "u_hp_45dps": cert["u_hp_45dps"],
                            "u_fraction": cert["u_fraction"],
                            "nodes": [
                                {"kind": nd.kind, "a": nd.a, "b": nd.b, "name": nd.name}
                                for nd in spec.nodes
                            ],
                            "triangles": spec.triangles,
                        },
                        fh,
                        indent=2,
                    )
                certified.append((spec.name, rep_rat.area_range_str, rec_path))

    with open(os.path.join(out_dir, "wave2a_leaderboard.json"), "w", encoding="utf-8") as fh:
        json.dump(
            {
                "total": len(done),
                "valid": len(valid_recs),
                "top_50": valid_recs[:50],
                "family_best": fam_best,
                "certified": certified,
            },
            fh,
            indent=2,
        )


if __name__ == "__main__":
    main()
