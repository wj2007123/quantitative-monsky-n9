"""Wave 1: High-yield structured n=9 dissection topology families.

Generates ~1,500+ mathematically diverse, valid n=9 (DoF=7) topologies across:
  1. tilted_7plus2: all 62 zig-zag signs + slanted-rail & cap variants
  2. corner_cut_7plus2: corner wedge (2 tris) + cap + 6-step zig-zag (both rail axes)
  3. two_cap_7step: opposite-corner, opposite-side slanted-rail, adjacent-side two-cap
  4. three_cap_6step & four_cap_5step: 3/4 corner caps + inner quad dissections
  5. tilted_6plus3 & tilted_5plus4: tilted chord splitting square into 6+3 or 5+4
  6. t_split_3quads: T-chord splitting square into 3 quads (5+2+2, 4+3+2, 3+3+3)
  7. cyclic_pinwheel_4 & cyclic_pinwheel_3: genuine cyclic T-junction swirls!
  8. bent_rail_j1 & star_j1: N=10 (j=1 free interior vertex) bent-rail zig-zags!
"""

from __future__ import annotations

import itertools
import os
import sys
from typing import Iterator, List, Sequence, Tuple

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.topology import TopologyBuilder, TopologySpec


def _all_zigzag_signs(m: int, canonical_half: bool = False) -> List[Tuple[int, ...]]:
    """All valid m-step two-rail zig-zag sign sequences (at least one -1 and one +1)."""
    seqs: List[Tuple[int, ...]] = []
    for bits in itertools.product((-1, +1), repeat=m):
        if -1 in bits and +1 in bits:
            if canonical_half and bits[0] == +1:
                continue
            seqs.append(bits)
    return seqs


def _sign_tag(signs: Sequence[int]) -> str:
    return "".join("m" if s == -1 else "p" for s in signs)


def _add_tri_dissect_k(tb: TopologyBuilder, v0: int, v1: int, v2: int, k: int, prefix: str) -> None:
    """Dissect triangle (v0, v1, v2) into k triangles using k-1 parameters."""
    if k == 1:
        tb.add_tri(v0, v1, v2)
    elif k == 2:
        m = tb.add_aff(v1, v2, f"{prefix}M")
        tb.add_tri(v0, v1, m)
        tb.add_tri(v0, m, v2)
    else:
        tb.add_tri_fan(v0, v1, v2, k, prefix=prefix)


def gen_tilted_7plus2() -> Iterator[TopologySpec]:
    """Family 1: Tilted 7+2 strip variants (all 62 zig-zag signs + alternate rail axes/caps)."""
    signs6 = _all_zigzag_signs(6)

    # 1A: Standard tilted-strip (right 2-tri strip EQTF, top cap SFR, 6-step zig-zag on PERS)
    for s in signs6:
        tb = TopologyBuilder(f"t7p2_topcap_{_sign_tag(s)}", "tilted_7plus2")
        E = tb.add_aff(tb.P, tb.Q, "E")
        F = tb.add_aff(tb.S, tb.T, "F")
        R = tb.add_aff(E, F, "R")
        tb.add_tri(tb.S, R, F)
        tb.add_tri(E, tb.Q, tb.T)
        tb.add_tri(E, tb.T, F)
        tb.add_quad_zigzag(tb.P, E, tb.S, R, s, prefix="Z")
        yield tb.build()

    # 1B: Tilted-strip with alternate rail orientation in PERS (rails PS and ER, start PE, end SR)
    for s in signs6:
        tb = TopologyBuilder(f"t7p2_topcap_alt_{_sign_tag(s)}", "tilted_7plus2")
        E = tb.add_aff(tb.P, tb.Q, "E")
        F = tb.add_aff(tb.S, tb.T, "F")
        R = tb.add_aff(E, F, "R")
        tb.add_tri(tb.S, R, F)
        tb.add_tri(E, tb.Q, tb.T)
        tb.add_tri(E, tb.T, F)
        # Quad (P, S, R, E) -> CCW is (P, E, R, S); rails (P->S) and (E->R)
        # Wait: add_quad_zigzag(b0, b_end, u0, u_end) expects quad (b0, b_end, u_end, u0) CCW!
        # Let b0=E, b_end=R, u0=P, u_end=S -> quad (E, R, S, P) is CCW!
        tb.add_quad_zigzag(E, R, tb.P, tb.S, s, prefix="Z")
        yield tb.build()

    # 1C: Tilted-strip with LEFT cap (P, B0, S) + 6-step zig-zag between SLANTED rails (S->B0, F->E)
    for s in signs6:
        tb = TopologyBuilder(f"t7p2_leftcap_slant_{_sign_tag(s)}", "tilted_7plus2")
        E = tb.add_aff(tb.P, tb.Q, "E")
        F = tb.add_aff(tb.S, tb.T, "F")
        B0 = tb.add_aff(tb.P, E, "B0")
        tb.add_tri(tb.P, B0, tb.S)
        tb.add_tri(E, tb.Q, tb.T)
        tb.add_tri(E, tb.T, F)
        # Quad (B0, E, F, S) CCW -> rails (B0->S) and (E->F)?
        # b0=E, b_end=F, u0=B0, u_end=S -> quad (E, F, S, B0) is CCW!
        tb.add_quad_zigzag(E, F, B0, tb.S, s, prefix="Z")
        yield tb.build()

    # 1D: Tilted-strip with TOP-LEFT cap (P, S, U0) + 6-step zig-zag between slanted rails (P->U0, E->F)
    for s in signs6:
        tb = TopologyBuilder(f"t7p2_tlcap_slant_{_sign_tag(s)}", "tilted_7plus2")
        E = tb.add_aff(tb.P, tb.Q, "E")
        F = tb.add_aff(tb.S, tb.T, "F")
        U0 = tb.add_aff(tb.S, F, "U0")
        tb.add_tri(tb.P, U0, tb.S)
        tb.add_tri(E, tb.Q, tb.T)
        tb.add_tri(E, tb.T, F)
        # Quad (P, E, F, U0) CCW -> b0=E, b_end=F, u0=P, u_end=U0 -> (E, F, U0, P) is CCW!
        tb.add_quad_zigzag(E, F, tb.P, U0, s, prefix="Z")
        yield tb.build()

    # 1E: Tilted-strip with cap at BOTTOM-RIGHT of left quad (P, E, R) + zig-zag in (P, R, F, S)
    # Wait: E=(e,0), F=(f,1) can tilt either way (e<f or e>f), so bottom-right cap with R on EF
    # vs top-right cap are equivalent by y-flip EXCEPT wait: we already allow e>f and e<f freely!
    # What IS genuinely new: cap at TOP-LEFT touching left side PS: (S, F, L0) with L0 on PS!
    for s in signs6:
        tb = TopologyBuilder(f"t7p2_leftwallcap_{_sign_tag(s)}", "tilted_7plus2")
        E = tb.add_aff(tb.P, tb.Q, "E")
        F = tb.add_aff(tb.S, tb.T, "F")
        L0 = tb.add_aff(tb.P, tb.S, "L0")
        tb.add_tri(L0, F, tb.S)
        tb.add_tri(E, tb.Q, tb.T)
        tb.add_tri(E, tb.T, F)
        # Remaining quad (P, E, F, L0) CCW -> rails (P->E, L0->F)
        tb.add_quad_zigzag(tb.P, E, L0, F, s, prefix="Z")
        yield tb.build()


def gen_corner_cut_7plus2() -> Iterator[TopologySpec]:
    """Family 2: Corner-cut 2-tri wedge + top cap + 6-step zig-zag inside non-parallel quad."""
    signs6 = _all_zigzag_signs(6)

    # Corner Q cut by segment E(on PQ) -- F(on QT); triangle EQF split into 2 via M on EQ (or R on EF)
    # Remaining pentagon PEFTS split by diagonal SF into cap (S, F, T) + quad (P, E, F, S)!
    for split_mode in ("M_on_EQ", "R_on_EF"):
        for axis in ("PE_SF", "EF_PS"):
            for s in signs6:
                tb = TopologyBuilder(f"cc7p2_{split_mode}_{axis}_{_sign_tag(s)}", "corner_cut_7plus2")
                E = tb.add_aff(tb.P, tb.Q, "E")
                F = tb.add_aff(tb.Q, tb.T, "F")
                if split_mode == "M_on_EQ":
                    M = tb.add_aff(E, tb.Q, "M")
                    tb.add_tri(E, M, F)
                    tb.add_tri(M, tb.Q, F)
                else:
                    R = tb.add_aff(E, F, "R")
                    tb.add_tri(E, tb.Q, R)
                    tb.add_tri(R, tb.Q, F)
                # Cap SFT
                tb.add_tri(tb.S, F, tb.T)
                # Quad (P, E, F, S) CCW
                if axis == "PE_SF":
                    tb.add_quad_zigzag(tb.P, E, tb.S, F, s, prefix="Z")
                else:
                    # (E, F, S, P) CCW -> rails E->F and P->S
                    tb.add_quad_zigzag(E, F, tb.P, tb.S, s, prefix="Z")
                yield tb.build()


def gen_two_cap_7step() -> Iterator[TopologySpec]:
    """Family 3: Two-cap + 7-step zig-zag (NOT excluded by arXiv:2609.22693!)."""
    signs7 = _all_zigzag_signs(7)

    # 3A: Opposite-corner two-cap: Cap1=(S, R1, T) with R1 on QT, Cap2=(P, Q, R2) with R2 on PS
    # Remaining quad (R2, Q, R1, S) CCW -> slanted rails (R2->Q, S->R1)
    for s in signs7:
        tb = TopologyBuilder(f"twocap_opp_{_sign_tag(s)}", "two_cap_7step")
        R1 = tb.add_aff(tb.Q, tb.T, "R1")
        R2 = tb.add_aff(tb.P, tb.S, "R2")
        tb.add_tri(tb.S, R1, tb.T)
        tb.add_tri(tb.P, tb.Q, R2)
        tb.add_quad_zigzag(R2, tb.Q, tb.S, R1, s, prefix="Z")
        yield tb.build()

    # 3B: Opposite-side slanted-rail two-cap: Cap1=(P, B, S) with B on PQ, Cap2=(Q, T, F) with F on ST
    # Remaining quad (B, Q, F, S) CCW -> slanted rails (Q->F, B->S) i.e. (Q, F, S, B) CCW!
    for s in signs7:
        tb = TopologyBuilder(f"twocap_slant_{_sign_tag(s)}", "two_cap_7step")
        B = tb.add_aff(tb.P, tb.Q, "B")
        F = tb.add_aff(tb.S, tb.T, "F")
        tb.add_tri(tb.P, B, tb.S)
        tb.add_tri(tb.Q, tb.T, F)
        tb.add_quad_zigzag(tb.Q, F, B, tb.S, s, prefix="Z")
        yield tb.build()

    # 3C: Adjacent-side shared-node two-cap: Cap1=(P, B, S), Cap2=(B, Q, R1) with R1 on QT
    # Remaining quad (S, B, R1, T) -> CCW is (B, R1, T, S)
    for axis in ("BR_ST", "RT_BS"):
        for s in signs7:
            tb = TopologyBuilder(f"twocap_adj_{axis}_{_sign_tag(s)}", "two_cap_7step")
            B = tb.add_aff(tb.P, tb.Q, "B")
            R1 = tb.add_aff(tb.Q, tb.T, "R1")
            tb.add_tri(tb.P, B, tb.S)
            tb.add_tri(B, tb.Q, R1)
            if axis == "BR_ST":
                # (B, R1, T, S) CCW -> rails B->R1 and S->T
                tb.add_quad_zigzag(B, R1, tb.S, tb.T, s, prefix="Z")
            else:
                # (R1, T, S, B) CCW -> rails R1->T and B->S
                tb.add_quad_zigzag(R1, tb.T, B, tb.S, s, prefix="Z")
            yield tb.build()


def gen_three_and_four_cap() -> Iterator[TopologySpec]:
    """Family 4: 3-cap + 6-step zig-zag and 4-cap + 5-step / j=1 inner quad."""
    signs6 = _all_zigzag_signs(6)
    signs5 = _all_zigzag_signs(5)

    # 4A: 3-cap (P,B,S), (B,Q,R), (F,R,T) -> remaining quad (B, R, F, S) CCW
    for axis in ("BR_SF", "RF_BS"):
        for s in signs6:
            tb = TopologyBuilder(f"threecapA_{axis}_{_sign_tag(s)}", "three_cap_6step")
            B = tb.add_aff(tb.P, tb.Q, "B")
            R = tb.add_aff(tb.Q, tb.T, "R")
            F = tb.add_aff(tb.S, tb.T, "F")
            tb.add_tri(tb.P, B, tb.S)
            tb.add_tri(B, tb.Q, R)
            tb.add_tri(F, R, tb.T)
            if axis == "BR_SF":
                tb.add_quad_zigzag(B, R, tb.S, F, s, prefix="Z")
            else:
                tb.add_quad_zigzag(R, F, B, tb.S, s, prefix="Z")
            yield tb.build()

    # 4B: 3-cap (P, A1, A4), (A1, Q, A2), (S, A4, T) -> remaining quad (A1, A2, T, A4) CCW
    for axis in ("12_4T", "2T_14"):
        for s in signs6:
            tb = TopologyBuilder(f"threecapB_{axis}_{_sign_tag(s)}", "three_cap_6step")
            A1 = tb.add_aff(tb.P, tb.Q, "A1")
            A2 = tb.add_aff(tb.Q, tb.T, "A2")
            A4 = tb.add_aff(tb.P, tb.S, "A4")
            tb.add_tri(tb.P, A1, A4)
            tb.add_tri(A1, tb.Q, A2)
            tb.add_tri(tb.S, A4, tb.T)
            if axis == "12_4T":
                tb.add_quad_zigzag(A1, A2, A4, tb.T, s, prefix="Z")
            else:
                tb.add_quad_zigzag(A2, tb.T, A1, A4, s, prefix="Z")
            yield tb.build()

    # 4C: 4-cap around central quad (A1, A2, A3, A4) + 5-step zig-zag (30 signs)
    for s in signs5:
        tb = TopologyBuilder(f"fourcap_zz5_{_sign_tag(s)}", "four_cap_5step")
        A1 = tb.add_aff(tb.P, tb.Q, "A1")
        A2 = tb.add_aff(tb.Q, tb.T, "A2")
        A3 = tb.add_aff(tb.S, tb.T, "A3")
        A4 = tb.add_aff(tb.P, tb.S, "A4")
        tb.add_tri(tb.P, A1, A4)
        tb.add_tri(tb.Q, A2, A1)
        tb.add_tri(tb.T, A3, A2)
        tb.add_tri(tb.S, A4, A3)
        tb.add_quad_zigzag(A1, A2, A4, A3, s, prefix="Z")
        yield tb.build()

    # 4D: 4-cap around central quad + 1 free interior vertex W + 1 T-node on inner side (j=1, DoF=7)
    tb = TopologyBuilder("fourcap_inner_star_j1", "four_cap_5step")
    A1 = tb.add_aff(tb.P, tb.Q, "A1")
    A2 = tb.add_aff(tb.Q, tb.T, "A2")
    A3 = tb.add_aff(tb.S, tb.T, "A3")
    A4 = tb.add_aff(tb.P, tb.S, "A4")
    W = tb.add_free("W")
    M = tb.add_aff(A1, A2, "M")
    tb.add_tri(tb.P, A1, A4)
    tb.add_tri(tb.Q, A2, A1)
    tb.add_tri(tb.T, A3, A2)
    tb.add_tri(tb.S, A4, A3)
    tb.add_tri(W, A1, M)
    tb.add_tri(W, M, A2)
    tb.add_tri(W, A2, A3)
    tb.add_tri(W, A3, A4)
    tb.add_tri(W, A4, A1)
    yield tb.build()


def gen_tilted_6plus3_and_5plus4() -> Iterator[TopologySpec]:
    """Family 5: Tilted full chord EF splitting square into 6+3 or 5+4."""
    signs3 = _all_zigzag_signs(3)  # 6 sequences
    signs4 = _all_zigzag_signs(4)  # 14 sequences
    signs5 = _all_zigzag_signs(5)  # 30 sequences
    signs6 = _all_zigzag_signs(6)  # 62 sequences

    # 5A: Tilted 6+3 where left quad PEFS uses cap(S,R,F) + 5-step zig-zag, right EQTF uses 3-step zig-zag
    # Right EQTF (E,Q,T,F) CCW: 3-step zig-zag along (E->Q, F->T) uses 1 boundary node on EQ or FT
    # Or along (Q->T, E->F) uses 1 node on QT or EF!
    for r_axis in ("EQ_FT", "QT_EF"):
        for sr in [(-1, +1, -1), (+1, -1, +1), (-1, -1, +1), (+1, +1, -1)]:
            for sl in signs5:
                tb = TopologyBuilder(
                    f"t6p3_lcap_{r_axis}_{_sign_tag(sr)}_{_sign_tag(sl)}",
                    "tilted_6plus3",
                )
                E = tb.add_aff(tb.P, tb.Q, "E")
                F = tb.add_aff(tb.S, tb.T, "F")
                R = tb.add_aff(E, F, "R")
                tb.add_tri(tb.S, R, F)
                tb.add_quad_zigzag(tb.P, E, tb.S, R, sl, prefix="ZL")
                if r_axis == "EQ_FT":
                    tb.add_quad_zigzag(E, tb.Q, F, tb.T, sr, prefix="ZR")
                else:
                    tb.add_quad_zigzag(tb.Q, tb.T, E, F, sr, prefix="ZR")
                yield tb.build()

    # 5B: Tilted 5+4 where left PEFS uses cap(S,R,F) + 4-step zig-zag (14 signs), right EQTF uses 4-step zig-zag (14 signs)
    for sr in [(-1, +1, -1, +1), (+1, -1, +1, -1), (-1, +1, +1, -1), (+1, -1, -1, +1), (-1, -1, +1, +1), (+1, +1, -1, -1)]:
        for sl in signs4:
            tb = TopologyBuilder(
                f"t5p4_lcap_{_sign_tag(sr)}_{_sign_tag(sl)}",
                "tilted_5plus4",
            )
            E = tb.add_aff(tb.P, tb.Q, "E")
            F = tb.add_aff(tb.S, tb.T, "F")
            R = tb.add_aff(E, F, "R")
            tb.add_tri(tb.S, R, F)
            tb.add_quad_zigzag(tb.P, E, tb.S, R, sl, prefix="ZL")
            tb.add_quad_zigzag(E, tb.Q, F, tb.T, sr, prefix="ZR")
            yield tb.build()

    # 5C: Tilted 5+4 with caps on BOTH sides (L: cap + 4-step, R: cap(E, Q, R2) + 3-step)
    for sr in signs3:
        for sl in signs4:
            tb = TopologyBuilder(
                f"t5p4_bothcap_{_sign_tag(sr)}_{_sign_tag(sl)}",
                "tilted_5plus4",
            )
            E = tb.add_aff(tb.P, tb.Q, "E")
            F = tb.add_aff(tb.S, tb.T, "F")
            R1 = tb.add_aff(E, F, "R1")
            R2 = tb.add_aff(tb.Q, tb.T, "R2")
            tb.add_tri(tb.S, R1, F)
            tb.add_quad_zigzag(tb.P, E, tb.S, R1, sl, prefix="ZL")
            tb.add_tri(E, tb.Q, R2)
            # Remaining right quad (E, R2, T, F) CCW
            tb.add_quad_zigzag(E, R2, F, tb.T, sr, prefix="ZR")
            yield tb.build()

    # 5D: Tilted 6+3 direct zig-zag on slanted rails (P->S, E->F) x right 3-step
    for sr in [(-1, +1, -1), (+1, -1, +1)]:
        for sl in signs6:
            tb = TopologyBuilder(f"t6p3_direct_{_sign_tag(sr)}_{_sign_tag(sl)}", "tilted_6plus3")
            E = tb.add_aff(tb.P, tb.Q, "E")
            F = tb.add_aff(tb.S, tb.T, "F")
            tb.add_quad_zigzag(E, F, tb.P, tb.S, sl, prefix="ZL")
            tb.add_quad_zigzag(E, tb.Q, F, tb.T, sr, prefix="ZR")
            yield tb.build()


def gen_tsplit_3quads() -> Iterator[TopologySpec]:
    """Family 6: T-chord splitting square into 3 non-parallel quads totaling 9 triangles."""
    # Chord E(PQ)--F(ST), plus T-chord G(PS)--R(EF).
    # Quads:
    #   Q_bl = (P, E, R, G) CCW
    #   Q_tl = (G, R, F, S) CCW
    #   Q_r  = (E, Q, T, F) CCW
    # Triangle allocations (k_bl, k_tl, k_r) summing to 9 with each >= 2:
    allocs = [
        (5, 2, 2),
        (4, 3, 2),
        (3, 3, 3),
        (2, 2, 5),
        (3, 2, 4),
    ]
    rep_signs = {
        2: [(-1, +1), (+1, -1)],
        3: [(-1, +1, -1), (+1, -1, +1), (-1, -1, +1), (+1, +1, -1)],
        4: [(-1, +1, -1, +1), (+1, -1, +1, -1), (-1, +1, +1, -1), (+1, -1, -1, +1), (-1, -1, +1, -1), (+1, +1, -1, +1)],
        5: _all_zigzag_signs(5),
    }

    for k_bl, k_tl, k_r in allocs:
        s_bl_list = rep_signs[k_bl]
        s_tl_list = rep_signs[k_tl]
        s_r_list = rep_signs[k_r]
        # Limit cartesian explosion for (5,2,2)/(4,3,2) while staying thorough
        for s_bl in s_bl_list:
            for s_tl in s_tl_list[:2 if k_bl == 5 else 4]:
                for s_r in s_r_list[:2 if max(k_bl, k_tl) >= 4 else 4]:
                    tb = TopologyBuilder(
                        f"tsplit_{k_bl}_{k_tl}_{k_r}_{_sign_tag(s_bl)}_{_sign_tag(s_tl)}_{_sign_tag(s_r)}",
                        "t_split_3quads",
                    )
                    E = tb.add_aff(tb.P, tb.Q, "E")
                    F = tb.add_aff(tb.S, tb.T, "F")
                    R = tb.add_aff(E, F, "R")
                    G = tb.add_aff(tb.P, tb.S, "G")
                    tb.add_quad_zigzag(tb.P, E, G, R, s_bl, prefix="BL")
                    tb.add_quad_zigzag(G, R, tb.S, F, s_tl, prefix="TL")
                    tb.add_quad_zigzag(E, tb.Q, F, tb.T, s_r, prefix="RT")
                    yield tb.build()


def gen_cyclic_pinwheels() -> Iterator[TopologySpec]:
    """Family 7: Genuine CYCLIC T-junction topologies (4-cycle & 3-cycle pinwheels)!"""
    signs5 = _all_zigzag_signs(5)
    signs4 = _all_zigzag_signs(4)
    signs3 = _all_zigzag_signs(3)

    # 7A: 4-cycle pinwheel around inner quad (V1, V2, V3, V4) dissected by all 30 5-step zig-zags!
    # V4 on (P, V1), V1 on (Q, V2), V2 on (T, V3), V3 on (S, V4)
    # Outer 4 triangles: (P, Q, V1), (Q, T, V2), (T, S, V3), (S, P, V4)
    for s in signs5:
        tb = TopologyBuilder(f"pin4_zz5_{_sign_tag(s)}", "cyclic_pinwheel_4")
        V1 = tb.add_placeholder_aff("V1")
        V2 = tb.add_placeholder_aff("V2")
        V3 = tb.add_placeholder_aff("V3")
        V4 = tb.add_placeholder_aff("V4")
        tb.wire_aff(V1, tb.Q, V2)
        tb.wire_aff(V2, tb.T, V3)
        tb.wire_aff(V3, tb.S, V4)
        tb.wire_aff(V4, tb.P, V1)
        tb.add_tri(tb.P, tb.Q, V1)
        tb.add_tri(tb.Q, tb.T, V2)
        tb.add_tri(tb.T, tb.S, V3)
        tb.add_tri(tb.S, tb.P, V4)
        tb.add_quad_zigzag(V1, V2, V4, V3, s, prefix="IN")
        yield tb.build()

    # 7B: 4-cycle pinwheel + cap on inner quad + 4-step zig-zag (14 signs)
    for s in signs4:
        tb = TopologyBuilder(f"pin4_cap_zz4_{_sign_tag(s)}", "cyclic_pinwheel_4")
        V1 = tb.add_placeholder_aff("V1")
        V2 = tb.add_placeholder_aff("V2")
        V3 = tb.add_placeholder_aff("V3")
        V4 = tb.add_placeholder_aff("V4")
        tb.wire_aff(V1, tb.Q, V2)
        tb.wire_aff(V2, tb.T, V3)
        tb.wire_aff(V3, tb.S, V4)
        tb.wire_aff(V4, tb.P, V1)
        tb.add_tri(tb.P, tb.Q, V1)
        tb.add_tri(tb.Q, tb.T, V2)
        tb.add_tri(tb.T, tb.S, V3)
        tb.add_tri(tb.S, tb.P, V4)
        R = tb.add_aff(V2, V3, "R")
        tb.add_tri(V4, R, V3)
        tb.add_quad_zigzag(V1, V2, V4, R, s, prefix="IN")
        yield tb.build()

    # 7C: 4-cycle pinwheel + free interior vertex W + 1 T-node (j=1, cyclic!)
    tb = TopologyBuilder("pin4_inner_star_j1", "cyclic_pinwheel_4")
    V1 = tb.add_placeholder_aff("V1")
    V2 = tb.add_placeholder_aff("V2")
    V3 = tb.add_placeholder_aff("V3")
    V4 = tb.add_placeholder_aff("V4")
    tb.wire_aff(V1, tb.Q, V2)
    tb.wire_aff(V2, tb.T, V3)
    tb.wire_aff(V3, tb.S, V4)
    tb.wire_aff(V4, tb.P, V1)
    tb.add_tri(tb.P, tb.Q, V1)
    tb.add_tri(tb.Q, tb.T, V2)
    tb.add_tri(tb.T, tb.S, V3)
    tb.add_tri(tb.S, tb.P, V4)
    W = tb.add_free("W")
    M = tb.add_aff(V1, V2, "M")
    tb.add_tri(W, V1, M)
    tb.add_tri(W, M, V2)
    tb.add_tri(W, V2, V3)
    tb.add_tri(W, V3, V4)
    tb.add_tri(W, V4, V1)
    yield tb.build()

    # 7D: 3-cycle pinwheel! Anchor P, Q, F(on ST).
    # V1 on (Q, V2), V2 on (F, V3), V3 on (P, V1) -> inner triangle (V1, V2, V3) CCW!
    # Outer pieces:
    #   bottom tri (P, Q, V1) [1 tri]
    #   right quad (Q, T, F, V2) [k1 tris]
    #   left quad  (F, S, P, V3) [k2 tris]
    #   inner tri  (V1, V2, V3)  [k3 tris]
    # with k1 + k2 + k3 = 8!
    splits_3cyc = [
        (5, 2, 1),
        (4, 3, 1),
        (4, 2, 2),
        (3, 3, 2),
        (3, 2, 3),
        (2, 2, 4),
    ]
    sign_bank = {
        2: [(-1, +1), (+1, -1)],
        3: signs3,
        4: [(-1, +1, -1, +1), (+1, -1, +1, -1), (-1, +1, +1, -1), (+1, -1, -1, +1)],
        5: _all_zigzag_signs(5)[:16],
    }
    for k1, k2, k3 in splits_3cyc:
        for s1 in sign_bank[k1]:
            for s2 in sign_bank[k2][:2 if k1 >= 4 else 4]:
                tb = TopologyBuilder(
                    f"pin3_{k1}_{k2}_{k3}_{_sign_tag(s1)}_{_sign_tag(s2)}",
                    "cyclic_pinwheel_3",
                )
                F = tb.add_aff(tb.S, tb.T, "F")
                V1 = tb.add_placeholder_aff("V1")
                V2 = tb.add_placeholder_aff("V2")
                V3 = tb.add_placeholder_aff("V3")
                tb.wire_aff(V1, tb.Q, V2)
                tb.wire_aff(V2, F, V3)
                tb.wire_aff(V3, tb.P, V1)
                tb.add_tri(tb.P, tb.Q, V1)
                # Right quad (Q, T, F, V2) CCW -> rails (Q->T, V2->F)
                tb.add_quad_zigzag(tb.Q, tb.T, V2, F, s1, prefix="QR")
                # Left quad (F, S, P, V3) CCW -> rails (F->S, V3->P)
                tb.add_quad_zigzag(F, tb.S, V3, tb.P, s2, prefix="QL")
                # Inner triangle (V1, V2, V3)
                _add_tri_dissect_k(tb, V1, V2, V3, k3, prefix="IN")
                yield tb.build()


def gen_bent_rail_j1() -> Iterator[TopologySpec]:
    """Family 8: N=10 (j=1 free interior vertex) bent-rail zig-zag & interior-star families!"""
    signs2 = [(-1, +1), (+1, -1)]
    signs3 = _all_zigzag_signs(3)
    signs4 = [(-1, +1, -1, +1), (+1, -1, +1, -1), (-1, +1, +1, -1), (+1, -1, -1, +1), (-1, -1, +1, -1), (+1, +1, -1, +1)]
    signs5 = _all_zigzag_signs(5)
    bank = {2: signs2, 3: signs3, 4: signs4, 5: signs5}

    # 8A: Bent upper rail S -> W(free) -> R(on QT)!
    # Upper cap becomes 2 triangles: (S, W, T) and (W, R, T).
    # Connect W to B(on PQ), splitting lower pentagon into TWO quads:
    #   Q1 = (P, B, W, S) CCW (k1 tris),  Q2 = (B, Q, R, W) CCW (k2 tris), k1 + k2 = 7!
    # Check DoF: W(2) + R(1) + B(1) + (k1-2) + (k2-2) = 7!
    for k1, k2 in [(2, 5), (3, 4), (4, 3), (5, 2)]:
        for s1 in bank[k1]:
            for s2 in bank[k2][:4 if max(k1, k2) == 5 else 6]:
                tb = TopologyBuilder(
                    f"bent_j1_{k1}_{k2}_{_sign_tag(s1)}_{_sign_tag(s2)}",
                    "bent_rail_j1",
                )
                W = tb.add_free("W")
                R = tb.add_aff(tb.Q, tb.T, "R")
                B = tb.add_aff(tb.P, tb.Q, "B")
                tb.add_tri(tb.S, W, tb.T)
                tb.add_tri(W, R, tb.T)
                tb.add_quad_zigzag(tb.P, B, tb.S, W, s1, prefix="Q1")
                tb.add_quad_zigzag(B, tb.Q, W, R, s2, prefix="Q2")
                yield tb.build()

    # 8B: Bent upper rail with tilted right strip! (Tilted-strip where U1 or U2 is freed to j=1!)
    # Wait: freeing U1 adds +1 DoF, so to keep DoF=7 we drop one T-node (e.g., cap becomes 2 tris
    # (S, W, F) and (W, R, F), and left pentagon splits into Q1=(P, B, W, S) [k1] + Q2=(B, E, R, W) [k2]
    # with k1 + k2 = 5 -> total 2(right) + 2(cap) + 5 = 9 tris, DoF = E(1)+F(1)+R(1)+W(2)+B(1)+(k1-2)+(k2-2) = 7!)
    for k1, k2 in [(2, 3), (3, 2)]:
        for s1 in bank[k1]:
            for s2 in bank[k2]:
                tb = TopologyBuilder(
                    f"bent_tilted_j1_{k1}_{k2}_{_sign_tag(s1)}_{_sign_tag(s2)}",
                    "bent_rail_j1",
                )
                E = tb.add_aff(tb.P, tb.Q, "E")
                F = tb.add_aff(tb.S, tb.T, "F")
                R = tb.add_aff(E, F, "R")
                W = tb.add_free("W")
                B = tb.add_aff(tb.P, E, "B")
                tb.add_tri(E, tb.Q, tb.T)
                tb.add_tri(E, tb.T, F)
                tb.add_tri(tb.S, W, F)
                tb.add_tri(W, R, F)
                tb.add_quad_zigzag(tb.P, B, tb.S, W, s1, prefix="Q1")
                tb.add_quad_zigzag(B, E, W, R, s2, prefix="Q2")
                yield tb.build()

    # 8C: Central interior vertex W connected to 4 corners (4 triangles split into 9 via T-chains!)
    # Wait: W(2) splits square into 4 triangles (P,Q,W), (Q,T,W), (T,S,W), (S,P,W).
    # Allocate (k1, k2, k3, k4) summing to 9, each >= 1; each triangle fan uses k_i - 1 params -> 2 + 9 - 4 = 7!
    # Even better: cut each triangle with arbitrary apex choice (W vs square corner)!
    star_allocs = [
        (3, 2, 2, 2),
        (4, 2, 2, 1),
        (4, 3, 1, 1),
        (3, 3, 2, 1),
        (5, 2, 1, 1),
    ]
    for alloc in star_allocs:
        for apex_mode in ("W_apex", "corner_apex", "mixed"):
            tb = TopologyBuilder(f"star4_j1_{'_'.join(map(str, alloc))}_{apex_mode}", "bent_rail_j1")
            W = tb.add_free("W")
            quads = [(tb.P, tb.Q), (tb.Q, tb.T), (tb.T, tb.S), (tb.S, tb.P)]
            for idx, ((c0, c1), k) in enumerate(zip(quads, alloc)):
                if k == 1:
                    tb.add_tri(c0, c1, W)
                elif apex_mode == "W_apex":
                    _add_tri_dissect_k(tb, W, c0, c1, k, prefix=f"S{idx}")
                elif apex_mode == "corner_apex":
                    _add_tri_dissect_k(tb, c0, c1, W, k, prefix=f"S{idx}")
                else:
                    if idx % 2 == 0:
                        _add_tri_dissect_k(tb, W, c0, c1, k, prefix=f"S{idx}")
                    else:
                        _add_tri_dissect_k(tb, c0, c1, W, k, prefix=f"S{idx}")
            yield tb.build()


def build_wave1_specs() -> List[TopologySpec]:
    """Assemble all Wave 1 TopologySpecs (deduplicated by name)."""
    generators = [
        gen_tilted_7plus2,
        gen_corner_cut_7plus2,
        gen_two_cap_7step,
        gen_three_and_four_cap,
        gen_tilted_6plus3_and_5plus4,
        gen_tsplit_3quads,
        gen_cyclic_pinwheels,
        gen_bent_rail_j1,
    ]
    specs: List[TopologySpec] = []
    seen = set()
    for g in generators:
        for sp in g():
            assert sp.n_triangles == 9, f"{sp.name} has {sp.n_triangles} triangles!"
            assert sp.n_params == 7, f"{sp.name} has {sp.n_params} params (expected 7)!"
            if sp.name not in seen:
                seen.add(sp.name)
                specs.append(sp)
    return specs


if __name__ == "__main__":
    specs = build_wave1_specs()
    from collections import Counter

    counts = Counter(s.family for s in specs)
    print(f"Total Wave 1 topologies: {len(specs)}")
    for fam, cnt in sorted(counts.items()):
        print(f"  {fam:22s}: {cnt}")
    print(f"Cyclic topologies: {sum(1 for s in specs if s.is_cyclic)}")
