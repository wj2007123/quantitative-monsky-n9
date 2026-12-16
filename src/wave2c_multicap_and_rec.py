"""Wave 2C: Multi-Triangle Cap Zig-Zags (c=2/9, 3/9, 4/9) + Recursive Pentagon/Tilted/Bent Hybrids!

Key mathematical insight:
  Li's arXiv:2609.22693 excluded ONLY a single-triangle cap (c ~ 1/9, C ~ 9/4) + 8-step zig-zag.
  When the cap triangle (S, R, T) is ITSELF subdivided into m in {2, 3, 4} triangles (c ~ m/9),
  the rail convergence apex drops to C ~ 9/(4m) in {9/8, 3/4, 9/16}, producing completely new
  arithmetic closure products!
  And combining multi-triangle caps with:
    - straight 7/6/5-step zig-zags (both rail axes!)
    - tilted-strip 7+2 (where the cap SFR has 2 or 3 triangles!)
    - bent-rail j=1 (where top cap SWT or right cap WQT has 2/3/4 triangles!)
    - opposite two-cap where one cap is split into 2 triangles + 6-step zig-zag!
    - corner-cut pentagon split into TWO quads (instead of cap+quad)!
    - tilted 7+2 with the 3 non-zigzag n=7 topologies (internal T-recutting & cyclic variants)!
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


def _all_zz(m: int) -> List[Tuple[int, ...]]:
    return [b for b in itertools.product((-1, +1), repeat=m) if -1 in b and +1 in b]


def _tag(s: Sequence[int]) -> str:
    return "".join("m" if x == -1 else "p" for x in s)


def _split_tri_m(tb: TopologyBuilder, a: int, b: int, c: int, m: int, prefix: str) -> None:
    """Split triangle (a, b, c) into m triangles using m-1 parameters on edge (b, c) (area-invariant fan)."""
    if m == 1:
        tb.add_tri(a, b, c)
    else:
        tb.add_tri_fan(a, b, c, m, prefix=prefix)


def gen_multicap_zigzags() -> Iterator[TopologySpec]:
    """Family 1: m-triangle cap (S, R, T) [m=2,3,4] + (9-m)-step zig-zag in quad (P, Q, R, S)!"""
    # Note: Splitting (S, R, T) into m triangles gives ANY m positive areas summing to c!
    # The closure equation of the remaining quad (P, Q, R, S) depends ONLY on total cap area c = sum(cap_i),
    # so a fan from S on RT achieves ALL possible cap area partitions!
    # We test BOTH rail axes of (P, Q, R, S): (P->Q, S->R) AND (Q->R, P->S)!
    for m_cap in (2, 3, 4):
        k_zz = 9 - m_cap
        for axis in ("PQ_SR", "QR_PS"):
            for s in _all_zz(k_zz):
                tb = TopologyBuilder(f"mcap{m_cap}_{axis}_{_tag(s)}", "multicap_zigzag")
                R = tb.add_aff(tb.Q, tb.T, "R")
                _split_tri_m(tb, tb.S, R, tb.T, m_cap, prefix="C")
                if axis == "PQ_SR":
                    tb.add_quad_zigzag(tb.P, tb.Q, tb.S, R, s, prefix="Z")
                else:
                    tb.add_quad_zigzag(tb.Q, R, tb.P, tb.S, s, prefix="Z")
                yield tb.build()

    # Also test m-triangle cap inside a TILTED STRIP (right strip = 2 tris, top cap SFR = m tris,
    # left quad PERS = (7-m)-step zig-zag) for m = 2, 3!
    # Check DoF: E(1) + F(1) + R(1) + (m-1) + (7-m-2) = 3 + 4 = 7!
    for m_cap in (2, 3):
        k_zz = 7 - m_cap
        for axis in ("PE_SR", "ER_PS"):
            for s in _all_zz(k_zz):
                tb = TopologyBuilder(f"tilted_mcap{m_cap}_{axis}_{_tag(s)}", "tilted_multicap")
                E = tb.add_aff(tb.P, tb.Q, "E")
                F = tb.add_aff(tb.S, tb.T, "F")
                R = tb.add_aff(E, F, "R")
                tb.add_tri(E, tb.Q, tb.T)
                tb.add_tri(E, tb.T, F)
                _split_tri_m(tb, tb.S, R, F, m_cap, prefix="C")
                if axis == "PE_SR":
                    tb.add_quad_zigzag(tb.P, E, tb.S, R, s, prefix="Z")
                else:
                    tb.add_quad_zigzag(E, R, tb.P, tb.S, s, prefix="Z")
                yield tb.build()

    # Also test tilted-strip where RIGHT strip EQTF has 2 tris (via T-node on EF? No, diagonal)
    # AND left cap is on LEFT WALL (L0, F, S) split into m=2,3 tris + (7-m)-step zig-zag!
    for m_cap in (2, 3):
        k_zz = 7 - m_cap
        for s in _all_zz(k_zz):
            tb = TopologyBuilder(f"tilted_lw_mcap{m_cap}_{_tag(s)}", "tilted_multicap")
            E = tb.add_aff(tb.P, tb.Q, "E")
            F = tb.add_aff(tb.S, tb.T, "F")
            L0 = tb.add_aff(tb.P, tb.S, "L0")
            tb.add_tri(E, tb.Q, tb.T)
            tb.add_tri(E, tb.T, F)
            _split_tri_m(tb, tb.S, L0, F, m_cap, prefix="C")
            tb.add_quad_zigzag(tb.P, E, L0, F, s, prefix="Z")
            yield tb.build()


def gen_split_twocap_zigzags() -> Iterator[TopologySpec]:
    """Family 2: Two-cap where cap1 has m1 tris, cap2 has m2 tris (m1+m2 in {3,4}), remaining quad has 9-m1-m2 zig-zag!"""
    splits = [(2, 1), (3, 1), (2, 2)]
    for m1, m2 in splits:
        k_zz = 9 - m1 - m2
        zz_list = _all_zz(k_zz)

        # 2A: Opposite-corner two-cap: Cap1=(S, R1, T) [m1], Cap2=(P, Q, R2) [m2], quad (R2, Q, R1, S) [k_zz]
        for axis in ("R2Q_SR1", "QR1_R2S"):
            for s in zz_list:
                tb = TopologyBuilder(f"twocap_opp_m{m1}_{m2}_{axis}_{_tag(s)}", "split_twocap")
                R1 = tb.add_aff(tb.Q, tb.T, "R1")
                R2 = tb.add_aff(tb.P, tb.S, "R2")
                _split_tri_m(tb, tb.S, R1, tb.T, m1, "C1")
                _split_tri_m(tb, tb.P, tb.Q, R2, m2, "C2")
                if axis == "R2Q_SR1":
                    tb.add_quad_zigzag(R2, tb.Q, tb.S, R1, s, prefix="Z")
                else:
                    tb.add_quad_zigzag(tb.Q, R1, R2, tb.S, s, prefix="Z")
                yield tb.build()

        # 2B: Adjacent-side shared-node two-cap: Cap1=(P, B, S) [m1], Cap2=(B, Q, R1) [m2], quad (B, R1, T, S) [k_zz]
        for (a1, a2) in ((m1, m2), (m2, m1)) if m1 != m2 else ((m1, m2),):
            for axis in ("BR_ST", "RT_BS"):
                for s in zz_list:
                    tb = TopologyBuilder(f"twocap_adj_m{a1}_{a2}_{axis}_{_tag(s)}", "split_twocap")
                    B = tb.add_aff(tb.P, tb.Q, "B")
                    R1 = tb.add_aff(tb.Q, tb.T, "R1")
                    _split_tri_m(tb, tb.P, B, tb.S, a1, "C1")
                    _split_tri_m(tb, B, tb.Q, R1, a2, "C2")
                    if axis == "BR_ST":
                        tb.add_quad_zigzag(B, R1, tb.S, tb.T, s, prefix="Z")
                    else:
                        tb.add_quad_zigzag(R1, tb.T, B, tb.S, s, prefix="Z")
                    yield tb.build()

        # 2C: Opposite-side slanted-rail two-cap: Cap1=(P,B,S)[m1], Cap2=(Q,T,F)[m2], quad (Q,F,S,B) [k_zz]
        for s in zz_list:
            tb = TopologyBuilder(f"twocap_sl_m{m1}_{m2}_{_tag(s)}", "split_twocap")
            B = tb.add_aff(tb.P, tb.Q, "B")
            F = tb.add_aff(tb.S, tb.T, "F")
            _split_tri_m(tb, tb.P, B, tb.S, m1, "C1")
            _split_tri_m(tb, tb.Q, tb.T, F, m2, "C2")
            tb.add_quad_zigzag(tb.Q, F, B, tb.S, s, prefix="Z")
            yield tb.build()


def gen_bent_w_multicap() -> Iterator[TopologySpec]:
    """Family 3: Generalized W-sector (j=1) with larger caps c1+c2 in {4,5} & W-connected-to-boundary!"""
    # 3A: W(free) connected to S, T, Q: top (S,W,T) [c1], right (W,Q,T) [c2], quad (P,Q,W,S) [k]
    # Test (c1, c2, k) = (1, 4, 4), (2, 3, 4), (1, 3, 5) [already had some], (3, 1, 5), (2, 2, 5)
    # PLUS W connected to S, T, Q AND P (all 4 corners -> 4 triangles, split into (c1, c2, c3, c4) summing to 9
    # where one of the 4 triangles has a CAP+ZIGZAG inside it!!).
    for c1, c2 in [(1, 4), (2, 3), (3, 2), (4, 1)]:
        k = 9 - c1 - c2
        for axis in ("PQ_SW", "QW_PS"):
            for s in _all_zz(k):
                tb = TopologyBuilder(f"wsec_m_{c1}_{c2}_{axis}_{_tag(s)}", "w_sector_ext")
                W = tb.add_free("W")
                _split_tri_m(tb, tb.S, W, tb.T, c1, "C1")
                _split_tri_m(tb, W, tb.Q, tb.T, c2, "C2")
                if axis == "PQ_SW":
                    tb.add_quad_zigzag(tb.P, tb.Q, tb.S, W, s, prefix="Z")
                else:
                    tb.add_quad_zigzag(tb.Q, W, tb.P, tb.S, s, prefix="Z")
                yield tb.build()

    # 3B: W(free) connected to S, F(on ST), Q!
    # Wait: top-right cap (F, Q, T) [c0], top-left (S, W, F) [c1], right (W, Q, F) [c2], quad (P, Q, W, S) [k]!
    # Check DoF: W(2) + F(1) + (c0-1) + (c1-1) + (c2-1) + (k-2) = 3 + 9 - 5 = 7!
    # Notice: this DEFORMS our 0.0001050767 record by splitting off a corner triangle (F, Q, T) on the right!!
    for c0, c1, c2 in [(1, 1, 1), (1, 1, 2), (1, 2, 1), (2, 1, 1)]:
        k = 9 - c0 - c1 - c2
        for axis in ("PQ_SW", "QW_PS"):
            for s in _all_zz(k):
                tb = TopologyBuilder(f"wsec_F_{c0}_{c1}_{c2}_{axis}_{_tag(s)}", "w_sector_ext")
                W = tb.add_free("W")
                F = tb.add_aff(tb.S, tb.T, "F")
                _split_tri_m(tb, F, tb.Q, tb.T, c0, "C0")
                _split_tri_m(tb, tb.S, W, F, c1, "C1")
                _split_tri_m(tb, W, tb.Q, F, c2, "C2")
                if axis == "PQ_SW":
                    tb.add_quad_zigzag(tb.P, tb.Q, tb.S, W, s, prefix="Z")
                else:
                    tb.add_quad_zigzag(tb.Q, W, tb.P, tb.S, s, prefix="Z")
                yield tb.build()

    # 3C: W(free) with tilted strip EF! (Right strip EQTF [2 tris], left quad PEFS has free W inside!)
    # Inside PEFS: W connected to S, F, E -> top (S, W, F) [c1], right (W, E, F) [c2], quad (P, E, W, S) [k]!
    # Check DoF: E(1) + F(1) + W(2) + (c1-1) + (c2-1) + (k-2) = 4 + 7 - 4 = 7!
    # WHOA!! THIS IS LITERALLY THE TILTED-STRIP EXTENSION OF A j=1 7-TRIANGLE DISSECTION!!
    for c1, c2 in [(1, 1), (1, 2), (2, 1)]:
        k = 7 - c1 - c2
        for axis in ("PE_SW", "EW_PS"):
            for s in _all_zz(k):
                tb = TopologyBuilder(f"tilted_wsec_{c1}_{c2}_{axis}_{_tag(s)}", "tilted_w_j1")
                E = tb.add_aff(tb.P, tb.Q, "E")
                F = tb.add_aff(tb.S, tb.T, "F")
                W = tb.add_free("W")
                tb.add_tri(E, tb.Q, tb.T)
                tb.add_tri(E, tb.T, F)
                _split_tri_m(tb, tb.S, W, F, c1, "C1")
                _split_tri_m(tb, W, E, F, c2, "C2")
                if axis == "PE_SW":
                    tb.add_quad_zigzag(tb.P, E, tb.S, W, s, prefix="Z")
                else:
                    tb.add_quad_zigzag(E, W, tb.P, tb.S, s, prefix="Z")
                yield tb.build()


def gen_pentagon_two_quad_cuts() -> Iterator[TopologySpec]:
    """Family 4: Corner-cut triangle EQF [c0 tris] + Pentagon PEFTS split into TWO quads by a chord!"""
    # Corner Q cut off by E(PQ) -- F(QT), split into c0 in {1, 2, 3} triangles.
    # Remaining pentagon (P, E, F, T, S) split by chord from:
    #   Option A: S to M(on EF) -> quad1 (P, E, M, S) [k1] + quad2 (M, F, T, S) [wait: (S,M,F,T) is a quad!]
    #     Check DoF: E(1)+F(1)+M(1)+(c0-1)+(k1-2)+(k2-2) = 3 + 9 - 5 = 7!
    #   Option B: T to B(on PE) -> quad1 (P, B, T, S) [k1] + quad2 (B, E, F, T) [k2]!
    #     Check DoF: E(1)+F(1)+B(1)+(c0-1)+(k1-2)+(k2-2) = 7!
    #   Option C: P to G(on FT)? No, F is on QT, so T is a corner. Chord from E to U(on ST) ->
    #     quad1 (P, E, U, S) [k1] + quad2 (E, F, T, U) [k2]!
    #     Check DoF: E(1)+F(1)+U(1)+(c0-1)+(k1-2)+(k2-2) = 7!
    zz_bank = {
        2: [(-1, +1), (+1, -1)],
        3: _all_zz(3),
        4: _all_zz(4),
        5: _all_zz(5),
        6: _all_zz(6),
    }
    allocs = [
        (1, 6, 2), (1, 2, 6), (1, 5, 3), (1, 3, 5), (1, 4, 4),
        (2, 5, 2), (2, 2, 5), (2, 4, 3), (2, 3, 4),
    ]
    for opt in ("S_to_EF", "E_to_ST"):
        for c0, k1, k2 in allocs:
            s1_list = zz_bank[k1]
            s2_list = zz_bank[k2]
            # Avoid explosion on (4,4)/(5,3)/(6,2) while keeping full coverage on the big quad
            if len(s1_list) * len(s2_list) > 130:
                if len(s1_list) >= len(s2_list):
                    s2_list = s2_list[:4]
                else:
                    s1_list = s1_list[:4]
            for s1 in s1_list:
                for s2 in s2_list:
                    tb = TopologyBuilder(
                        f"pent2q_{opt}_c{c0}_{k1}_{k2}_{_tag(s1)}_{_tag(s2)}",
                        "pentagon_2quad",
                    )
                    E = tb.add_aff(tb.P, tb.Q, "E")
                    F = tb.add_aff(tb.Q, tb.T, "F")
                    _split_tri_m(tb, tb.Q, F, E, c0, "C0")
                    if opt == "S_to_EF":
                        M = tb.add_aff(E, F, "M")
                        # quad1 = (P, E, M, S) CCW, quad2 = (M, F, T, S) CCW
                        tb.add_quad_zigzag(tb.P, E, tb.S, M, s1, prefix="Q1")
                        tb.add_quad_zigzag(M, F, tb.S, tb.T, s2, prefix="Q2")
                    else:
                        U = tb.add_aff(tb.S, tb.T, "U")
                        # quad1 = (P, E, U, S) CCW, quad2 = (E, F, T, U) CCW
                        tb.add_quad_zigzag(tb.P, E, tb.S, U, s1, prefix="Q1")
                        tb.add_quad_zigzag(E, F, U, tb.T, s2, prefix="Q2")
                    yield tb.build()


def build_wave2c_specs() -> List[TopologySpec]:
    gens = [
        gen_multicap_zigzags,
        gen_split_twocap_zigzags,
        gen_bent_w_multicap,
        gen_pentagon_two_quad_cuts,
    ]
    specs: List[TopologySpec] = []
    seen = set()
    for g in gens:
        for sp in g():
            assert sp.n_triangles == 9, f"{sp.name}: {sp.n_triangles}"
            assert sp.n_params == 7, f"{sp.name}: {sp.n_params}"
            if sp.name not in seen:
                seen.add(sp.name)
                specs.append(sp)
    return specs


def _init_worker() -> None:
    for env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[env] = "1"


def _eval_batch(args: Tuple[List[TopologySpec], int, int, int]) -> List[Dict]:
    specs, n_starts, slp_top_k, base_seed = args
    out = []
    for idx, spec in enumerate(specs):
        opt = optimize_topology(
            spec, n_starts=n_starts, slp_top_k=slp_top_k, slp_threshold=0.05, seed=base_seed + idx * 13, verify_best=True
        )
        if opt.valid_float and opt.area_range < 2.0e-4:
            opt2 = optimize_topology(
                spec, n_starts=24, slp_top_k=6, slp_threshold=0.08, seed=base_seed + idx * 13 + 33333, verify_best=True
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
            }
        )
    return out


def main() -> None:
    max_workers = min(14, max(1, (os.cpu_count() or 4) - 4))
    out_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "results"))
    os.makedirs(out_dir, exist_ok=True)
    ckpt_path = os.path.join(out_dir, "wave2c_checkpoint.jsonl")

    specs = build_wave2c_specs()
    spec_by_name = {s.name: s for s in specs}
    done: Dict[str, Dict] = {}
    if os.path.exists(ckpt_path):
        with open(ckpt_path, "r", encoding="utf-8") as fh:
            for line in fh:
                if line.strip():
                    rec = json.loads(line)
                    done[rec["name"]] = rec
    todo = [s for s in specs if s.name not in done]

    print(f"=== WAVE 2C MULTI-CAP + PENTAGON-2QUAD + TILTED-j1 SEARCH ===")
    print(f"Total: {len(specs)} | Checkpointed: {len(done)} | Remaining: {len(todo)} | Workers: {max_workers}")
    sys.stdout.flush()

    t0 = time.perf_counter()
    if todo:
        batch_size = 24
        batches = [(todo[i : i + batch_size], 8, 2, 90000 + i * 41) for i in range(0, len(todo), batch_size)]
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
                    if completed % 480 == 0 or completed == len(todo):
                        el = time.perf_counter() - t0
                        print(f"  [{completed:4d}/{len(todo)}] {completed/max(el,1e-6):5.1f} topo/s | best={best_r:.12f} ({best_nm})")
                        sys.stdout.flush()

    valid_recs = sorted((r for r in done.values() if r["valid_float"]), key=lambda r: r["area_range"])
    print(f"\n=== WAVE 2C COMPLETE in {time.perf_counter() - t0:.1f}s (valid={len(valid_recs)}/{len(done)}) ===")
    print("Top 30 Overall:")
    for rk, r in enumerate(valid_recs[:30], 1):
        tag = ""
        if r["area_range"] < 0.000105076702:
            tag = " *** NEW ALL-TIME RECORD ***"
        elif r["area_range"] < R9_BENCHMARK - 1e-10:
            tag = " ** BEATS r_9 **"
        print(f"  #{rk:2d}  R = {r['area_range']:.15f}  [{r['family']:16s} | N={r['n_nodes']}]  {r['name']}{tag}")

    print("\nBest per Family:")
    fam_best: Dict[str, Dict] = {}
    for r in valid_recs:
        if r["family"] not in fam_best:
            fam_best[r["family"]] = r
    for fam, r in sorted(fam_best.items(), key=lambda kv: kv[1]["area_range"]):
        print(f"  {fam:18s}: R = {r['area_range']:.15f}  ({r['name']})")

    # Automatically certify ALL distinct sub-r_9 values!
    seen_r = []
    cert_targets = []
    for r in valid_recs:
        if r["area_range"] >= R9_BENCHMARK:
            break
        if any(abs(r["area_range"] - prev) < 1e-11 for prev in seen_r):
            continue
        seen_r.append(r["area_range"])
        cert_targets.append(r)
        if len(cert_targets) >= 20:
            break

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
                f"beats_r9={rep_rat.beats_r9} R={rep_rat.area_range_str} (2lvl={cert['mp_two_level_polished']})"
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
                print(f"  >>> SAVED CERTIFIED RECORD -> {rec_path}")


if __name__ == "__main__":
    main()
