"""Zero-trust Python TR-SLP polisher + EXACT rational/SymPy certifier for C++ exhaustive hits."""

from __future__ import annotations

import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from typing import Dict, List, Tuple

for _env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_env, "1")

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.audit_record import audit_json_file, independent_sympy_audit
from src.minimax import R9_BENCHMARK, _tr_slp_minimax, optimize_topology, refine_and_certify_candidate
from src.topology import NodeDef, TopologySpec
from src.verifier import verify_exact_rational, verify_float_fast


def _init_worker() -> None:
    for env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[env] = "1"


def _spec_from_hit(rec: Dict) -> TopologySpec:
    nodes = [NodeDef(nd["kind"], nd["a"], nd["b"], nd["name"]) for nd in rec["nodes"]]
    tris = [tuple(t) for t in rec["triangles"]]
    return TopologySpec(name=rec["name"], family=rec["family"], nodes=nodes, triangles=tris)


def _polish_one(rec: Dict) -> Dict:
    spec = _spec_from_hit(rec)
    u_init = np.array(rec["best_u"], dtype=np.float64)

    # First try TR-SLP directly from C++ LM warm start
    best_u = None
    best_r = 1.0
    a0 = spec.eval_signed_areas_float(u_init)
    if a0 is not None and np.min(a0) > 1e-8 and abs(float(np.sum(a0)) - 1.0) < 1e-6:
        u1, a1, r1 = _tr_slp_minimax(spec, u_init, max_iters=60, init_radius=min(0.05, max(1e-4, rec["l2_range"] * 3.0)))
        tris1 = spec.eval_triangles_float(u1)
        rep1 = verify_float_fast(tris1, expected_n=9, tol=1e-10)
        if rep1.valid:
            best_u = u1
            best_r = r1

    # Also run fresh multi-start optimize_topology if needed or if warm start looked great
    if best_u is None or best_r < 3e-4:
        opt = optimize_topology(spec, n_starts=12, slp_top_k=4, slp_threshold=0.05, seed=777, verify_best=True)
        if opt.valid_float and opt.area_range < best_r:
            best_r = opt.area_range
            best_u = opt.best_u

    out = dict(rec)
    out["valid_float"] = best_u is not None
    out["minimax_range"] = best_r
    out["polished_u"] = best_u.tolist() if best_u is not None else None
    return out


def polish_file(jsonl_path: str, top_cert: int = 12, max_rows: int = 1500) -> List[Dict]:
    recs: List[Dict] = []
    with open(jsonl_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                recs.append(json.loads(line))
    recs.sort(key=lambda r: r["l2_range"])
    recs = recs[:max_rows]

    print(f"=== POLISHING {len(recs)} C++ HITS from {os.path.basename(jsonl_path)} ===")
    t0 = time.perf_counter()
    max_workers = min(14, max(1, (os.cpu_count() or 4) - 4))
    polished: List[Dict] = []
    with ProcessPoolExecutor(max_workers=max_workers, initializer=_init_worker) as pool:
        futs = [pool.submit(_polish_one, r) for r in recs]
        for fut in as_completed(futs):
            polished.append(fut.result())

    valid = sorted((r for r in polished if r["valid_float"]), key=lambda r: r["minimax_range"])
    invalid = len(polished) - len(valid)
    print(f"Done in {time.perf_counter()-t0:.1f}s | ZERO-TRUST VALID: {len(valid)} | REJECTED (folded/invalid): {invalid}")

    print("\nTop 25 ZERO-TRUST VALID Minimax Results:")
    for rk, r in enumerate(valid[:25], 1):
        tag = " *** BEATS r_9 ***" if r["minimax_range"] < R9_BENCHMARK - 1e-10 else ""
        if r["minimax_range"] < 0.000105076702:
            tag = " *** NEW ALL-TIME RECORD ***"
        print(
            f"  #{rk:2d}  R = {r['minimax_range']:.15f}  "
            f"(L2={r['l2_range']:.10f})  [N={r['n_nodes']} B={r['B']} t={r['t']} j={r['j']} cyc={r['is_cyclic']}]  {r['name']}{tag}"
        )

    # Deduplicate by distinct minimax_range and certify top sub-r_9 records!
    out_dir = os.path.dirname(jsonl_path)
    seen_r: List[float] = []
    cert_list: List[Dict] = []
    for r in valid:
        if r["minimax_range"] >= R9_BENCHMARK:
            break
        if any(abs(r["minimax_range"] - prev) < 1e-11 for prev in seen_r):
            continue
        seen_r.append(r["minimax_range"])
        cert_list.append(r)
        if len(cert_list) >= top_cert:
            break

    if cert_list:
        print(f"\n=== ZERO-CHEATING EXACT RATIONAL + SYMPY CERTIFICATION ({len(cert_list)} distinct sub-r_9 values) ===")
        for r in cert_list:
            spec = _spec_from_hit(r)
            u_arr = np.array(r["polished_u"], dtype=np.float64)
            cert = refine_and_certify_candidate(spec, u_arr, dps=80, rational_digits=28)
            rep_rat = cert["rep_rat"]
            u_frac = [Fraction(s) for s in cert["u_fraction"]]
            sp_ok = False
            if rep_rat.valid and rep_rat.certified:
                sp_res = independent_sympy_audit(spec.eval_triangles_fraction(u_frac))
                sp_ok = sp_res["all_pass"]
            print(
                f"  {spec.name}: rat_valid={rep_rat.valid} cert={rep_rat.certified} "
                f"sympy_ok={sp_ok} beats_r9={rep_rat.beats_r9} "
                f"R={rep_rat.area_range_str} (2lvl={cert['mp_two_level_polished']})"
            )
            if rep_rat.valid and rep_rat.certified and sp_ok and rep_rat.beats_r9:
                rec_path = os.path.join(out_dir, f"WORLD_RECORD_CERTIFIED_{spec.name}.json")
                with open(rec_path, "w", encoding="utf-8") as fh:
                    json.dump(
                        {
                            "name": spec.name,
                            "family": spec.family,
                            "N": r["n_nodes"],
                            "B": r["B"],
                            "t": r["t"],
                            "j": r["j"],
                            "is_cyclic": r["is_cyclic"],
                            "certified_exact_rational": True,
                            "sympy_independent_audit": True,
                            "beats_r9_certified": True,
                            "area_range_35dps": rep_rat.area_range_str,
                            "r9_benchmark": f"{R9_BENCHMARK:.18f}",
                            "mp_two_level_polished": cert["mp_two_level_polished"],
                            "two_level_pattern": cert["two_level_pattern"],
                            "u_hp_45dps": cert["u_hp_45dps"],
                            "u_fraction": cert["u_fraction"],
                            "nodes": r["nodes"],
                            "triangles": r["triangles"],
                        },
                        fh,
                        indent=2,
                    )
                print(f"  >>> SAVED 100% CERTIFIED WORLD RECORD -> {rec_path}")

    return valid


if __name__ == "__main__":
    for p in sys.argv[1:]:
        polish_file(p)
