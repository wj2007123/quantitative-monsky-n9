"""Parallel checkpointed Wave 1 search runner with automatic exact certification."""

from __future__ import annotations

import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Set, Tuple

# Prevent BLAS thread oversubscription before importing numpy/scipy
for _env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_env, "1")

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.minimax import R9_BENCHMARK, optimize_topology, refine_and_certify_candidate
from src.topology import TopologySpec
from src.wave1_families import build_wave1_specs


def _init_worker() -> None:
    for env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[env] = "1"


def _eval_batch(args: Tuple[List[TopologySpec], int, int, int]) -> List[Dict]:
    specs, n_starts, slp_top_k, base_seed = args
    results: List[Dict] = []
    for idx, spec in enumerate(specs):
        opt = optimize_topology(
            spec,
            n_starts=n_starts,
            slp_top_k=slp_top_k,
            slp_threshold=0.04,
            seed=base_seed + idx * 17,
            verify_best=True,
        )
        # If close to record (or top contender < 2e-4), give it extra starts + deep SLP!
        if opt.valid_float and opt.area_range < 2.2e-4:
            opt2 = optimize_topology(
                spec,
                n_starts=max(24, n_starts * 3),
                slp_top_k=6,
                slp_threshold=0.08,
                seed=base_seed + idx * 17 + 99991,
                verify_best=True,
            )
            if opt2.valid_float and opt2.area_range < opt.area_range:
                opt = opt2

        rec = {
            "name": spec.name,
            "family": spec.family,
            "n_nodes": spec.n_nodes,
            "n_params": spec.n_params,
            "is_cyclic": spec.is_cyclic,
            "valid_float": opt.valid_float,
            "area_range": opt.area_range,
            "min_area": opt.min_area,
            "max_area": opt.max_area,
            "best_u": opt.best_u.tolist() if opt.best_u is not None else None,
            "areas": opt.areas.tolist() if opt.areas is not None else None,
            "n_valid_starts": opt.n_valid_starts,
            "elapsed_sec": opt.elapsed_sec,
        }
        results.append(rec)
    return results


def _load_checkpoint(path: str) -> Dict[str, Dict]:
    done: Dict[str, Dict] = {}
    if not os.path.exists(path):
        return done
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
                done[rec["name"]] = rec
            except Exception:
                continue
    return done


def main() -> None:
    max_workers = min(14, max(1, (os.cpu_count() or 4) - 4))
    out_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "results"))
    os.makedirs(out_dir, exist_ok=True)
    ckpt_path = os.path.join(out_dir, "wave1_checkpoint.jsonl")

    specs = build_wave1_specs()
    spec_by_name = {s.name: s for s in specs}
    done = _load_checkpoint(ckpt_path)
    todo = [s for s in specs if s.name not in done]

    print(f"=== WAVE 1 TARGETED SEARCH ===")
    print(f"Total topologies: {len(specs)} | Already checkpointed: {len(done)} | Remaining: {len(todo)}")
    print(f"Workers: {max_workers} / {os.cpu_count()} logical CPUs | Benchmark r_9 = {R9_BENCHMARK:.15f}")
    sys.stdout.flush()

    t_start = time.perf_counter()
    if todo:
        batch_size = 24
        batches = [
            (todo[i : i + batch_size], 8, 2, 10000 + i * 31)
            for i in range(0, len(todo), batch_size)
        ]
        completed = 0
        best_so_far = min(
            (r["area_range"] for r in done.values() if r["valid_float"]),
            default=1.0,
        )
        best_name = ""

        with open(ckpt_path, "a", encoding="utf-8") as ckpt_fh:
            with ProcessPoolExecutor(max_workers=max_workers, initializer=_init_worker) as pool:
                futs = [pool.submit(_eval_batch, b) for b in batches]
                for fut in as_completed(futs):
                    batch_res = fut.result()
                    for rec in batch_res:
                        done[rec["name"]] = rec
                        ckpt_fh.write(json.dumps(rec) + "\n")
                        completed += 1
                        if rec["valid_float"] and rec["area_range"] < best_so_far:
                            best_so_far = rec["area_range"]
                            best_name = rec["name"]
                    ckpt_fh.flush()
                    if completed % 240 == 0 or completed == len(todo):
                        elapsed = time.perf_counter() - t_start
                        rate = completed / max(elapsed, 1e-6)
                        print(
                            f"  [{completed:4d}/{len(todo)}] {rate:5.1f} topo/s | "
                            f"best={best_so_far:.12f} ({best_name})"
                        )
                        sys.stdout.flush()

    # Summarize leaderboard by family & overall
    valid_recs = [r for r in done.values() if r["valid_float"]]
    valid_recs.sort(key=lambda r: r["area_range"])
    invalid_cnt = len(done) - len(valid_recs)

    print(f"\n=== WAVE 1 COMPLETE in {time.perf_counter() - t_start:.1f}s ===")
    print(f"Valid: {len(valid_recs)} | Invalid/unseeded: {invalid_cnt}")
    print(f"\nTop 25 Overall (Benchmark r_9 = {R9_BENCHMARK:.15f}):")
    for rank, r in enumerate(valid_recs[:25], 1):
        tag = " *** BEATS r_9 ***" if r["area_range"] < R9_BENCHMARK - 1e-12 else ""
        print(
            f"  #{rank:2d}  R = {r['area_range']:.15f}  "
            f"[{r['family']:18s} | cyc={str(r['is_cyclic']):5s}]  {r['name']}{tag}"
        )

    # Best per family
    print("\nBest per Family:")
    fam_best: Dict[str, Dict] = {}
    for r in valid_recs:
        if r["family"] not in fam_best:
            fam_best[r["family"]] = r
    for fam, r in sorted(fam_best.items(), key=lambda kv: kv[1]["area_range"]):
        print(f"  {fam:20s}: R = {r['area_range']:.15f}  ({r['name']})")

    # Automatically certify ALL candidates within 1.05 * r_9 (and any beating r_9!)
    cert_targets = [r for r in valid_recs if r["area_range"] < R9_BENCHMARK * 1.05][:15]
    certified_records = []
    if cert_targets:
        print(f"\n=== AUTOMATIC EXACT RATIONAL CERTIFICATION ({len(cert_targets)} top candidates) ===")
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
                certified_records.append((spec.name, rep_rat.area_range_str, rec_path))
                print(f"  >>> NEW WORLD RECORD CERTIFIED & SAVED: {rec_path} <<<")

    # Save leaderboard summary JSON
    summary_path = os.path.join(out_dir, "wave1_leaderboard.json")
    with open(summary_path, "w", encoding="utf-8") as fh:
        json.dump(
            {
                "total": len(done),
                "valid": len(valid_recs),
                "benchmark_r9": R9_BENCHMARK,
                "top_50": valid_recs[:50],
                "family_best": fam_best,
                "certified_world_records": certified_records,
            },
            fh,
            indent=2,
        )
    print(f"\nSaved leaderboard -> {summary_path}")


if __name__ == "__main__":
    main()
