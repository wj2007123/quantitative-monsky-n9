"""One-command end-to-end verification of ALL mathematical proofs & certificates.

Runs 5 independent verification stages (zero floating-point trust):
  [1/5] Adversarial zero-cheating verifier unit tests (9/9 cheat-detection checks)
  [2/5] Exact algebraic reproduction of arXiv:2609.22693 baselines (n=5, n=7, n=9 r_9)
  [3/5] Zero-dependency Python stdlib exact rational verification of the new 7.26e-6 record
  [4/5] 100% pure-algebra Q(r_*) degree-15 certification (resultant + linear GCD + exact SAT)
  [5/5] 100% exact rational interval proof of the Fixed-Topology Minimax & Rigidity Theorem
"""

from __future__ import annotations

import os
import subprocess
import sys
import time


def main() -> None:
    root = os.path.dirname(os.path.abspath(__file__))
    stages = [
        ("1/5 Adversarial Verifier Tests", [sys.executable, os.path.join(root, "tests", "test_verifier.py")]),
        ("2/5 Baseline Reproduction (n=5,7,9)", [sys.executable, os.path.join(root, "src", "baseline_n9.py")]),
        ("3/5 Standalone Fraction Record Verifier", [sys.executable, os.path.join(root, "verify_world_record_standalone.py")]),
        ("4/5 Pure-Algebra Q(r_*) Deg-15 Proof", [sys.executable, os.path.join(root, "src", "certify_champion.py")]),
        ("5/5 Exact Interval Fixed-Topology Minimax Proof", [sys.executable, os.path.join(root, "src", "certify_fixed_topology_minimax.py")]),
    ]

    t_all = time.perf_counter()
    print("=" * 76)
    print("QUANTITATIVE MONSKY PROBLEM (n = 9) — COMPLETE VERIFICATION SUITE")
    print("=" * 76)
    for label, cmd in stages:
        t0 = time.perf_counter()
        print(f"\n>>> Running [{label}] ...")
        proc = subprocess.run(cmd, cwd=root)
        dt = time.perf_counter() - t0
        if proc.returncode != 0:
            print(f"\n[FAILED] {label} exited with code {proc.returncode} after {dt:.2f}s")
            sys.exit(proc.returncode)
        print(f"[PASS] {label} ({dt:.2f}s)")

    print("\n" + "=" * 76)
    print(f"ALL 5 INDEPENDENT PROOF & CERTIFICATION STAGES PASSED in {time.perf_counter() - t_all:.2f}s!")
    print("=" * 76)


if __name__ == "__main__":
    main()
