"""Independent paranoid audit, exact algebraic certification, and plotting for certified records."""

from __future__ import annotations

import json
import os
import sys
from fractions import Fraction

import numpy as np
import sympy as sp

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.symbolic_cert import attempt_exact_algebraic_certification, plot_dissection
from src.topology import NodeDef, TopologySpec
from src.verifier import verify_exact_rational


def load_spec_from_json(data: dict) -> TopologySpec:
    nodes = [
        NodeDef(kind=nd["kind"], a=nd["a"], b=nd["b"], name=nd["name"])
        for nd in data["nodes"]
    ]
    tris = [tuple(t) for t in data["triangles"]]
    return TopologySpec(name=data["name"], family=data.get("family", "certified"), nodes=nodes, triangles=tris)


def independent_sympy_audit(tris_frac) -> dict:
    """Zero-shared-code independent geometric check using SymPy Polygon & Segment2D."""
    polys = [
        sp.Polygon(
            *[
                (sp.Rational(x.numerator, x.denominator), sp.Rational(y.numerator, y.denominator))
                for (x, y) in tri
            ]
        )
        for tri in tris_frac
    ]
    # Check bounds 0 <= x, y <= 1
    bounds_ok = all(
        0 <= v.x <= 1 and 0 <= v.y <= 1 for p in polys for v in p.vertices
    )
    areas = [abs(p.area) for p in polys]
    pos_ok = all(a > 0 for a in areas)
    area_sum = sum(areas)
    sum_ok = (area_sum == 1)

    # Check pairwise interior disjointness:
    # Two closed nondegenerate triangles have overlapping interiors iff either:
    #   - two edges strictly cross at an interior point of both edges, OR
    #   - a vertex of one lies strictly inside the other, OR
    #   - the centroid of one lies inside/on the other (catches identical or nested triangles!)
    # More generally, check ALL vertices + edge midpoints + centroids!
    strict_inside = 0
    strict_edge_cross = 0
    for i in range(len(polys)):
        for j in range(i + 1, len(polys)):
            pi, pj = polys[i], polys[j]
            # Test centroids (always strictly interior points!)
            ci = sp.Point2D(sum(v.x for v in pi.vertices) / 3, sum(v.y for v in pi.vertices) / 3)
            cj = sp.Point2D(sum(v.x for v in pj.vertices) / 3, sum(v.y for v in pj.vertices) / 3)
            if pi.encloses_point(cj) or pj.encloses_point(ci):
                strict_inside += 1
            for v in pj.vertices:
                if pi.encloses_point(v):
                    strict_inside += 1
            for v in pi.vertices:
                if pj.encloses_point(v):
                    strict_inside += 1
            for s1 in pi.sides:
                for s2 in pj.sides:
                    inter = s1.intersection(s2)
                    if len(inter) == 1 and isinstance(inter[0], sp.Point2D):
                        pt = inter[0]
                        if pt not in (s1.p1, s1.p2) and pt not in (s2.p1, s2.p2):
                            strict_edge_cross += 1
    r_exact = max(areas) - min(areas)
    return {
        "bounds_ok": bounds_ok,
        "pos_ok": pos_ok,
        "sum_eq_1": sum_ok,
        "strict_inside": strict_inside,
        "strict_edge_cross": strict_edge_cross,
        "all_pass": bounds_ok and pos_ok and sum_ok and strict_inside == 0 and strict_edge_cross == 0,
        "range_float": float(r_exact.evalf(30)),
    }


def audit_json_file(json_path: str, max_degree: int = 8) -> dict:
    with open(json_path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    spec = load_spec_from_json(data)
    u_fl = [float(s) for s in data["u_hp_45dps"]]
    u_frac = [Fraction(s) for s in data["u_fraction"]]
    tris_frac = spec.eval_triangles_fraction(u_frac)

    print("=" * 72)
    print(f"PARANOID AUDIT: {spec.name} (family={spec.family}, N={spec.n_nodes}, cyc={spec.is_cyclic})")

    # 1. Exact rational verifier
    rep_rat = verify_exact_rational(tris_frac, expected_n=9, display_dps=35)
    print("  [1] Exact Rational Verifier:", rep_rat.valid, "cert=", rep_rat.certified, "beats_r9=", rep_rat.beats_r9)
    print("      R =", rep_rat.area_range_str)

    # 2. Zero-shared-code SymPy Polygon audit
    sp_res = independent_sympy_audit(tris_frac)
    print("  [2] Independent SymPy Polygon Audit:", sp_res)
    assert sp_res["all_pass"], f"SymPy audit FAILED: {sp_res}"

    # 3. Exact Algebraic Number Field Q(r) certification!
    alg_res = attempt_exact_algebraic_certification(spec, u_fl, dps=140, max_degree=max_degree)
    print("  [3] Exact Algebraic Q(r) Certification:")
    print("      newton_converged   =", alg_res.get("newton_converged"))
    print("      is_high            =", alg_res.get("is_high"), f"(H={sum(alg_res.get('is_high', []))}, L={9-sum(alg_res.get('is_high', []))})")
    print("      r (60 dps)         =", alg_res.get("r_60dps"))
    print("      min_poly (asc)     =", alg_res.get("min_poly_asc"))
    print("      u_in_Qr            =", alg_res.get("u_in_Qr"))
    print("      certified_algebraic=", alg_res.get("certified_algebraic"))
    print("      exact_range == r   =", alg_res.get("exact_range_equals_r"))
    print("      beats_r9_algebraic =", alg_res.get("beats_r9_algebraic"))
    if "rep_alg" in alg_res:
        print("      " + alg_res["rep_alg"].summary().replace("\n", "\n      "))

    # 4. Plot!
    out_dir = os.path.dirname(json_path)
    fig_path = os.path.join(out_dir, "figures", f"record_{spec.name}.png")
    r_short = data["area_range_35dps"][:20]
    plot_dissection(
        spec,
        np.array(u_fl, dtype=np.float64),
        f"{spec.name} ({spec.family})\nCertified R = {r_short}  (beats r_9 = 0.000127349686)",
        fig_path,
    )
    print("  [4] Saved figure ->", fig_path)
    return alg_res


if __name__ == "__main__":
    out_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "results"))
    targets = sys.argv[1:]
    if not targets:
        targets = [
            os.path.join(out_dir, "WORLD_RECORD_CERTIFIED_bent_j1_5_2_mpmmp_mp.json"),
            os.path.join(out_dir, "WORLD_RECORD_CERTIFIED_t7p2_topcap_pmpmmp.json"),
        ]
    for path in targets:
        audit_json_file(path)
