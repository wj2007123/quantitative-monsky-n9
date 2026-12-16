"""Wave 2B: AlphaEvolve-style General Planar Dissection Mutation Engine (Ergodic over N=8,9,10,11).

Mutates ANY valid n=9 TopologySpec + coordinates using 5 exact topology-preserving operators:
  1. edge_flip: Flip shared diagonal of any strictly convex 2-triangle quadrilateral.
  2. tri_pair_recut: Find any 2 triangles forming a larger triangle split by an exclusive
     T-node/boundary node M on one side, and move M to one of the other two sides!
  3. promote_t_to_free_plus_merge: Split the triangle straddling a T-node M (promoting M
     from T-node to free interior vertex, j -> j+1) while merging another exclusive-node
     triangle pair elsewhere! Jumps N=11 -> N=10 -> N=9 -> N=8 seamlessly!
  4. demote_free_to_t_plus_split: Pick a free interior vertex W with two incident triangles
     (c, a, W) and (c, W, b) such that merging them into (c, a, b) turns W into a T-node on
     (a, b), while splitting ANY other triangle on one of its 3 edges! Jumps N=8..10 -> N+1!
  5. split_and_merge_anywhere: Merge any exclusive-node triangle pair (a,b,M)+(a,M,c) -> (a,b,c)
     and split ANY other triangle (p,q,r) along any of its 3 edges (including creating nested
     T-junctions and cyclic T-junction chains!).

Every mutated topology is canonicalized by sorted edge-incidence + parameter signature
(deduplicated) and evaluated with our multi-start L2 -> TR-SLP minimax solver.
"""

from __future__ import annotations

import copy
import hashlib
import json
import os
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Optional, Sequence, Set, Tuple

for _env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_env, "1")

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.minimax import R9_BENCHMARK, optimize_topology, refine_and_certify_candidate
from src.topology import NodeDef, TopologySpec


def _orient(p: np.ndarray, q: np.ndarray, r: np.ndarray) -> float:
    return float((q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]))


def _point_on_seg_strict(
    p: np.ndarray, a: np.ndarray, b: np.ndarray, tol: float = 1e-6
) -> bool:
    """True iff p lies strictly in the relative interior of segment a-b."""
    ab = b - a
    len2 = float(ab[0] * ab[0] + ab[1] * ab[1])
    if len2 < 1e-14:
        return False
    cross = abs(_orient(a, b, p))
    if cross > tol * np.sqrt(len2):
        return False
    t = float(np.dot(p - a, ab)) / len2
    return 1e-4 < t < 1.0 - 1e-4


def _prune_and_reindex(
    nodes: List[NodeDef], triangles: List[Tuple[int, int, int]], name: str, family: str
) -> Optional[TopologySpec]:
    """Remove unused nodes (keeping 0..3), ensure all affine references valid, reindex."""
    used: Set[int] = {0, 1, 2, 3}
    for t in triangles:
        used.update(t)
    # Transitively include affine endpoints referenced by used nodes
    changed = True
    while changed:
        changed = False
        for idx in list(used):
            nd = nodes[idx]
            if nd.kind == "aff":
                if nd.a not in used:
                    used.add(nd.a)
                    changed = True
                if nd.b not in used:
                    used.add(nd.b)
                    changed = True

    old_to_new: Dict[int, int] = {}
    new_nodes: List[NodeDef] = []
    for old_idx in sorted(used):
        old_to_new[old_idx] = len(new_nodes)
        new_nodes.append(nodes[old_idx])

    reindexed_nodes: List[NodeDef] = []
    for nd in new_nodes:
        if nd.kind == "aff":
            na, nb = old_to_new[nd.a], old_to_new[nd.b]
            if na == nb:
                return None
            reindexed_nodes.append(NodeDef("aff", a=na, b=nb, name=nd.name))
        else:
            reindexed_nodes.append(nd)

    new_tris = [(old_to_new[i], old_to_new[j], old_to_new[k]) for (i, j, k) in triangles]
    # Check no duplicate vertices in a triangle
    for i, j, k in new_tris:
        if i == j or j == k or i == k:
            return None

    try:
        spec = TopologySpec(name=name, family=family, nodes=reindexed_nodes, triangles=new_tris)
    except Exception:
        return None
    if spec.n_triangles != 9 or spec.n_params != 7:
        return None
    return spec


def _spec_fingerprint(spec: TopologySpec) -> str:
    """Fast structural signature to avoid duplicate mutated topologies."""
    # Canonicalize triangle orientations up to cyclic shift, sort triangles + node defs
    # Using Weisfeiler-Lehman-like node labels (invariant to node relabeling!)
    # Corners 0,1,2,3 have fixed labels; also check 8 D4 square symmetries!
    d4_maps = [
        {0: 0, 1: 1, 2: 2, 3: 3},
        {0: 1, 1: 2, 2: 3, 3: 0},
        {0: 2, 1: 3, 2: 0, 3: 1},
        {0: 3, 1: 0, 2: 1, 3: 2},
        {0: 1, 1: 0, 2: 3, 3: 2},  # reflect x
        {0: 3, 1: 2, 2: 1, 3: 0},  # reflect y
        {0: 0, 1: 3, 2: 2, 3: 1},  # reflect diag
        {0: 2, 1: 1, 2: 0, 3: 3},  # reflect anti-diag
    ]
    best_sig = None
    for cmap in d4_maps:
        labels = {}
        for i, nd in enumerate(spec.nodes):
            if i < 4:
                labels[i] = f"C{cmap[i]}"
            else:
                labels[i] = f"F" if nd.kind == "free" else "A"
        for _ in range(4):
            new_labels = {}
            inc = defaultdict(list)
            for a, b, c in spec.triangles:
                ta = tuple(sorted((labels[a], labels[b], labels[c])))
                inc[a].append(ta)
                inc[b].append(ta)
                inc[c].append(ta)
            for i, nd in enumerate(spec.nodes):
                if i < 4:
                    new_labels[i] = labels[i]
                elif nd.kind == "aff":
                    ep = tuple(sorted((labels[nd.a], labels[nd.b])))
                    new_labels[i] = hashlib.md5(
                        f"A|{ep}|{sorted(inc[i])}".encode()
                    ).hexdigest()[:10]
                else:
                    new_labels[i] = hashlib.md5(
                        f"F|{sorted(inc[i])}".encode()
                    ).hexdigest()[:10]
            labels = new_labels
        tri_sigs = sorted(
            tuple(sorted((labels[a], labels[b], labels[c]))) for a, b, c in spec.triangles
        )
        sig = hashlib.md5(str((spec.n_nodes, spec.is_cyclic, tri_sigs)).encode()).hexdigest()
        if best_sig is None or sig < best_sig:
            best_sig = sig
    return best_sig


def _find_mergeable_pairs(
    spec: TopologySpec, coords: np.ndarray
) -> List[Tuple[int, int, int, int, int, int]]:
    """Find triangle pairs (t1, t2) sharing (apex, M) whose union is a single triangle (apex, v1, v2)
    where M is an affine node referenced ONLY by (t1, t2) and NO other node depends on M!
    Returns list of (t1, t2, M, apex, v1, v2) with (apex, v1, v2) CCW.
    """
    # Count triangle uses and affine-dependency uses of each node
    tri_uses: Dict[int, List[int]] = defaultdict(list)
    for ti, tri in enumerate(spec.triangles):
        for v in tri:
            tri_uses[v].append(ti)

    dep_uses: Set[int] = set()
    for idx, nd in enumerate(spec.nodes):
        if nd.kind == "aff":
            dep_uses.add(nd.a)
            dep_uses.add(nd.b)

    pairs = []
    for m in range(4, spec.n_nodes):
        if spec.nodes[m].kind != "aff":
            continue
        if m in dep_uses:
            continue
        if len(tri_uses[m]) != 2:
            continue
        t1, t2 = tri_uses[m]
        tri1 = spec.triangles[t1]
        tri2 = spec.triangles[t2]
        # Must share m and one other vertex `apex`
        shared = set(tri1) & set(tri2)
        if len(shared) != 2:
            continue
        apex = (shared - {m}).pop()
        v1 = (set(tri1) - shared).pop()
        v2 = (set(tri2) - shared).pop()
        # Check M lies strictly on segment (v1, v2)!
        if _point_on_seg_strict(coords[m], coords[v1], coords[v2]):
            # Orient (apex, v1, v2) CCW
            if _orient(coords[apex], coords[v1], coords[v2]) > 1e-10:
                pairs.append((t1, t2, m, apex, v1, v2))
            elif _orient(coords[apex], coords[v2], coords[v1]) > 1e-10:
                pairs.append((t1, t2, m, apex, v2, v1))
    return pairs


def generate_mutations(
    spec: TopologySpec,
    u: np.ndarray,
    rng: np.random.Generator,
    max_children: int = 40,
    tag_prefix: str = "mut",
) -> List[TopologySpec]:
    """Generate valid, diverse mutated TopologySpecs from (spec, u)."""
    coords = spec.eval_coords_float(u)
    if coords is None:
        return []
    children: List[TopologySpec] = []
    cid = 0

    def _add_child(nodes, tris, op_tag):
        nonlocal cid
        sp = _prune_and_reindex(nodes, tris, name=f"{tag_prefix}_{op_tag}_{cid}", family=f"mut_{op_tag}")
        if sp is not None:
            cid += 1
            children.append(sp)

    # ---- Op 1: Diagonal Flip across strictly convex edge-to-edge quads ----
    # Map undirected edge -> incident triangles
    edge_tris: Dict[Tuple[int, int], List[int]] = defaultdict(list)
    for ti, (a, b, c) in enumerate(spec.triangles):
        for p, q in ((a, b), (b, c), (c, a)):
            edge_tris[(min(p, q), max(p, q))].append(ti)

    # Check if any node lies strictly on edge (p, q) -> if so, NOT a pure edge-to-edge diagonal
    for (p, q), tlist in edge_tris.items():
        if len(tlist) != 2:
            continue
        # Ensure no other node lies on (p, q)
        if any(
            v not in (p, q) and _point_on_seg_strict(coords[v], coords[p], coords[q])
            for v in range(spec.n_nodes)
        ):
            continue
        # Also ensure no affine node uses (p, q) as its support segment!
        if any(
            nd.kind == "aff" and {nd.a, nd.b} == {p, q}
            for nd in spec.nodes
        ):
            continue
        t1, t2 = tlist
        tri1, tri2 = spec.triangles[t1], spec.triangles[t2]
        w1 = (set(tri1) - {p, q}).pop()
        w2 = (set(tri2) - {p, q}).pop()
        # Check strict convexity of quad (p, w1, q, w2) or (p, w2, q, w1)
        # w1 and w2 must lie on opposite sides of p->q, AND p and q on opposite sides of w1->w2!
        o1 = _orient(coords[p], coords[q], coords[w1])
        o2 = _orient(coords[p], coords[q], coords[w2])
        o3 = _orient(coords[w1], coords[w2], coords[p])
        o4 = _orient(coords[w1], coords[w2], coords[q])
        if o1 * o2 < -1e-10 and o3 * o4 < -1e-10:
            new_tris = list(spec.triangles)
            na = (w1, w2, p) if _orient(coords[w1], coords[w2], coords[p]) > 0 else (w1, p, w2)
            nb = (w1, w2, q) if _orient(coords[w1], coords[w2], coords[q]) > 0 else (w1, q, w2)
            new_tris[t1] = na
            new_tris[t2] = nb
            _add_child(list(spec.nodes), new_tris, "flip")

    # ---- Op 2 & Op 5: Merge exclusive triangle pair + Recut OR Split any other triangle! ----
    mergeables = _find_mergeable_pairs(spec, coords)
    for t1, t2, m, apex, v1, v2 in mergeables:
        # Op 2: Recut the SAME triangle (apex, v1, v2) along one of its other two edges!
        for (na, nb, nc) in ((v1, v2, apex), (v2, apex, v1)):
            nodes2 = list(spec.nodes)
            m_new = len(nodes2)
            nodes2.append(NodeDef("aff", a=nb, b=nc, name=f"R{m_new}"))
            tris2 = [t for i, t in enumerate(spec.triangles) if i not in (t1, t2)]
            tris2.append((na, nb, m_new))
            tris2.append((na, m_new, nc))
            _add_child(nodes2, tris2, "recut")

        # Op 5: Merge (t1, t2) -> (apex, v1, v2) AND split ANY OTHER triangle on any of its 3 edges!
        base_tris = [t for i, t in enumerate(spec.triangles) if i not in (t1, t2)]
        base_tris.append((apex, v1, v2))
        other_indices = list(range(len(base_tris) - 1))
        rng.shuffle(other_indices)
        for ti in other_indices[:4]:
            a, b, c = base_tris[ti]
            for (na, nb, nc) in ((a, b, c), (b, c, a), (c, a, b)):
                nodes2 = list(spec.nodes)
                m_new = len(nodes2)
                nodes2.append(NodeDef("aff", a=nb, b=nc, name=f"S{m_new}"))
                tris2 = list(base_tris)
                tris2[ti] = (na, nb, m_new)
                tris2.append((na, m_new, nc))
                _add_child(nodes2, tris2, "msplit")

    # ---- Op 3: Promote T-node -> Free interior vertex (j -> j+1) + Merge elsewhere! ----
    # Find T-nodes M that lie strictly in the interior of some triangle edge (a, b) of triangle t_host!
    if mergeables:
        for m in range(4, spec.n_nodes):
            if spec.nodes[m].kind != "aff":
                continue
            # Check M is an interior T-node (not on square boundary)
            x, y = coords[m]
            if min(x, 1.0 - x, y, 1.0 - y) < 1e-4:
                continue
            # Find a triangle t_host having an edge (a, b) containing M strictly inside
            host_matches = []
            for ti, (p, q, r) in enumerate(spec.triangles):
                if m in (p, q, r):
                    continue
                for (ea, eb, opp) in ((p, q, r), (q, r, p), (r, p, q)):
                    if _point_on_seg_strict(coords[m], coords[ea], coords[eb]):
                        host_matches.append((ti, ea, eb, opp))
            for ti, ea, eb, opp in host_matches:
                for t1, t2, m_del, apex, v1, v2 in mergeables:
                    if m_del == m or ti in (t1, t2):
                        continue
                    nodes2 = list(spec.nodes)
                    nodes2[m] = NodeDef("free", name=f"W{m}")
                    tris2 = []
                    for idx_t, tri in enumerate(spec.triangles):
                        if idx_t in (t1, t2):
                            continue
                        if idx_t == ti:
                            # Split host triangle (opp, ea, eb) into (opp, ea, m) and (opp, m, eb)
                            t_a = (opp, ea, m) if _orient(coords[opp], coords[ea], coords[m]) > 0 else (opp, m, ea)
                            t_b = (opp, m, eb) if _orient(coords[opp], coords[m], coords[eb]) > 0 else (opp, eb, m)
                            tris2.append(t_a)
                            tris2.append(t_b)
                        else:
                            tris2.append(tri)
                    tris2.append((apex, v1, v2))
                    _add_child(nodes2, tris2, "promJ")

    # ---- Op 4: Demote Free interior vertex W -> T-node (j -> j-1) + Split elsewhere! ----
    for w in range(4, spec.n_nodes):
        if spec.nodes[w].kind != "free":
            continue
        # Find pairs of triangles (t1, t2) sharing (c, w) where W sits inside or near segment (a, b)
        # i.e. merging (c, a, w) + (c, w, b) -> (c, a, b) makes W an affine node on (a, b)!
        inc_w = [ti for ti, tri in enumerate(spec.triangles) if w in tri]
        for idx_i in range(len(inc_w)):
            for idx_j in range(idx_i + 1, len(inc_w)):
                t1, t2 = inc_w[idx_i], inc_w[idx_j]
                shared = set(spec.triangles[t1]) & set(spec.triangles[t2])
                if len(shared) != 2:
                    continue
                c = (shared - {w}).pop()
                a = (set(spec.triangles[t1]) - shared).pop()
                b = (set(spec.triangles[t2]) - shared).pop()
                # Check that (c, a, b) has positive area and none of W's other triangles collapse badly
                if abs(_orient(coords[c], coords[a], coords[b])) < 1e-6:
                    continue
                # Ensure a-w-b doesn't cross c (i.e. a and b on opposite sides of c->w)
                if _orient(coords[c], coords[w], coords[a]) * _orient(coords[c], coords[w], coords[b]) >= 0:
                    continue
                merged_tri = (c, a, b) if _orient(coords[c], coords[a], coords[b]) > 0 else (c, b, a)
                nodes_base = list(spec.nodes)
                nodes_base[w] = NodeDef("aff", a=a, b=b, name=f"T{w}")
                tris_base = [t for idx_t, t in enumerate(spec.triangles) if idx_t not in (t1, t2)]
                tris_base.append(merged_tri)
                # Split one other triangle (not involving w as newly merged) along one of its 3 edges
                cand_splits = list(range(len(tris_base)))
                rng.shuffle(cand_splits)
                for ts in cand_splits[:3]:
                    pa, pb, pc = tris_base[ts]
                    for (na, nb, nc) in ((pa, pb, pc), (pb, pc, pa), (pc, pa, pb)):
                        nodes2 = list(nodes_base)
                        m_new = len(nodes2)
                        nodes2.append(NodeDef("aff", a=nb, b=nc, name=f"D{m_new}"))
                        tris2 = list(tris_base)
                        tris2[ts] = (na, nb, m_new)
                        tris2.append((na, m_new, nc))
                        _add_child(nodes2, tris2, "demJ")

    if len(children) > max_children:
        idx_keep = rng.choice(len(children), size=max_children, replace=False)
        children = [children[i] for i in idx_keep]
    return children


def _init_worker() -> None:
    for env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[env] = "1"


def _eval_batch(args: Tuple[List[TopologySpec], int, int, int]) -> List[Dict]:
    specs, n_starts, slp_top_k, base_seed = args
    res = []
    for idx, spec in enumerate(specs):
        opt = optimize_topology(
            spec,
            n_starts=n_starts,
            slp_top_k=slp_top_k,
            slp_threshold=0.05,
            seed=base_seed + idx * 23,
            verify_best=True,
        )
        if opt.valid_float and opt.area_range < 2.0e-4:
            opt2 = optimize_topology(
                spec,
                n_starts=24,
                slp_top_k=6,
                slp_threshold=0.08,
                seed=base_seed + idx * 23 + 55555,
                verify_best=True,
            )
            if opt2.valid_float and opt2.area_range < opt.area_range:
                opt = opt2
        res.append(
            {
                "name": spec.name,
                "family": spec.family,
                "n_nodes": spec.n_nodes,
                "is_cyclic": spec.is_cyclic,
                "valid_float": opt.valid_float,
                "area_range": opt.area_range,
                "best_u": opt.best_u.tolist() if opt.best_u is not None else None,
                "areas": opt.areas.tolist() if opt.areas is not None else None,
                "nodes": [
                    {"kind": nd.kind, "a": nd.a, "b": nd.b, "name": nd.name}
                    for nd in spec.nodes
                ],
                "triangles": list(spec.triangles),
            }
        )
    return res


def _spec_from_rec(rec: Dict) -> TopologySpec:
    nodes = [NodeDef(nd["kind"], nd["a"], nd["b"], nd["name"]) for nd in rec["nodes"]]
    tris = [tuple(t) for t in rec["triangles"]]
    return TopologySpec(name=rec["name"], family=rec["family"], nodes=nodes, triangles=tris)


def run_evolution(
    seed_specs_and_u: List[Tuple[TopologySpec, np.ndarray, float]],
    n_generations: int = 8,
    parents_per_gen: int = 24,
    children_per_parent: int = 35,
    max_eval_per_gen: int = 600,
) -> None:
    max_workers = min(14, max(1, (os.cpu_count() or 4) - 4))
    out_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "results"))
    os.makedirs(out_dir, exist_ok=True)
    ckpt_path = os.path.join(out_dir, "wave2b_evolution.jsonl")

    rng = np.random.default_rng(20261216)
    seen_fps: Set[str] = set()
    archive: Dict[str, Tuple[TopologySpec, np.ndarray, float, Dict]] = {}

    # Seed archive
    for sp, u_arr, r_val in seed_specs_and_u:
        fp = _spec_fingerprint(sp)
        if fp not in seen_fps:
            seen_fps.add(fp)
            archive[fp] = (sp, u_arr, r_val, {"name": sp.name, "family": sp.family, "n_nodes": sp.n_nodes, "is_cyclic": sp.is_cyclic})

    # Load existing evolution checkpoint if any
    if os.path.exists(ckpt_path):
        with open(ckpt_path, "r", encoding="utf-8") as fh:
            for line in fh:
                if not line.strip():
                    continue
                rec = json.loads(line)
                sp = _spec_from_rec(rec)
                fp = _spec_fingerprint(sp)
                seen_fps.add(fp)
                if rec["valid_float"] and rec["best_u"] is not None:
                    archive[fp] = (sp, np.array(rec["best_u"], dtype=np.float64), rec["area_range"], rec)

    best_overall = min(v[2] for v in archive.values())
    print(f"=== WAVE 2B ALPHAEVOLVE TOPOLOGY MUTATION ENGINE ===")
    print(f"Initial diverse seeds: {len(archive)} | Initial best R = {best_overall:.15f}")
    print(f"Workers: {max_workers} | Generations: {n_generations}")
    sys.stdout.flush()

    t_all = time.perf_counter()
    total_eval = 0

    with open(ckpt_path, "a", encoding="utf-8") as ckpt_fh:
        with ProcessPoolExecutor(max_workers=max_workers, initializer=_init_worker) as pool:
            for gen in range(1, n_generations + 1):
                # Select diverse parents: top elite + best per (n_nodes, is_cyclic) bucket + random exploration
                ranked = sorted(archive.values(), key=lambda x: x[2])
                parents = ranked[: parents_per_gen // 2]
                parent_fps = {_spec_fingerprint(p[0]) for p in parents}

                # Best per structural bucket (N, is_cyclic)
                buckets: Dict[Tuple[int, bool], List] = defaultdict(list)
                for item in ranked:
                    buckets[(item[0].n_nodes, item[0].is_cyclic)].append(item)
                for b_items in buckets.values():
                    for cand in b_items[:3]:
                        fp_c = _spec_fingerprint(cand[0])
                        if fp_c not in parent_fps and len(parents) < parents_per_gen:
                            parents.append(cand)
                            parent_fps.add(fp_c)

                # Mutate parents -> collect novel unseen topologies
                novel_specs: List[TopologySpec] = []
                for p_idx, (p_spec, p_u, _pr, _) in enumerate(parents):
                    muts = generate_mutations(
                        p_spec,
                        p_u,
                        rng,
                        max_children=children_per_parent,
                        tag_prefix=f"g{gen}p{p_idx}",
                    )
                    for m_sp in muts:
                        fp = _spec_fingerprint(m_sp)
                        if fp not in seen_fps:
                            seen_fps.add(fp)
                            novel_specs.append(m_sp)

                if not novel_specs:
                    print(f"  Gen {gen}: no novel mutations found, stopping.")
                    break
                if len(novel_specs) > max_eval_per_gen:
                    rng.shuffle(novel_specs)
                    novel_specs = novel_specs[:max_eval_per_gen]

                # Evaluate in parallel batches
                t_g = time.perf_counter()
                batch_size = 20
                batches = [
                    (novel_specs[i : i + batch_size], 8, 2, gen * 100000 + i * 29)
                    for i in range(0, len(novel_specs), batch_size)
                ]
                gen_valid = 0
                gen_best = 1.0
                gen_best_name = ""
                futs = [pool.submit(_eval_batch, b) for b in batches]
                for fut in as_completed(futs):
                    for rec in fut.result():
                        ckpt_fh.write(json.dumps(rec) + "\n")
                        total_eval += 1
                        if rec["valid_float"] and rec["best_u"] is not None:
                            gen_valid += 1
                            sp = _spec_from_rec(rec)
                            fp = _spec_fingerprint(sp)
                            u_arr = np.array(rec["best_u"], dtype=np.float64)
                            archive[fp] = (sp, u_arr, rec["area_range"], rec)
                            if rec["area_range"] < gen_best:
                                gen_best = rec["area_range"]
                                gen_best_name = rec["name"]
                            if rec["area_range"] < best_overall - 1e-10:
                                best_overall = rec["area_range"]
                                print(
                                    f"  >>> [GEN {gen} BREAKTHROUGH!] R = {best_overall:.15f} "
                                    f"({sp.name}, N={sp.n_nodes}, cyc={sp.is_cyclic}) <<<"
                                )
                                sys.stdout.flush()
                                # Immediately exact-certify and save!
                                cert = refine_and_certify_candidate(sp, u_arr, dps=80, rational_digits=28)
                                rep_rat = cert["rep_rat"]
                                print(
                                    f"      EXACT CERT: valid={rep_rat.valid} cert={rep_rat.certified} "
                                    f"beats_r9={rep_rat.beats_r9} R={rep_rat.area_range_str} (2lvl={cert['mp_two_level_polished']})"
                                )
                                if rep_rat.valid and rep_rat.certified and rep_rat.beats_r9:
                                    rec_path = os.path.join(out_dir, f"WORLD_RECORD_CERTIFIED_{sp.name}.json")
                                    with open(rec_path, "w", encoding="utf-8") as rf:
                                        json.dump(
                                            {
                                                "name": sp.name,
                                                "family": sp.family,
                                                "certified_exact_rational": True,
                                                "beats_r9_certified": True,
                                                "area_range_35dps": rep_rat.area_range_str,
                                                "r9_benchmark": f"{R9_BENCHMARK:.18f}",
                                                "mp_two_level_polished": cert["mp_two_level_polished"],
                                                "two_level_pattern": cert["two_level_pattern"],
                                                "u_hp_45dps": cert["u_hp_45dps"],
                                                "u_fraction": cert["u_fraction"],
                                                "nodes": rec["nodes"],
                                                "triangles": rec["triangles"],
                                            },
                                            rf,
                                            indent=2,
                                        )
                                    print(f"      SAVED -> {rec_path}")
                                sys.stdout.flush()
                ckpt_fh.flush()
                el_g = time.perf_counter() - t_g
                # Compute per-layer best cleanly
                bmap = defaultdict(list)
                for it in archive.values():
                    bmap[(it[0].n_nodes, it[0].is_cyclic)].append(it[2])
                layer_str = " | ".join(
                    f"N{n}{'c' if c else ''}:{len(vs)}({min(vs):.2e})"
                    for (n, c), vs in sorted(bmap.items())
                )
                print(
                    f"  Gen {gen:2d}: eval={len(novel_specs)} (valid={gen_valid}) in {el_g:.1f}s | "
                    f"gen_best={gen_best:.12f} | all_best={best_overall:.12f} | {layer_str}"
                )
                sys.stdout.flush()

    # Final Top 25 summary
    ranked = sorted(archive.values(), key=lambda x: x[2])
    print(f"\n=== WAVE 2B EVOLUTION COMPLETE ({total_eval} new topologies in {time.perf_counter()-t_all:.1f}s) ===")
    print("Top 25 Distinct Topologies in Archive:")
    for rk, (sp, _u, rv, _) in enumerate(ranked[:25], 1):
        print(f"  #{rk:2d}  R = {rv:.15f}  [N={sp.n_nodes:2d} cyc={str(sp.is_cyclic):5s} {sp.family:14s}]  {sp.name}")


if __name__ == "__main__":
    # Load top diverse seeds from Wave 1 and Wave 2A checkpoints!
    from src.wave1_families import build_wave1_specs
    from src.wave2a_j1_j2_mega import build_wave2a_specs

    out_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "results"))
    spec_map = {}
    for sp in build_wave1_specs():
        spec_map[sp.name] = sp
    for sp in build_wave2a_specs():
        spec_map[sp.name] = sp

    seeds = []
    for fname in ("wave1_checkpoint.jsonl", "wave2a_checkpoint.jsonl"):
        p = os.path.join(out_dir, fname)
        if not os.path.exists(p):
            continue
        recs = []
        with open(p, "r", encoding="utf-8") as fh:
            for line in fh:
                if line.strip():
                    r = json.loads(line)
                    if r.get("valid_float") and r.get("best_u") is not None and r["name"] in spec_map:
                        recs.append(r)
        recs.sort(key=lambda r: r["area_range"])
        # Take top 30 overall + top 3 per family from each wave!
        fam_cnt = defaultdict(int)
        for r in recs:
            if len(seeds) < 40 or fam_cnt[r["family"]] < 4:
                fam_cnt[r["family"]] += 1
                seeds.append((spec_map[r["name"]], np.array(r["best_u"], dtype=np.float64), r["area_range"]))

    run_evolution(seeds, n_generations=10, parents_per_gen=28, children_per_parent=40, max_eval_per_gen=700)
