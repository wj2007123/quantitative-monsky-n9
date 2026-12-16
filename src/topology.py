"""Unified multiaffine topology engine for unit-square triangle dissections.

Represents ANY planar dissection topology (including arbitrary T-junction
chains and cyclic T-junction dependencies) using a minimal unconstrained
parameter vector u in (0, 1)^d (for generic n=9 dissections, d = 7).

Node model:
  - Nodes 0, 1, 2, 3 are fixed unit-square corners:
      0: P = (0, 0),  1: Q = (1, 0),  2: T = (1, 1),  3: S = (0, 1)
  - Each additional node v in 4..N-1 is one of:
      * ("free",): free interior vertex with 2 parameters (x, y) in (0, 1)^2
      * ("aff", a, b): affine node on segment (a, b) with 1 parameter lam in (0, 1):
            X[v] = (1 - lam) * X[a] + lam * X[b]
        This unifies boundary nodes, ordered boundary chains, interior T-junctions,
        ordered T-junction chains, AND cyclic T-junctions!

Because all affine nodes satisfy a tiny linear system (I - M(u)) X = B(u),
evaluation works identically in:
  - float64 (NumPy, microseconds)
  - mpmath arbitrary precision (80+ digits)
  - Python fractions.Fraction (100% exact rational arithmetic!)
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple, Union

import mpmath as mp
import numpy as np


SQUARE_CORNERS_FLOAT = np.array(
    [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], dtype=np.float64
)


@dataclass(frozen=True)
class NodeDef:
    kind: str  # "corner", "free", "aff"
    a: int = -1
    b: int = -1
    name: str = ""


@dataclass
class TopologySpec:
    name: str
    family: str
    nodes: List[NodeDef]  # indices 0..3 must be the 4 square corners
    triangles: List[Tuple[int, int, int]]  # CCW vertex index triples
    meta: Dict = None

    def __post_init__(self) -> None:
        if self.meta is None:
            self.meta = {}
        assert len(self.nodes) >= 4
        for i in range(4):
            assert self.nodes[i].kind == "corner"
        # Precompute parameter layout
        self._free_nodes: List[int] = []
        self._aff_nodes: List[int] = []
        self._param_slices: List[Tuple[int, str, int]] = []  # (node_idx, kind, param_offset)
        offset = 0
        for idx in range(4, len(self.nodes)):
            nd = self.nodes[idx]
            if nd.kind == "free":
                self._free_nodes.append(idx)
                self._param_slices.append((idx, "free", offset))
                offset += 2
            elif nd.kind == "aff":
                self._aff_nodes.append(idx)
                self._param_slices.append((idx, "aff", offset))
                offset += 1
            else:
                raise ValueError(f"Unexpected node kind at idx {idx}: {nd.kind}")
        self.n_params: int = offset
        self.n_nodes: int = len(self.nodes)
        self.n_triangles: int = len(self.triangles)
        self._tri_arr = np.array(self.triangles, dtype=np.int64)
        self._aff_pos: Dict[int, int] = {
            node_idx: k for k, node_idx in enumerate(self._aff_nodes)
        }
        # Detect whether affine dependencies are acyclic (allows ultra-fast direct evaluation!)
        self._acyclic_order: Optional[List[Tuple[int, int, int, int]]] = self._compute_acyclic_order()

    def _compute_acyclic_order(self) -> Optional[List[Tuple[int, int, int, int]]]:
        """If affine nodes have no cycles, return topological order (node, a, b, param_idx)."""
        known = set(range(4)) | set(self._free_nodes)
        remaining = {
            idx: (self.nodes[idx].a, self.nodes[idx].b, off)
            for (idx, kind, off) in self._param_slices
            if kind == "aff"
        }
        order: List[Tuple[int, int, int, int]] = []
        while remaining:
            progressed = False
            for idx in list(remaining.keys()):
                a, b, off = remaining[idx]
                if a in known and b in known:
                    order.append((idx, a, b, off))
                    known.add(idx)
                    del remaining[idx]
                    progressed = True
            if not progressed:
                return None  # Has cyclic T-junction dependency!
        return order

    @property
    def is_cyclic(self) -> bool:
        return self._acyclic_order is None

    def eval_coords_float(self, u: np.ndarray) -> Optional[np.ndarray]:
        """Evaluate all N vertex coordinates in float64 for u in (0, 1)^d."""
        coords = np.empty((self.n_nodes, 2), dtype=np.float64)
        coords[0:4] = SQUARE_CORNERS_FLOAT
        for idx, kind, off in self._param_slices:
            if kind == "free":
                coords[idx, 0] = u[off]
                coords[idx, 1] = u[off + 1]

        if self._acyclic_order is not None:
            for idx, a, b, off in self._acyclic_order:
                lam = u[off]
                om = 1.0 - lam
                coords[idx, 0] = om * coords[a, 0] + lam * coords[b, 0]
                coords[idx, 1] = om * coords[a, 1] + lam * coords[b, 1]
            return coords

        # Cyclic affine system: (I - M) X_aff = B
        m = len(self._aff_nodes)
        A = np.eye(m, dtype=np.float64)
        B = np.zeros((m, 2), dtype=np.float64)
        aff_pos = self._aff_pos
        for idx, kind, off in self._param_slices:
            if kind != "aff":
                continue
            row = aff_pos[idx]
            nd = self.nodes[idx]
            lam = u[off]
            om = 1.0 - lam
            if nd.a in aff_pos:
                A[row, aff_pos[nd.a]] -= om
            else:
                B[row] += om * coords[nd.a]
            if nd.b in aff_pos:
                A[row, aff_pos[nd.b]] -= lam
            else:
                B[row] += lam * coords[nd.b]
        try:
            X_aff = np.linalg.solve(A, B)
        except np.linalg.LinAlgError:
            return None
        for k, node_idx in enumerate(self._aff_nodes):
            coords[node_idx] = X_aff[k]
        return coords

    def eval_signed_areas_float(self, u: np.ndarray) -> Optional[np.ndarray]:
        """Return signed triangle areas (length n_triangles) in float64."""
        coords = self.eval_coords_float(u)
        if coords is None:
            return None
        t = self._tri_arr
        p0 = coords[t[:, 0]]
        p1 = coords[t[:, 1]]
        p2 = coords[t[:, 2]]
        dareas = (p1[:, 0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1]) - (
            p1[:, 1] - p0[:, 1]
        ) * (p2[:, 0] - p0[:, 0])
        return 0.5 * dareas

    def eval_triangles_float(self, u: np.ndarray) -> Optional[np.ndarray]:
        coords = self.eval_coords_float(u)
        if coords is None:
            return None
        return coords[self._tri_arr]

    def eval_coords_fraction(
        self, u: Sequence[Fraction]
    ) -> List[Tuple[Fraction, Fraction]]:
        """100% exact rational evaluation over fractions.Fraction (supports cycles!)."""
        u_f = [Fraction(v) for v in u]
        coords: List[Tuple[Fraction, Fraction]] = [
            (Fraction(0), Fraction(0)),
            (Fraction(1), Fraction(0)),
            (Fraction(1), Fraction(1)),
            (Fraction(0), Fraction(1)),
        ] + [(Fraction(0), Fraction(0))] * (self.n_nodes - 4)

        for idx, kind, off in self._param_slices:
            if kind == "free":
                coords[idx] = (u_f[off], u_f[off + 1])

        if self._acyclic_order is not None:
            one = Fraction(1)
            for idx, a, b, off in self._acyclic_order:
                lam = u_f[off]
                om = one - lam
                coords[idx] = (
                    om * coords[a][0] + lam * coords[b][0],
                    om * coords[a][1] + lam * coords[b][1],
                )
            return coords

        # Exact Gaussian elimination over Q for cyclic affine system
        m = len(self._aff_nodes)
        aff_pos = self._aff_pos
        one = Fraction(1)
        zero = Fraction(0)
        A = [[one if i == j else zero for j in range(m)] for i in range(m)]
        Bx = [zero] * m
        By = [zero] * m
        for idx, kind, off in self._param_slices:
            if kind != "aff":
                continue
            row = aff_pos[idx]
            nd = self.nodes[idx]
            lam = u_f[off]
            om = one - lam
            if nd.a in aff_pos:
                A[row][aff_pos[nd.a]] -= om
            else:
                Bx[row] += om * coords[nd.a][0]
                By[row] += om * coords[nd.a][1]
            if nd.b in aff_pos:
                A[row][aff_pos[nd.b]] -= lam
            else:
                Bx[row] += lam * coords[nd.b][0]
                By[row] += lam * coords[nd.b][1]

        # Gauss-Jordan elimination over Fraction
        aug = [A[i] + [Bx[i], By[i]] for i in range(m)]
        for col in range(m):
            pivot = None
            for r in range(col, m):
                if aug[r][col] != 0:
                    pivot = r
                    break
            if pivot is None:
                raise ZeroDivisionError("Singular cyclic T-junction matrix over Q")
            if pivot != col:
                aug[col], aug[pivot] = aug[pivot], aug[col]
            pv = aug[col][col]
            aug[col] = [v / pv for v in aug[col]]
            for r in range(m):
                if r != col and aug[r][col] != 0:
                    fac = aug[r][col]
                    aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(m + 2)]

        for k, node_idx in enumerate(self._aff_nodes):
            coords[node_idx] = (aug[k][m], aug[k][m + 1])
        return coords

    def eval_triangles_fraction(
        self, u: Sequence[Fraction]
    ) -> List[Tuple[Tuple[Fraction, Fraction], ...]]:
        coords = self.eval_coords_fraction(u)
        return [(coords[i], coords[j], coords[k]) for (i, j, k) in self.triangles]

    def eval_coords_mpmath(
        self, u: Sequence[mp.mpf], dps: int = 80
    ) -> List[Tuple[mp.mpf, mp.mpf]]:
        """High-precision arbitrary-precision evaluation in mpmath."""
        with mp.workdps(dps):
            u_m = [mp.mpf(v) for v in u]
            z, one = mp.mpf(0), mp.mpf(1)
            coords: List[Tuple[mp.mpf, mp.mpf]] = [
                (z, z),
                (one, z),
                (one, one),
                (z, one),
            ] + [(z, z)] * (self.n_nodes - 4)

            for idx, kind, off in self._param_slices:
                if kind == "free":
                    coords[idx] = (u_m[off], u_m[off + 1])

            if self._acyclic_order is not None:
                for idx, a, b, off in self._acyclic_order:
                    lam = u_m[off]
                    om = one - lam
                    coords[idx] = (
                        om * coords[a][0] + lam * coords[b][0],
                        om * coords[a][1] + lam * coords[b][1],
                    )
                return coords

            m = len(self._aff_nodes)
            aff_pos = self._aff_pos
            A = mp.eye(m)
            Bx = mp.zeros(m, 1)
            By = mp.zeros(m, 1)
            for idx, kind, off in self._param_slices:
                if kind != "aff":
                    continue
                row = aff_pos[idx]
                nd = self.nodes[idx]
                lam = u_m[off]
                om = one - lam
                if nd.a in aff_pos:
                    A[row, aff_pos[nd.a]] -= om
                else:
                    Bx[row, 0] += om * coords[nd.a][0]
                    By[row, 0] += om * coords[nd.a][1]
                if nd.b in aff_pos:
                    A[row, aff_pos[nd.b]] -= lam
                else:
                    Bx[row, 0] += lam * coords[nd.b][0]
                    By[row, 0] += lam * coords[nd.b][1]
            sol_x = mp.lu_solve(A, Bx)
            sol_y = mp.lu_solve(A, By)
            for k, node_idx in enumerate(self._aff_nodes):
                coords[node_idx] = (sol_x[k, 0], sol_y[k, 0])
            return coords

    def eval_signed_areas_mpmath(
        self, u: Sequence[mp.mpf], dps: int = 80
    ) -> List[mp.mpf]:
        with mp.workdps(dps):
            coords = self.eval_coords_mpmath(u, dps=dps)
            half = mp.mpf("0.5")
            out = []
            for i, j, k in self.triangles:
                p0, p1, p2 = coords[i], coords[j], coords[k]
                out.append(
                    half
                    * (
                        (p1[0] - p0[0]) * (p2[1] - p0[1])
                        - (p1[1] - p0[1]) * (p2[0] - p0[0])
                    )
                )
            return out


class TopologyBuilder:
    """Ergonomic builder for constructing valid TopologySpec objects."""

    def __init__(self, name: str, family: str) -> None:
        self.name = name
        self.family = family
        self.nodes: List[NodeDef] = [
            NodeDef("corner", name="P"),
            NodeDef("corner", name="Q"),
            NodeDef("corner", name="T"),
            NodeDef("corner", name="S"),
        ]
        self.triangles: List[Tuple[int, int, int]] = []
        self.meta: Dict = {}

    @property
    def P(self) -> int:
        return 0

    @property
    def Q(self) -> int:
        return 1

    @property
    def T(self) -> int:
        return 2

    @property
    def S(self) -> int:
        return 3

    def add_free(self, name: str = "") -> int:
        idx = len(self.nodes)
        self.nodes.append(NodeDef("free", name=name or f"V{idx}"))
        return idx

    def add_aff(self, a: int, b: int, name: str = "") -> int:
        idx = len(self.nodes)
        self.nodes.append(NodeDef("aff", a=a, b=b, name=name or f"A{idx}"))
        return idx

    def add_placeholder_aff(self, name: str = "") -> int:
        """Reserve an affine node index whose (a, b) endpoints are wired later (for cycles)."""
        idx = len(self.nodes)
        self.nodes.append(NodeDef("aff", a=-1, b=-1, name=name or f"C{idx}"))
        return idx

    def wire_aff(self, idx: int, a: int, b: int) -> None:
        nd = self.nodes[idx]
        assert nd.kind == "aff"
        self.nodes[idx] = NodeDef("aff", a=a, b=b, name=nd.name)

    def add_chain(self, a: int, b: int, k: int, prefix: str = "C") -> List[int]:
        """Add k ordered affine points strictly between a and b along segment a -> b."""
        pts: List[int] = []
        cur = a
        for i in range(k):
            nxt = self.add_aff(cur, b, name=f"{prefix}{i+1}")
            pts.append(nxt)
            cur = nxt
        return pts

    def add_tri(self, i: int, j: int, k: int) -> None:
        self.triangles.append((i, j, k))

    def add_quad_zigzag(
        self,
        b0: int,
        b_end: int,
        u0: int,
        u_end: int,
        signs: Sequence[int],
        prefix: str = "Z",
    ) -> None:
        """Dissect convex quad (b0, b_end, u_end, u0) with a len(signs)-step two-rail zig-zag.

        Each sign s_i in {-1, +1}:
          -1 advances along lower rail b0 -> b_end
          +1 advances along upper rail u0 -> u_end
        For a valid m-step zig-zag closing at (b_end, u_end), the final step closes the
        last triangle automatically. Specifically, let `signs` have length m >= 2 with
        n_low = count(-1) >= 1 and n_up = count(+1) >= 1 (so m = n_low + n_up):
          - We place (n_low - 1) intermediate points on rail b0 -> b_end,
          - and (n_up - 1) intermediate points on rail u0 -> u_end,
          - except WAIT: let's verify!
            Start at (b_cur = b0, u_cur = u0).
            There are n_low lower steps (total lower vertices = n_low + 1, so n_low - 1 interior),
            Wait: after (n_low + n_up - 1) steps, we reach (b_end, u_end)? No!
            Each step adds 1 triangle and advances ONE pointer by 1!
            Starting at (0, 0) and ending at (K_low, K_up) takes K_low + K_up steps!
            Wait: at step 1 we advance one pointer -> 1 triangle.
            After K_low + K_up - 1 steps we are at EITHER (K_low - 1, K_up) or (K_low, K_up - 1),
            and the FINAL step closes the last triangle to (K_low, K_up)!
            So total triangles = K_low + K_up = m!
            And number of intermediate points on lower rail = K_low - 1, on upper rail = K_up - 1!
            Total intermediate points = (K_low - 1) + (K_up - 1) = m - 2!
        Wait: check m=6 for n=7/n=9 tilted-strip!
          signs = (-, +, -, +, +, -): K_low = 3, K_up = 3 -> m = 6 triangles!
          Intermediate bottom points = K_low - 1 = 2 (B1, B2)!
          Intermediate upper points = K_up - 1 = 2 (U1, U2)!
          Total intermediate points = 4 = m - 2! EXACT MATCH!
        """
        m = len(signs)
        n_low = sum(1 for s in signs if s == -1)
        n_up = sum(1 for s in signs if s == +1)
        if n_low < 1 or n_up < 1 or n_low + n_up != m:
            raise ValueError(f"Invalid zig-zag signs {signs}: need >=1 of both -1 and +1")

        b_chain = [b0] + self.add_chain(b0, b_end, n_low - 1, prefix=f"{prefix}B") + [b_end]
        u_chain = [u0] + self.add_chain(u0, u_end, n_up - 1, prefix=f"{prefix}U") + [u_end]

        bi, ui = 0, 0
        for s in signs:
            if s == -1:
                self.add_tri(b_chain[bi], b_chain[bi + 1], u_chain[ui])
                bi += 1
            else:
                self.add_tri(b_chain[bi], u_chain[ui + 1], u_chain[ui])
                ui += 1
        assert bi == n_low and ui == n_up

    def add_tri_fan(self, apex: int, v0: int, v1: int, k: int, prefix: str = "F") -> None:
        """Subdivide triangle (apex, v0, v1) into k triangles by placing k-1 points on v0->v1."""
        chain = [v0] + self.add_chain(v0, v1, k - 1, prefix=prefix) + [v1]
        for i in range(k):
            self.add_tri(apex, chain[i], chain[i + 1])

    def build(self) -> TopologySpec:
        for idx, nd in enumerate(self.nodes):
            if nd.kind == "aff" and (nd.a < 0 or nd.b < 0):
                raise ValueError(f"Unwired affine placeholder node {idx} ({nd.name})")
        return TopologySpec(
            name=self.name,
            family=self.family,
            nodes=list(self.nodes),
            triangles=list(self.triangles),
            meta=dict(self.meta),
        )


def make_tilted_strip_baseline_spec() -> TopologySpec:
    """Build the exact arXiv:2609.22693 tilted-strip n=9 topology using TopologyBuilder."""
    tb = TopologyBuilder("tilted_7plus2_baseline", "tilted_7plus2")
    E = tb.add_aff(tb.P, tb.Q, "E")
    F = tb.add_aff(tb.S, tb.T, "F")
    R = tb.add_aff(E, F, "R")
    # Cap SFR
    tb.add_tri(tb.S, R, F)
    # Right strip EQT, ETF
    tb.add_tri(E, tb.Q, tb.T)
    tb.add_tri(E, tb.T, F)
    # Left 6-step zig-zag inside quad (P, E, R, S)
    tb.add_quad_zigzag(tb.P, E, tb.S, R, [-1, +1, -1, +1, +1, -1], prefix="Z")
    return tb.build()
