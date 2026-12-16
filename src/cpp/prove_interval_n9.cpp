// 100% Exact 128-bit Integer 7D Multiaffine Interval Proof Engine
// for Quantitative Monsky Problem (n = 9 triangles, Layers N = 8, 9, 10, 11).
//
// ZERO FLOATING-POINT ARITHMETIC IN THE ENTIRE PROOF CHAIN!
//
// Mathematical foundation (generalizing Section 6-7 of arXiv:2609.22693 to d = 7):
//   For ANY n=9 dissection topology (with b non-corner boundary nodes, t interior
//   T-junctions including arbitrary cycles, and j free interior vertices, b+t+2j=7):
//   Let (I - M(u)) X = B(u) be the affine T-junction system. By the Schur-complement
//   determinant identity:
//       P_i(u) / D(u) = 2 * area_signed(T_i(u)),   D(u) = det(I - M(u))
//   where BOTH D(u) and P_1(u), ..., P_9(u) are STRICTLY MULTIAFFINE (degree <= 1 in
//   each of the 7 continuous parameters u_0, ..., u_6)!
//
//   Therefore, on any 7D dyadic box B = prod_{k=0}^6 [a_k / 2^{d_k}, (a_k+1) / 2^{d_k}]:
//   For any interior point u in int(B), (P_i(u), D(u)) is a strictly positive convex
//   combination of the 2^7 = 128 box corner values (P_i(c), D(c)).
//   Given exact rational target doubled-area window [p_L/q_L, p_U/q_U]:
//     - If at all 128 corners: (D(c) > 0 => q_L*P_i(c) < p_L*D(c)) AND (D(c) == 0 => P_i(c) <= 0),
//       then 2*area(T_i(u)) < p_L/q_L strictly throughout int(B) => BOX ELIMINATED!
//     - If at all 128 corners: (D(c) > 0 => q_U*P_i(c) > p_U*D(c)) AND (D(c) == 0 => P_i(c) >= 0),
//       then 2*area(T_i(u)) > p_U/q_U strictly throughout int(B) => BOX ELIMINATED!
//   Note: For acyclic topologies (D(u) == 1 identically), we evaluate P_i(c) directly in
//   scaled exact __int128 integers; for cyclic topologies, we compute exact fraction-free
//   Bareiss integer determinants of D(c) and the (m+3)x(m+3) Schur matrices P_i(c).
//   Every arithmetic operation checks bit-width bounds before execution; any box exceeding
//   the safe __int128 bit budget is recorded as UNRESOLVED (never silently overflowed!).
//
// Usage:
//   prove_interval_n9.exe <N> <threads> <R_denom> <max_boxes_per_case> <out_cert_json> [B_min] [B_max]
//   where threshold R_th = 1 / R_denom (so target 2*area in [2/9 - 2/R_denom, 2/9 + 2/R_denom]).

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using i128 = __int128_t;
static constexpr int MAXN = 12;

// ---------------------------------------------------------------------------
// Exact OEIS A000109 Maximal Planar Graph Enumerator
// ---------------------------------------------------------------------------
struct PlanarTri {
    int V;
    std::vector<std::vector<int>> adj;

    bool has_edge(int u, int v) const {
        for (int x : adj[u]) if (x == v) return true;
        return false;
    }
    int pos_in(int u, int v) const {
        const auto& a = adj[u];
        for (int i = 0; i < (int)a.size(); ++i) if (a[i] == v) return i;
        return -1;
    }
    static PlanarTri make_bipyramid(int V) {
        PlanarTri g; g.V = V; g.adj.resize(V);
        if (V == 4) {
            g.adj[0] = {1, 2, 3}; g.adj[1] = {0, 3, 2};
            g.adj[2] = {0, 1, 3}; g.adj[3] = {0, 2, 1};
            return g;
        }
        int m = V - 2;
        for (int i = 0; i < m; ++i) g.adj[0].push_back(2 + i);
        for (int i = m - 1; i >= 0; --i) g.adj[1].push_back(2 + i);
        for (int i = 0; i < m; ++i) {
            int cur = 2 + i, nxt = 2 + ((i + 1) % m), prv = 2 + ((i + m - 1) % m);
            g.adj[cur] = {nxt, 0, prv, 1};
        }
        return g;
    }
    bool flip_edge(int u, int v, PlanarTri& out) const {
        int pu = pos_in(u, v), du = (int)adj[u].size();
        int a = adj[u][(pu + du - 1) % du], b = adj[u][(pu + 1) % du];
        if (a == b || has_edge(a, b) || du <= 3 || (int)adj[v].size() <= 3) return false;
        out = *this;
        out.adj[u].erase(out.adj[u].begin() + pu);
        int pv = out.pos_in(v, u);
        out.adj[v].erase(out.adj[v].begin() + pv);
        int pa_v = out.pos_in(a, v), da = (int)out.adj[a].size();
        if (out.adj[a][(pa_v + 1) % da] != u) return false;
        out.adj[a].insert(out.adj[a].begin() + pa_v + 1, b);
        int pb_u = out.pos_in(b, u), db = (int)out.adj[b].size();
        if (out.adj[b][(pb_u + 1) % db] != v) return false;
        out.adj[b].insert(out.adj[b].begin() + pb_u + 1, a);
        return true;
    }
    std::string canonical_code() const {
        std::string best, cur; cur.reserve(6 * V);
        int id[16], qv[16], qp[16];
        for (int u = 0; u < V; ++u) for (int v : adj[u]) for (int dir : {1, -1}) {
            std::fill(id, id + V, -1); cur.clear();
            int next_id = 0, head = 0, tail = 0;
            id[u] = next_id++; id[v] = next_id++;
            qv[tail] = u; qp[tail++] = v; qv[tail] = v; qp[tail++] = u;
            bool worse = false;
            while (head < tail) {
                int x = qv[head], par = qp[head++];
                const auto& ax = adj[x]; int dx = (int)ax.size(), start = 0;
                while (ax[start] != par) ++start;
                for (int k = 0; k < dx; ++k) {
                    int nb = ax[(start + dir * k + dx) % dx];
                    if (id[nb] == -1) { id[nb] = next_id++; qv[tail] = nb; qp[tail++] = x; }
                    cur.push_back((char)(id[nb] + 1));
                }
                cur.push_back((char)0);
                if (!best.empty()) {
                    size_t cl = std::min(cur.size(), best.size());
                    if (cur.compare(0, cl, best, 0, cl) > 0) { worse = true; break; }
                }
            }
            if (!worse && (best.empty() || cur < best)) best = cur;
        }
        return best;
    }
};

std::vector<PlanarTri> enumerate_triangulations(int V) {
    std::unordered_set<std::string> seen;
    std::vector<PlanarTri> all;
    PlanarTri start = PlanarTri::make_bipyramid(V);
    seen.insert(start.canonical_code());
    all.push_back(start);
    size_t q = 0;
    while (q < all.size()) {
        PlanarTri g = all[q++];
        for (int u = 0; u < V; ++u) for (int v : g.adj[u]) {
            if (u >= v) continue;
            PlanarTri nxt;
            if (g.flip_edge(u, v, nxt)) {
                std::string c = nxt.canonical_code();
                if (seen.insert(c).second) all.push_back(std::move(nxt));
            }
        }
    }
    return all;
}

// ---------------------------------------------------------------------------
// Topology Specification for Exact Integer Multiaffine Evaluation
// ---------------------------------------------------------------------------
struct ExactSpec {
    int n_nodes;
    int kind[MAXN];      // 0=corner, 1=free(2 params), 2=aff(1 param)
    int a[MAXN], b[MAXN];
    int param_off[MAXN]; // starting param index in 0..6
    int tris[9][3];

    int aff_nodes[MAXN], n_aff, aff_pos[MAXN];
    int free_nodes[MAXN], n_free;
    bool is_cyclic;
    int acyc_node[MAXN], acyc_a[MAXN], acyc_b[MAXN], acyc_p[MAXN];
    int tri_dep_mask[9]; // bitmask of parameters 0..6 that triangle i depends on
    int tri_dep_cnt[9];  // popcount(tri_dep_mask[i])
    int tri_order[9];    // triangles sorted by increasing tri_dep_cnt[i]

    bool finalize() {
        int off = 0; n_aff = 0; n_free = 0;
        for (int i = 0; i < n_nodes; ++i) aff_pos[i] = -1;
        for (int i = 4; i < n_nodes; ++i) {
            param_off[i] = off;
            if (kind[i] == 1) { free_nodes[n_free++] = i; off += 2; }
            else if (kind[i] == 2) { aff_pos[i] = n_aff; aff_nodes[n_aff++] = i; off += 1; }
            else return false;
        }
        if (off != 7) return false;

        // Exact geometric bijection for collinear T-junction chains (eliminates 0/0 blow-up singularities!):
        // If affine node x satisfies x in int(A, z) and there is a chain z -> (y1, B) -> ... -> (x, B)
        // all sharing endpoint B (with A != B, A != x, B != x), then replacing x in int(A, z) by
        // x in int(A, B) is a 100% exact bijection on the realization set (0,1)^7!
        for (int iter = 0; iter < 16; ++iter) {
            bool known_now[MAXN] = {};
            for (int i = 0; i < 4; ++i) known_now[i] = true;
            for (int i = 4; i < n_nodes; ++i) if (kind[i] == 1) known_now[i] = true;
            bool prog = true;
            while (prog) {
                prog = false;
                for (int k = 0; k < n_aff; ++k) {
                    int v = aff_nodes[k];
                    if (!known_now[v] && known_now[a[v]] && known_now[b[v]]) {
                        known_now[v] = true; prog = true;
                    }
                }
            }
            bool all_k = true;
            for (int k = 0; k < n_aff; ++k) if (!known_now[aff_nodes[k]]) { all_k = false; break; }
            if (all_k) break;

            int best_score = -1, best_x = -1, best_A = -1, best_B = -1;
            for (int k = 0; k < n_aff; ++k) {
                int x = aff_nodes[k];
                if (known_now[x]) continue;
                int ends_x[2][2] = {{a[x], b[x]}, {b[x], a[x]}};
                for (int ex = 0; ex < 2; ++ex) {
                    int z = ends_x[ex][0], A = ends_x[ex][1];
                    if (z < 4 || kind[z] != 2) continue;
                    int ends_z[2][2] = {{a[z], b[z]}, {b[z], a[z]}};
                    for (int ez = 0; ez < 2; ++ez) {
                        int B = ends_z[ez][0], cur = ends_z[ez][1];
                        if (B == A || B == x || A == x) continue;
                        int vis_mask = (1 << z), chain_len = 1;
                        while (cur != x) {
                            if (cur < 4 || kind[cur] != 2 || (vis_mask & (1 << cur))) break;
                            vis_mask |= (1 << cur);
                            ++chain_len;
                            if (a[cur] == B) cur = b[cur];
                            else if (b[cur] == B) cur = a[cur];
                            else break;
                        }
                        if (cur == x) {
                            int sc = ((known_now[A] ? 1 : 0) + (known_now[B] ? 1 : 0)) * 100 + chain_len * 10 - x;
                            if (best_x < 0 || sc > best_score) {
                                best_score = sc; best_x = x; best_A = A; best_B = B;
                            }
                        }
                    }
                }
            }
            if (best_x < 0) break;
            a[best_x] = best_A;
            b[best_x] = best_B;
        }

        bool known[MAXN] = {};
        for (int i = 0; i < 4; ++i) known[i] = true;
        for (int i = 4; i < n_nodes; ++i) if (kind[i] == 1) known[i] = true;
        int placed = 0;
        while (placed < n_aff) {
            bool prog = false;
            for (int k = 0; k < n_aff; ++k) {
                int v = aff_nodes[k];
                if (known[v]) continue;
                if (known[a[v]] && known[b[v]]) {
                    acyc_node[placed] = v; acyc_a[placed] = a[v];
                    acyc_b[placed] = b[v]; acyc_p[placed] = param_off[v];
                    known[v] = true; ++placed; prog = true;
                }
            }
            if (!prog) break;
        }
        is_cyclic = (placed < n_aff);
        if (is_cyclic) {
            bool reach[MAXN] = {};
            for (int i = 0; i < 4; ++i) reach[i] = true;
            for (int i = 4; i < n_nodes; ++i) if (kind[i] == 1) reach[i] = true;
            bool ch = true;
            while (ch) {
                ch = false;
                for (int k = 0; k < n_aff; ++k) {
                    int v = aff_nodes[k];
                    if (!reach[v] && (reach[a[v]] || reach[b[v]])) { reach[v] = true; ch = true; }
                }
            }
            for (int k = 0; k < n_aff; ++k) if (!reach[aff_nodes[k]]) return false;
        }

        // Compute parameter dependency bitmask for every node & triangle (for fast targeted bisection!)
        int node_mask[MAXN] = {};
        for (int i = 4; i < n_nodes; ++i) {
            if (kind[i] == 1) node_mask[i] = (3 << param_off[i]);
            else node_mask[i] = (1 << param_off[i]);
        }
        for (int it = 0; it < n_nodes; ++it) {
            for (int i = 4; i < n_nodes; ++i) {
                if (kind[i] == 2) node_mask[i] |= (node_mask[a[i]] | node_mask[b[i]]);
            }
        }
        for (int ti = 0; ti < 9; ++ti) {
            tri_dep_mask[ti] = node_mask[tris[ti][0]] | node_mask[tris[ti][1]] | node_mask[tris[ti][2]];
            tri_dep_cnt[ti] = __builtin_popcount((unsigned)tri_dep_mask[ti]);
            tri_order[ti] = ti;
        }
        std::sort(tri_order, tri_order + 9, [&](int x, int y) {
            return tri_dep_cnt[x] < tri_dep_cnt[y];
        });
        return true;
    }
};

// ---------------------------------------------------------------------------
// Exact Fraction-Free Bareiss Determinant over __int128 (for small cyclic matrices n <= 10)
// ---------------------------------------------------------------------------
static bool bareiss_det_i128(int n, i128 M[11][11], i128& out_det) {
    i128 prev_piv = 1;
    int sign = 1;
    for (int k = 0; k < n; ++k) {
        if (M[k][k] == 0) {
            int swap_r = -1;
            for (int r = k + 1; r < n; ++r) {
                if (M[r][k] != 0) { swap_r = r; break; }
            }
            if (swap_r < 0) { out_det = 0; return true; }
            for (int c = k; c < n; ++c) std::swap(M[k][c], M[swap_r][c]);
            sign = -sign;
        }
        i128 piv = M[k][k];
        for (int i = k + 1; i < n; ++i) {
            for (int j = k + 1; j < n; ++j) {
                // Bareiss exact integer update: (piv * M[i][j] - M[i][k] * M[k][j]) / prev_piv
                // Guard against overflow before multiplying!
                i128 a1 = piv < 0 ? -piv : piv;
                i128 a2 = M[i][j] < 0 ? -M[i][j] : M[i][j];
                i128 b1 = M[i][k] < 0 ? -M[i][k] : M[i][k];
                i128 b2 = M[k][j] < 0 ? -M[k][j] : M[k][j];
                if ((a1 > 0 && a2 > ((i128)1 << 120) / a1) || (b1 > 0 && b2 > ((i128)1 << 120) / b1)) {
                    return false; // overflow guard triggered -> mark box unresolved!
                }
                i128 num = piv * M[i][j] - M[i][k] * M[k][j];
                M[i][j] = num / prev_piv;
            }
            M[i][k] = 0;
        }
        prev_piv = piv;
    }
    out_det = (sign > 0) ? M[n - 1][n - 1] : -M[n - 1][n - 1];
    return true;
}

// ---------------------------------------------------------------------------
// Exact 7D Dyadic Box Interval Exclusion Certificate Engine
// ---------------------------------------------------------------------------
struct DyadicBox {
    uint64_t a[7]; // interval [a[k] / 2^{d[k]}, (a[k] + 1) / 2^{d[k]}]
    uint8_t d[7];
};

enum class CertStatus {
    ELIMINATED,
    MAX_BOXES_HIT,
    OVERFLOW_GUARD
};

struct CertResult {
    CertStatus status;
    uint64_t boxes_processed;
    uint8_t max_depth_reached;
};

// Exact check of a single 7D dyadic box B for topology `sp`.
// Target 2*area window: [pL / q, pU / q], where q = 9 * R_denom, pL = 2*R_denom - 18, pU = 2*R_denom + 18.
// Returns:
//   -1 : BOX RIGOROUSLY ELIMINATED (at least one triangle's 2*area strictly misses [pL/q, pU/q])
//   -2 : OVERFLOW GUARD triggered (box cannot be safely certified in __int128)
//   0..6 : NOT eliminated -> recommended axis index to bisect next!
static int check_box_exact(
    const ExactSpec& sp,
    const DyadicBox& box,
    i128 pL, i128 pU, i128 q
) {
    // Compute per-axis bit depths and overflow safety check
    int D_x = 0, D_y = 0, sum_aff = 0;
    for (int i = 0; i < sp.n_free; ++i) {
        int off = sp.param_off[sp.free_nodes[i]];
        D_x = std::max(D_x, (int)box.d[off]);
        D_y = std::max(D_y, (int)box.d[off + 1]);
    }
    for (int i = 0; i < sp.n_aff; ++i) {
        int off = sp.param_off[sp.aff_nodes[i]];
        sum_aff += (int)box.d[off];
    }

    // Track per-triangle exclusion status across all 128 corners:
    //   all_below[ti]: true iff for every corner seen so far, (D>0 => q*P < pL*D) && (D==0 => P <= 0)
    //   all_above[ti]: true iff for every corner seen so far, (D>0 => q*P > pU*D) && (D==0 => P >= 0)
    // Plus track whether ANY triangle has a strict sign witness (for exactness when all D==0 impossible)
    bool all_below[9], all_above[9];
    for (int ti = 0; ti < 9; ++ti) { all_below[ti] = true; all_above[ti] = true; }
    int alive_tris = 18; // 9 below + 9 above flags

    // Safe __int128 multiply guard: checks |a * b| < 2^125
    auto mul_safe = [](i128 x, i128 y, i128& out) -> bool {
        i128 ax = (x < 0) ? -x : x;
        i128 ay = (y < 0) ? -y : y;
        if (ax > 0 && ay > ((i128)1 << 124) / ax) return false;
        out = x * y;
        return true;
    };

    bool saw_pos_D = false;

    // Heuristic tracking for dependency-guided bisection (NEVER affects mathematical soundness!):
    // Track whether each triangle's corner spread is still wide relative to the target window.
    bool tri_wide[9] = {};

    if (!sp.is_cyclic) {
        // ---- ACYCLIC EXACT INTEGER PATH ----
        // Compute exact worst-case denominator shift `w_shift[v]` for each node
        int w_shift[MAXN] = {};
        for (int k = 0; k < sp.n_aff; ++k) {
            int v = sp.acyc_node[k];
            int dr = box.d[sp.acyc_p[k]];
            w_shift[v] = std::max(w_shift[sp.acyc_a[k]], w_shift[sp.acyc_b[k]]) + dr;
        }
        int max_ws_tri = 0;
        int tri_ws[9];
        for (int ti = 0; ti < 9; ++ti) {
            tri_ws[ti] = std::max({w_shift[sp.tris[ti][0]], w_shift[sp.tris[ti][1]], w_shift[sp.tris[ti][2]]});
            max_ws_tri = std::max(max_ws_tri, tri_ws[ti]);
        }
        // Safe __int128 bit-budget check (plus dynamic mul_safe on every q*P and pU*D!):
        if (D_x + D_y + 2 * max_ws_tri > 104) return -2;

        // Precompute exact triangle constant thresholds L_thr[ti] = pL * 2^(shift_ti), U_thr[ti] = pU * 2^(shift_ti)
        i128 L_thr[9], U_thr[9];
        for (int ti = 0; ti < 9; ++ti) {
            int sh = D_x + D_y + 2 * tri_ws[ti];
            i128 D_const = (i128)1 << sh;
            if (!mul_safe(pL, D_const, L_thr[ti])) return -2;
            if (!mul_safe(pU, D_const, U_thr[ti])) return -2;
        }

        i128 S_x = (i128)1 << D_x;
        i128 S_y = (i128)1 << D_y;

        auto eval_acyc_corner = [&](int mask, i128 X[MAXN], i128 Y[MAXN]) {
            X[0] = 0;   Y[0] = 0;
            X[1] = S_x; Y[1] = 0;
            X[2] = S_x; Y[2] = S_y;
            X[3] = 0;   Y[3] = S_y;
            for (int i = 0; i < sp.n_free; ++i) {
                int v = sp.free_nodes[i];
                int ox = sp.param_off[v], oy = ox + 1;
                i128 px = (i128)box.a[ox] + ((mask >> ox) & 1);
                i128 py = (i128)box.a[oy] + ((mask >> oy) & 1);
                X[v] = px << (D_x - box.d[ox]);
                Y[v] = py << (D_y - box.d[oy]);
            }
            for (int k = 0; k < sp.n_aff; ++k) {
                int v = sp.acyc_node[k];
                int va = sp.acyc_a[k], vb = sp.acyc_b[k], p_idx = sp.acyc_p[k];
                int dr = box.d[p_idx];
                i128 pr = (i128)box.a[p_idx] + ((mask >> p_idx) & 1);
                i128 om = ((i128)1 << dr) - pr;
                int ws_prev = std::max(w_shift[va], w_shift[vb]);
                i128 Xa = X[va] << (ws_prev - w_shift[va]);
                i128 Ya = Y[va] << (ws_prev - w_shift[va]);
                i128 Xb = X[vb] << (ws_prev - w_shift[vb]);
                i128 Yb = Y[vb] << (ws_prev - w_shift[vb]);
                X[v] = om * Xa + pr * Xb;
                Y[v] = om * Ya + pr * Yb;
            }
        };

        // FAST EXACT PRE-CHECK: triangles depending on <= 4 parameters only have <= 16 distinct corners!
        // Because the triangle's area polynomial is independent of bits outside `tri_dep_mask[ti]`,
        // checking all 2^{popcount} combinations of `tri_dep_mask[ti]` is 100% IDENTICAL to checking all 128 corners!
        bool prechecked[9] = {};
        for (int ord = 0; ord < 9; ++ord) {
            int ti = sp.tri_order[ord];
            int dc = sp.tri_dep_cnt[ti];
            if (dc > 4) break;
            prechecked[ti] = true;
            int dm = sp.tri_dep_mask[ti];
            int bits[7], nb = 0;
            for (int b = 0; b < 7; ++b) if (dm & (1 << b)) bits[nb++] = b;
            int nsub = 1 << nb;
            i128 min_qP = 0, max_qP = 0;
            bool first_c = true;
            for (int sub = 0; sub < nsub; ++sub) {
                int mask = 0;
                for (int j = 0; j < nb; ++j) if (sub & (1 << j)) mask |= (1 << bits[j]);
                i128 X[MAXN], Y[MAXN];
                eval_acyc_corner(mask, X, Y);
                int v0 = sp.tris[ti][0], v1 = sp.tris[ti][1], v2 = sp.tris[ti][2];
                int ws = tri_ws[ti];
                i128 x0 = X[v0] << (ws - w_shift[v0]), y0 = Y[v0] << (ws - w_shift[v0]);
                i128 x1 = X[v1] << (ws - w_shift[v1]), y1 = Y[v1] << (ws - w_shift[v1]);
                i128 x2 = X[v2] << (ws - w_shift[v2]), y2 = Y[v2] << (ws - w_shift[v2]);
                i128 P = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0);
                i128 qP = 0;
                if (!mul_safe(q, P, qP)) return -2;
                if (first_c) { min_qP = max_qP = qP; first_c = false; }
                else { if (qP < min_qP) min_qP = qP; if (qP > max_qP) max_qP = qP; }
                if (all_below[ti] && !(qP < L_thr[ti])) { all_below[ti] = false; --alive_tris; }
                if (all_above[ti] && !(qP > U_thr[ti])) { all_above[ti] = false; --alive_tris; }
            }
            if (all_below[ti] || all_above[ti]) return -1; // RIGOROUSLY ELIMINATED IN <= 16 CORNERS!
            i128 win = U_thr[ti] - L_thr[ti];
            if (max_qP - min_qP > 8 * win) tri_wide[ti] = true;
        }

        // Remaining triangles (dep_cnt >= 5): full 128-corner sweep
        if (alive_tris > 0) {
            i128 min_qP[9], max_qP[9];
            bool init_mm[9] = {};
            for (int mask = 0; mask < 128; ++mask) {
                i128 X[MAXN], Y[MAXN];
                eval_acyc_corner(mask, X, Y);
                for (int ti = 0; ti < 9; ++ti) {
                    if (prechecked[ti]) continue;
                    int v0 = sp.tris[ti][0], v1 = sp.tris[ti][1], v2 = sp.tris[ti][2];
                    int ws = tri_ws[ti];
                    i128 x0 = X[v0] << (ws - w_shift[v0]), y0 = Y[v0] << (ws - w_shift[v0]);
                    i128 x1 = X[v1] << (ws - w_shift[v1]), y1 = Y[v1] << (ws - w_shift[v1]);
                    i128 x2 = X[v2] << (ws - w_shift[v2]), y2 = Y[v2] << (ws - w_shift[v2]);
                    i128 P = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0);
                    i128 qP = 0;
                    if (!mul_safe(q, P, qP)) return -2;
                    if (!init_mm[ti]) { min_qP[ti] = max_qP[ti] = qP; init_mm[ti] = true; }
                    else { if (qP < min_qP[ti]) min_qP[ti] = qP; if (qP > max_qP[ti]) max_qP[ti] = qP; }
                    if (all_below[ti] && !(qP < L_thr[ti])) { all_below[ti] = false; --alive_tris; }
                    if (all_above[ti] && !(qP > U_thr[ti])) { all_above[ti] = false; --alive_tris; }
                }
                if (alive_tris == 0 && mask >= 15) break; // already falsified all flags + got spread sample
            }
            if (alive_tris > 0) return -1; // RIGOROUSLY ELIMINATED!
            for (int ti = 0; ti < 9; ++ti) {
                if (!prechecked[ti] && init_mm[ti]) {
                    i128 win = U_thr[ti] - L_thr[ti];
                    if (max_qP[ti] - min_qP[ti] > 8 * win) tri_wide[ti] = true;
                }
            }
        }
    } else {
        // ---- CYCLIC EXACT SCHUR-COMPLEMENT BAREISS INTEGER PATH ----
        if (sum_aff + D_x + D_y > 86) return -2;

        int m = sp.n_aff;
        i128 S_x = (i128)1 << D_x;
        i128 S_y = (i128)1 << D_y;

        for (int mask = 0; mask < 128; ++mask) {
            i128 cx[MAXN], cy[MAXN];
            cx[0] = 0;   cy[0] = 0;
            cx[1] = S_x; cy[1] = 0;
            cx[2] = S_x; cy[2] = S_y;
            cx[3] = 0;   cy[3] = S_y;
            for (int i = 0; i < sp.n_free; ++i) {
                int v = sp.free_nodes[i];
                int ox = sp.param_off[v], oy = ox + 1;
                i128 px = (i128)box.a[ox] + ((mask >> ox) & 1);
                i128 py = (i128)box.a[oy] + ((mask >> oy) & 1);
                cx[v] = px << (D_x - box.d[ox]);
                cy[v] = py << (D_y - box.d[oy]);
            }

            // Build integer matrix A (m x m) and anchor RHS (Bx, By, B1)
            i128 A_base[11][11] = {};
            i128 Bx[MAXN] = {}, By[MAXN] = {}, B1[MAXN] = {};
            for (int r = 0; r < m; ++r) {
                int v = sp.aff_nodes[r];
                int p_idx = sp.param_off[v];
                int dr = box.d[p_idx];
                i128 s_r = (i128)1 << dr;
                i128 pr = (i128)box.a[p_idx] + ((mask >> p_idx) & 1);
                i128 om = s_r - pr;
                A_base[r][r] = s_r;
                int pa = sp.aff_pos[sp.a[v]], pb = sp.aff_pos[sp.b[v]];
                if (pa >= 0) A_base[r][pa] -= om;
                else { Bx[r] += om * cx[sp.a[v]]; By[r] += om * cy[sp.a[v]]; B1[r] += om; }
                if (pb >= 0) A_base[r][pb] -= pr;
                else { Bx[r] += pr * cx[sp.b[v]]; By[r] += pr * cy[sp.b[v]]; B1[r] += pr; }
            }

            i128 A_copy[11][11];
            for (int r = 0; r < m; ++r) for (int c = 0; c < m; ++c) A_copy[r][c] = A_base[r][c];
            i128 D_val = 0;
            if (!bareiss_det_i128(m, A_copy, D_val)) return -2;
            if (D_val < 0) return -2;
            if (D_val > 0) saw_pos_D = true;

            if (D_val > (((i128)1 << 120) >> (D_x + D_y))) return -2;
            i128 D_scaled = D_val << (D_x + D_y);
            i128 L_thr = 0, U_thr = 0;
            if (!mul_safe(pL, D_scaled, L_thr) || !mul_safe(pU, D_scaled, U_thr)) return -2;

            for (int ti = 0; ti < 9; ++ti) {
                if (!all_below[ti] && !all_above[ti]) continue;
                int sz = m + 3;
                i128 S[11][11] = {};
                for (int r = 0; r < m; ++r) {
                    for (int c = 0; c < m; ++c) S[r][c] = A_base[r][c];
                    S[r][m]     = -Bx[r];
                    S[r][m + 1] = -By[r];
                    S[r][m + 2] = -B1[r];
                }
                for (int k = 0; k < 3; ++k) {
                    int v = sp.tris[ti][k];
                    int pv = sp.aff_pos[v];
                    if (pv >= 0) {
                        S[m + k][pv] = 1;
                    } else {
                        S[m + k][m]     = cx[v];
                        S[m + k][m + 1] = cy[v];
                        S[m + k][m + 2] = 1;
                    }
                }
                i128 P_val = 0;
                if (!bareiss_det_i128(sz, S, P_val)) return -2;
                if (D_val > 0) {
                    i128 qP = 0;
                    if (!mul_safe(q, P_val, qP)) return -2;
                    if (all_below[ti] && !(qP < L_thr)) { all_below[ti] = false; --alive_tris; }
                    if (all_above[ti] && !(qP > U_thr)) { all_above[ti] = false; --alive_tris; }
                    i128 win = U_thr - L_thr;
                    if (qP < L_thr - 4 * win || qP > U_thr + 4 * win) tri_wide[ti] = true;
                } else {
                    if (all_below[ti] && !(P_val <= 0)) { all_below[ti] = false; --alive_tris; }
                    if (all_above[ti] && !(P_val >= 0)) { all_above[ti] = false; --alive_tris; }
                }
            }
            if (alive_tris == 0) break;
        }
        if (alive_tris > 0 && saw_pos_D) return -1; // RIGOROUSLY ELIMINATED!
    }

    // Smart dependency-guided bisection axis selection (heuristic ONLY — never affects soundness!):
    // Pin lowest-dependency unpinned triangles up to 3 bits ahead of min_d (balanced, never causes premature overflow!).
    int min_d = box.d[0];
    for (int k = 1; k < 7; ++k) if (box.d[k] < min_d) min_d = box.d[k];
    int cap_d = min_d + 3;

    for (int ord = 0; ord < 9; ++ord) {
        int ti = sp.tri_order[ord];
        if (!tri_wide[ti]) continue;
        int dm = sp.tri_dep_mask[ti];
        int best_ax = -1;
        for (int k = 0; k < 7; ++k) {
            if (!(dm & (1 << k))) continue;
            if (box.d[k] > cap_d) continue;
            if (best_ax < 0 || box.d[k] < box.d[best_ax]) best_ax = k;
        }
        if (best_ax >= 0) return best_ax;
    }

    // Fallback: globally longest coordinate axis (smallest depth d[k])
    int best_axis = 0;
    for (int k = 1; k < 7; ++k) {
        if (box.d[k] < box.d[best_axis]) best_axis = k;
    }
    return best_axis;
}

static CertResult prove_case_exact(
    const ExactSpec& sp,
    int64_t R_denom,
    uint64_t max_boxes
) {
    // Exact tight rational window for 2*area when sum_{i=1}^9 a_i = 1 and max(a_i) - min(a_i) <= 1/R_denom:
    //   1 = a_i + sum_{j!=i} a_j <= 9*a_i + 8*R  =>  a_i >= (1 - 8*R)/9
    //   1 = a_i + sum_{j!=i} a_j >= 9*a_i - 8*R  =>  a_i <= (1 + 8*R)/9
    //   2*a_i in [(2*R_denom - 16) / (9*R_denom), (2*R_denom + 16) / (9*R_denom)]
    i128 q  = (i128)9 * (i128)R_denom;
    i128 pL = (i128)2 * (i128)R_denom - (i128)16;
    i128 pU = (i128)2 * (i128)R_denom + (i128)16;

    std::vector<DyadicBox> stack;
    stack.reserve(256);
    DyadicBox root = {};
    stack.push_back(root);

    uint64_t processed = 0;
    uint8_t max_d = 0;

    while (!stack.empty()) {
        if (processed >= max_boxes) {
            return {CertStatus::MAX_BOXES_HIT, processed, max_d};
        }
        DyadicBox cur = stack.back();
        stack.pop_back();
        ++processed;

        int res = check_box_exact(sp, cur, pL, pU, q);
        if (res == -1) continue; // RIGOROUSLY ELIMINATED!
        if (res == -2) return {CertStatus::OVERFLOW_GUARD, processed, max_d};

        // Explicit 64-bit dyadic coordinate overflow guard (safe up to depth 62!)
        if (cur.d[res] >= 62) return {CertStatus::OVERFLOW_GUARD, processed, max_d};

        // Bisect along axis `res`
        DyadicBox left = cur, right = cur;
        left.a[res]  = cur.a[res] * 2;
        right.a[res] = cur.a[res] * 2 + 1;
        left.d[res]  = cur.d[res] + 1;
        right.d[res] = cur.d[res] + 1;
        if (left.d[res] > max_d) max_d = left.d[res];
        stack.push_back(right);
        stack.push_back(left);
    }
    return {CertStatus::ELIMINATED, processed, max_d};
}

// ---------------------------------------------------------------------------
// D4 Hash + Planar Graph -> ExactSpec Extraction (same exact enumeration!)
// ---------------------------------------------------------------------------
static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static uint64_t spec_hash_d4(const ExactSpec& sp) {
    static constexpr int d4[8][4] = {
        {0, 1, 2, 3}, {1, 2, 3, 0}, {2, 3, 0, 1}, {3, 0, 1, 2},
        {1, 0, 3, 2}, {3, 2, 1, 0}, {0, 3, 2, 1}, {2, 1, 0, 3}
    };
    uint64_t best = UINT64_MAX;
    uint64_t lbl[MAXN], nlbl[MAXN], tri_h[9];
    for (int sym = 0; sym < 8; ++sym) {
        for (int i = 0; i < 4; ++i) lbl[i] = splitmix64(100 + d4[sym][i]);
        for (int i = 4; i < sp.n_nodes; ++i) lbl[i] = splitmix64(200 + sp.kind[i]);
        for (int it = 0; it < 3; ++it) {
            uint64_t acc[MAXN] = {};
            for (int ti = 0; ti < 9; ++ti) {
                uint64_t a0 = lbl[sp.tris[ti][0]], a1 = lbl[sp.tris[ti][1]], a2 = lbl[sp.tris[ti][2]];
                uint64_t th = splitmix64(a0 ^ a1 ^ a2) + splitmix64(a0 + a1 + a2);
                acc[sp.tris[ti][0]] += th; acc[sp.tris[ti][1]] += th; acc[sp.tris[ti][2]] += th;
            }
            for (int i = 0; i < 4; ++i) nlbl[i] = lbl[i];
            for (int i = 4; i < sp.n_nodes; ++i) {
                uint64_t x = splitmix64(lbl[i] ^ acc[i]);
                if (sp.kind[i] == 2) {
                    uint64_t ea = lbl[sp.a[i]], eb = lbl[sp.b[i]];
                    x = splitmix64(x ^ (ea + eb) ^ (ea * eb));
                }
                nlbl[i] = x;
            }
            for (int i = 0; i < sp.n_nodes; ++i) lbl[i] = nlbl[i];
        }
        for (int ti = 0; ti < 9; ++ti) {
            uint64_t a0 = lbl[sp.tris[ti][0]], a1 = lbl[sp.tris[ti][1]], a2 = lbl[sp.tris[ti][2]];
            tri_h[ti] = splitmix64(a0 ^ a1 ^ a2) ^ splitmix64(a0 + a1 + a2);
        }
        std::sort(tri_h, tri_h + 9);
        uint64_t h = splitmix64((uint64_t)sp.n_nodes * 13 + (sp.is_cyclic ? 1 : 0));
        for (int ti = 0; ti < 9; ++ti) h = splitmix64(h ^ tri_h[ti]);
        if (h < best) best = h;
    }
    return best;
}

struct BoundedFace { int len; int v[12]; };
static bool extract_bounded_faces(
    int N, int B, const std::vector<std::vector<int>>& adj,
    std::vector<BoundedFace>& faces, int expected_faces
) {
    bool vis[MAXN][MAXN] = {};
    for (int i = 0; i < B; ++i) vis[(i + 1) % B][i] = true;
    faces.clear();
    for (int u0 = 0; u0 < N; ++u0) for (int v0 : adj[u0]) {
        if (vis[u0][v0]) continue;
        BoundedFace f; f.len = 0; bool in_face[MAXN] = {};
        int u = u0, v = v0;
        while (true) {
            if (vis[u][v]) return false;
            vis[u][v] = true;
            if (f.len >= 12 || in_face[u]) return false;
            in_face[u] = true; f.v[f.len++] = u;
            const auto& av = adj[v]; int dv = (int)av.size(), pos = -1;
            for (int k = 0; k < dv; ++k) if (av[k] == u) { pos = k; break; }
            if (pos < 0) return false;
            int w = av[(pos + dv - 1) % dv]; u = v; v = w;
            if (u == u0 && v == v0) break;
        }
        if (f.len < 3) return false;
        faces.push_back(f);
        if ((int)faces.size() > expected_faces) return false;
    }
    return (int)faces.size() == expected_faces;
}

struct CaseRecord {
    int N, B, t, j, tri_idx;
    ExactSpec sp;
    CertResult res;
};

static std::string case_to_json(const CaseRecord& c, int cid) {
    std::ostringstream oss;
    const char* st = (c.res.status == CertStatus::ELIMINATED) ? "ELIMINATED"
                   : (c.res.status == CertStatus::MAX_BOXES_HIT ? "MAX_BOXES_HIT" : "OVERFLOW_GUARD");
    oss << "{\"id\":" << cid << ",\"N\":" << c.N << ",\"B\":" << c.B << ",\"t\":" << c.t << ",\"j\":" << c.j
        << ",\"tri_idx\":" << c.tri_idx << ",\"is_cyclic\":" << (c.sp.is_cyclic ? "true" : "false")
        << ",\"status\":\"" << st << "\",\"boxes\":" << c.res.boxes_processed
        << ",\"max_depth\":" << (int)c.res.max_depth_reached << ",\"nodes\":[";
    for (int i = 0; i < c.sp.n_nodes; ++i) {
        if (i) oss << ",";
        const char* kd = (c.sp.kind[i] == 0) ? "corner" : ((c.sp.kind[i] == 1) ? "free" : "aff");
        oss << "{\"kind\":\"" << kd << "\",\"a\":" << c.sp.a[i] << ",\"b\":" << c.sp.b[i] << "}";
    }
    oss << "],\"triangles\":[";
    for (int i = 0; i < 9; ++i) {
        if (i) oss << ",";
        oss << "[" << c.sp.tris[i][0] << "," << c.sp.tris[i][1] << "," << c.sp.tris[i][2] << "]";
    }
    oss << "]}";
    return oss.str();
}

int main(int argc, char** argv) {
    if (argc < 6) {
        std::cerr << "Usage: prove_interval_n9 <N> <threads> <R_denom> <max_boxes> <out_jsonl> [B_min] [B_max] [compact_0_or_1]\n";
        return 1;
    }
    int N = std::stoi(argv[1]);
    int n_threads = std::stoi(argv[2]);
    int64_t R_denom = std::stoll(argv[3]);
    uint64_t max_boxes = std::stoull(argv[4]);
    std::string out_path = argv[5];
    int j = 11 - N;
    int B_lo = 4, B_hi = 11 - 2 * j;
    int B_min = (argc >= 7) ? std::max(B_lo, std::stoi(argv[6])) : B_lo;
    int B_max = (argc >= 8) ? std::min(B_hi, std::stoi(argv[7])) : B_hi;
    int compact_mode = (argc >= 9) ? std::stoi(argv[8]) : 0;

    auto t0 = std::chrono::steady_clock::now();
    auto tris = enumerate_triangulations(N + 1);
    std::cout << "=== EXACT 128-BIT INTEGER 7D INTERVAL PROOF: N=" << N << " (j=" << j
              << ", B in [" << B_min << "," << B_max << "]) ===\n"
              << "OEIS A000109 V=" << (N + 1) << " graphs: " << tris.size()
              << " | Threshold R <= 1/" << R_denom
              << " | max_boxes=" << max_boxes << " | threads=" << n_threads << std::endl;

    // Step A: Enumerate ALL unique ExactSpec cases using hash-bucket + EXACT bijection isomorphism check
    // (ZERO false collisions are mathematically possible!).
    std::vector<CaseRecord> cases;
    std::unordered_map<uint64_t, std::vector<ExactSpec>> hash_buckets;

    auto is_exact_isomorphic = [](const ExactSpec& A, const ExactSpec& B) -> bool {
        if (A.n_nodes != B.n_nodes || A.is_cyclic != B.is_cyclic || A.n_aff != B.n_aff) return false;
        // Quick multiset check on node degrees & kinds
        // For full exact isomorphism on N <= 11, check backtracking mapping p: A -> B with corners mapped via D4!
        static constexpr int d4[8][4] = {
            {0, 1, 2, 3}, {1, 2, 3, 0}, {2, 3, 0, 1}, {3, 0, 1, 2},
            {1, 0, 3, 2}, {3, 2, 1, 0}, {0, 3, 2, 1}, {2, 1, 0, 3}
        };
        int N = A.n_nodes;
        // Precompute triangle incidence masks in B (unordered triples, because reflection flips orientation!)
        bool has_tri_B[MAXN][MAXN][MAXN] = {};
        for (int ti = 0; ti < 9; ++ti) {
            int x = B.tris[ti][0], y = B.tris[ti][1], z = B.tris[ti][2];
            int arr[3] = {x, y, z}; std::sort(arr, arr + 3);
            has_tri_B[arr[0]][arr[1]][arr[2]] = true;
        }
        int degA[MAXN] = {}, degB[MAXN] = {};
        for (int ti = 0; ti < 9; ++ti) for (int k = 0; k < 3; ++k) { degA[A.tris[ti][k]]++; degB[B.tris[ti][k]]++; }

        int perm[MAXN]; bool used[MAXN];
        for (int sym = 0; sym < 8; ++sym) {
            std::fill(perm, perm + N, -1);
            std::fill(used, used + N, false);
            bool ok = true;
            for (int c = 0; c < 4; ++c) {
                int bc = d4[sym][c];
                if (degA[c] != degB[bc]) { ok = false; break; }
                perm[c] = bc; used[bc] = true;
            }
            if (!ok) continue;

            auto bt = [&](auto&& self, int idx) -> bool {
                if (idx == N) {
                    // Verify all affine endpoints & all 9 triangles match!
                    for (int i = 4; i < N; ++i) {
                        if (A.kind[i] == 2) {
                            int bi = perm[i];
                            int pa = perm[A.a[i]], pb = perm[A.b[i]];
                            if (!((B.a[bi] == pa && B.b[bi] == pb) || (B.a[bi] == pb && B.b[bi] == pa))) return false;
                        }
                    }
                    for (int ti = 0; ti < 9; ++ti) {
                        int arr[3] = {perm[A.tris[ti][0]], perm[A.tris[ti][1]], perm[A.tris[ti][2]]};
                        std::sort(arr, arr + 3);
                        if (!has_tri_B[arr[0]][arr[1]][arr[2]]) return false;
                    }
                    return true;
                }
                for (int bv = 4; bv < N; ++bv) {
                    if (used[bv] || A.kind[idx] != B.kind[bv] || degA[idx] != degB[bv]) continue;
                    perm[idx] = bv; used[bv] = true;
                    if (self(self, idx + 1)) return true;
                    used[bv] = false; perm[idx] = -1;
                }
                return false;
            };
            if (bt(bt, 4)) return true;
        }
        return false;
    };

    uint64_t diag_pruned = 0, deg_pruned = 0, iso_pruned = 0;

    for (int tri_idx = 0; tri_idx < (int)tris.size(); ++tri_idx) {
        const auto& gplus = tris[tri_idx];
        int V = N + 1, max_bt = 7 - 2 * j;
        for (int apex = 0; apex < V; ++apex) {
            int B = (int)gplus.adj[apex].size();
            if (B < B_min || B > B_max) continue;
            int b = B - 4, t = max_bt - b;
            if (t < 0) continue;

            int old_to_new[MAXN + 1]; std::fill(old_to_new, old_to_new + V, -1);
            const auto& a_ap = gplus.adj[apex];
            for (int i = 0; i < B; ++i) old_to_new[a_ap[B - 1 - i]] = i;
            int nxt_id = B;
            for (int ov = 0; ov < V; ++ov) if (ov != apex && old_to_new[ov] == -1) old_to_new[ov] = nxt_id++;

            std::vector<std::vector<int>> adj(N);
            std::vector<std::pair<int, int>> int_edges;
            bool is_bd_edge[MAXN][MAXN] = {};
            for (int i = 0; i < B; ++i) { is_bd_edge[i][(i + 1) % B] = is_bd_edge[(i + 1) % B][i] = true; }
            for (int ov = 0; ov < V; ++ov) {
                if (ov == apex) continue;
                int u = old_to_new[ov];
                for (int onb : gplus.adj[ov]) {
                    if (onb == apex) continue;
                    int v = old_to_new[onb];
                    adj[u].push_back(v);
                    if (u < v && !is_bd_edge[u][v]) int_edges.emplace_back(u, v);
                }
            }
            int deg[MAXN], deg2_bd = 0; bool ok_deg = true;
            for (int u = 0; u < N; ++u) deg[u] = (int)adj[u].size();
            for (int u = 0; u < B; ++u) if (deg[u] == 2) ++deg2_bd;
            for (int u = B; u < N; ++u) if (deg[u] < 3) ok_deg = false;
            int E_int = (int)int_edges.size();
            if (!ok_deg || deg2_bd > 4 || E_int < t) continue;

            auto on_skeleton = [&](const std::vector<std::vector<int>>& cur_adj, const int cur_deg[MAXN]) {
                std::vector<BoundedFace> faces;
                if (!extract_bounded_faces(N, B, cur_adj, faces, 9)) return;
                int extra_sum = 0;
                for (const auto& f : faces) {
                    int need = f.len - 3; extra_sum += need;
                    if (need > 0) {
                        int ci = 0; for (int k = 0; k < f.len; ++k) if (f.v[k] >= B) ++ci;
                        if (ci < need) return;
                    }
                }
                if (extra_sum != t) return;

                int face_t_mask[9] = {}; bool t_used[MAXN] = {};
                auto on_t_assigned = [&]() {
                    int f_corners[9][3], t_pa[MAXN], t_pb[MAXN];
                    std::fill(t_pa, t_pa + N, -1); std::fill(t_pb, t_pb + N, -1);
                    for (int fi = 0; fi < 9; ++fi) {
                        const auto& f = faces[fi]; int c_pos[3], nc = 0;
                        for (int k = 0; k < f.len; ++k) if (!(face_t_mask[fi] & (1 << k))) c_pos[nc++] = k;
                        if (nc != 3) return;
                        f_corners[fi][0] = f.v[c_pos[0]]; f_corners[fi][1] = f.v[c_pos[1]]; f_corners[fi][2] = f.v[c_pos[2]];
                        for (int s = 0; s < 3; ++s) {
                            int p_s = c_pos[s], p_e = c_pos[(s + 1) % 3], prev_v = f.v[p_s], end_v = f.v[p_e];
                            int pos = (p_s + 1) % f.len;
                            while (pos != p_e) {
                                int tv = f.v[pos]; t_pa[tv] = prev_v; t_pb[tv] = end_v; prev_v = tv;
                                pos = (pos + 1) % f.len;
                            }
                        }
                    }
                    int req_mask = 0, req_cnt = 0;
                    for (int u = 0; u < B; ++u) if (cur_deg[u] == 2) { req_mask |= (1 << u); ++req_cnt; }
                    if (req_cnt > 4) return;

                    for (int c0 = 0; c0 < B; ++c0)
                    for (int c1 = c0 + 1; c1 < B; ++c1)
                    for (int c2 = c1 + 1; c2 < B; ++c2)
                    for (int c3 = c2 + 1; c3 < B; ++c3) {
                        int cmask = (1 << c0) | (1 << c1) | (1 << c2) | (1 << c3);
                        if ((cmask & req_mask) != req_mask) continue;
                        int cs[4] = {c0, c1, c2, c3}, side_mask[4] = {};
                        for (int s = 0; s < 4; ++s) {
                            int p = cs[s];
                            while (true) { side_mask[s] |= (1 << p); if (p == cs[(s + 1) % 4]) break; p = (p + 1) % B; }
                        }
                        bool deg_tri = false;
                        for (int fi = 0; fi < 9; ++fi) {
                            int a0 = f_corners[fi][0], a1 = f_corners[fi][1], a2 = f_corners[fi][2];
                            if (a0 < B && a1 < B && a2 < B) {
                                int fm = (1 << a0) | (1 << a1) | (1 << a2);
                                for (int s = 0; s < 4; ++s) if ((fm & side_mask[s]) == fm) { deg_tri = true; break; }
                                if (deg_tri) break;
                            }
                        }
                        if (deg_tri) { ++deg_pruned; continue; }

                        // Full diagonal forces k vs 9-k split of area 1/2 -> R >= |1/(2k) - 1/(2(9-k))| >= 1/40!
                        if (R_denom > 40) {
                            bool has_diag = false;
                            for (int nb : cur_adj[c0]) if (nb == c2) has_diag = true;
                            if (!has_diag) for (int nb : cur_adj[c1]) if (nb == c3) has_diag = true;
                            if (has_diag) { ++diag_pruned; continue; }
                        }

                        int map_v[MAXN]; std::fill(map_v, map_v + N, -1);
                        map_v[c0] = 0; map_v[c1] = 1; map_v[c2] = 2; map_v[c3] = 3;
                        int nxt = 4; for (int u = 0; u < N; ++u) if (map_v[u] == -1) map_v[u] = nxt++;
                        ExactSpec sp; sp.n_nodes = N;
                        for (int i = 0; i < 4; ++i) { sp.kind[i] = 0; sp.a[i] = -1; sp.b[i] = -1; }
                        for (int s = 0; s < 4; ++s) {
                            int p_s = cs[s], p_e = cs[(s + 1) % 4], prev_nv = map_v[p_s], end_nv = map_v[p_e];
                            int p = (p_s + 1) % B;
                            while (p != p_e) {
                                int nv = map_v[p]; sp.kind[nv] = 2; sp.a[nv] = prev_nv; sp.b[nv] = end_nv;
                                prev_nv = nv; p = (p + 1) % B;
                            }
                        }
                        for (int u = B; u < N; ++u) {
                            int nv = map_v[u];
                            if (t_used[u]) { sp.kind[nv] = 2; sp.a[nv] = map_v[t_pa[u]]; sp.b[nv] = map_v[t_pb[u]]; }
                            else { sp.kind[nv] = 1; sp.a[nv] = -1; sp.b[nv] = -1; }
                        }
                        for (int fi = 0; fi < 9; ++fi) {
                            sp.tris[fi][0] = map_v[f_corners[fi][0]];
                            sp.tris[fi][1] = map_v[f_corners[fi][1]];
                            sp.tris[fi][2] = map_v[f_corners[fi][2]];
                        }
                        if (!sp.finalize()) continue;

                        // 100% EXACT isomorphism deduplication (hash bucket + exact bijection check!)
                        uint64_t h = spec_hash_d4(sp);
                        auto& bucket = hash_buckets[h];
                        bool dup = false;
                        for (const auto& prev : bucket) {
                            if (is_exact_isomorphic(sp, prev)) { dup = true; break; }
                        }
                        if (dup) { ++iso_pruned; continue; }
                        bucket.push_back(sp);

                        CaseRecord cr;
                        cr.N = N; cr.B = B; cr.t = t; cr.j = j; cr.tri_idx = tri_idx;
                        cr.sp = sp;
                        cases.push_back(cr);
                    }
                };
                auto assign_face = [&](auto&& self, int fi) -> void {
                    if (fi == 9) { on_t_assigned(); return; }
                    const auto& f = faces[fi]; int need = f.len - 3;
                    if (need == 0) { face_t_mask[fi] = 0; self(self, fi + 1); return; }
                    int cand[12], nc = 0;
                    for (int k = 0; k < f.len; ++k) { int v = f.v[k]; if (v >= B && !t_used[v]) cand[nc++] = k; }
                    if (nc < need) return;
                    auto pick = [&](auto&& ps, int idx, int left, int mask) -> void {
                        if (left == 0) { face_t_mask[fi] = mask; self(self, fi + 1); return; }
                        if (nc - idx < left) return;
                        for (int c = idx; c <= nc - left; ++c) {
                            int k = cand[c], v = f.v[k]; t_used[v] = true;
                            ps(ps, c + 1, left - 1, mask | (1 << k));
                            t_used[v] = false;
                        }
                    };
                    pick(pick, 0, need, 0);
                };
                assign_face(assign_face, 0);
            };

            std::vector<std::vector<int>> cur_adj = adj;
            int cur_deg[MAXN]; for (int u = 0; u < N; ++u) cur_deg[u] = deg[u];
            auto remove_edges = [&](auto&& self, int e_idx, int left, int cd2) -> void {
                if (left == 0) { on_skeleton(cur_adj, cur_deg); return; }
                if (E_int - e_idx < left) return;
                for (int ei = e_idx; ei <= E_int - left; ++ei) {
                    int u = int_edges[ei].first, v = int_edges[ei].second;
                    if (u >= B && cur_deg[u] <= 3) continue;
                    if (v >= B && cur_deg[v] <= 3) continue;
                    if (u < B && cur_deg[u] <= 2) continue;
                    if (v < B && cur_deg[v] <= 2) continue;
                    int add = ((u < B && cur_deg[u] == 3) ? 1 : 0) + ((v < B && cur_deg[v] == 3) ? 1 : 0);
                    if (cd2 + add > 4) continue;
                    auto& au = cur_adj[u]; auto& av = cur_adj[v];
                    auto iu = std::find(au.begin(), au.end(), v), iv = std::find(av.begin(), av.end(), u);
                    int pu = (int)(iu - au.begin()), pv = (int)(iv - av.begin());
                    au.erase(iu); av.erase(iv); cur_deg[u]--; cur_deg[v]--;
                    self(self, ei + 1, left - 1, cd2 + add);
                    au.insert(au.begin() + pu, v); av.insert(av.begin() + pv, u); cur_deg[u]++; cur_deg[v]++;
                }
            };
            remove_edges(remove_edges, 0, t, deg2_bd);
        }
    }

    auto t_enum = std::chrono::steady_clock::now();
    std::cout << "Exact-isomorphism unique cases to certify: " << cases.size()
              << " (diag_pruned=" << diag_pruned << ", deg_pruned=" << deg_pruned
              << ", exact_iso_pruned=" << iso_pruned << ") in "
              << std::fixed << std::setprecision(2)
              << std::chrono::duration<double>(t_enum - t0).count() << "s" << std::endl;

    // Step B: Parallel Exact 128-bit Integer 7D Interval Elimination
    std::atomic<size_t> next_i{0}, done_i{0}, elim_cnt{0}, maxbox_cnt{0}, ovf_cnt{0};
    std::atomic<uint64_t> total_boxes{0};
    std::mutex print_mtx;
    std::vector<std::thread> workers;

    for (int tid = 0; tid < n_threads; ++tid) {
        workers.emplace_back([&]() {
            while (true) {
                size_t i = next_i.fetch_add(1);
                if (i >= cases.size()) break;
                CertResult r = prove_case_exact(cases[i].sp, R_denom, max_boxes);
                cases[i].res = r;
                total_boxes.fetch_add(r.boxes_processed);
                if (r.status == CertStatus::ELIMINATED) elim_cnt.fetch_add(1);
                else if (r.status == CertStatus::MAX_BOXES_HIT) maxbox_cnt.fetch_add(1);
                else ovf_cnt.fetch_add(1);

                size_t dc = done_i.fetch_add(1) + 1;
                if (dc % std::max<size_t>(1, cases.size() / 10) == 0 || dc == cases.size()) {
                    std::lock_guard<std::mutex> lk(print_mtx);
                    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_enum).count();
                    std::cout << "  [" << dc << "/" << cases.size() << "] " << std::fixed << std::setprecision(1) << el
                              << "s | elim=" << elim_cnt.load() << " maxbox=" << maxbox_cnt.load()
                              << " ovf=" << ovf_cnt.load() << " | boxes=" << total_boxes.load() << std::endl;
                }
            }
        });
    }
    for (auto& th : workers) th.join();

    // Write certificate log:
    //   compact_mode == 0: write 100% of cases (for small/medium layers)
    //   compact_mode == 1: write ALL unresolved cases + top-30 hardest + up to 50 cyclic + stride sample (~100 cases)
    std::ofstream ofs(out_path);
    if (compact_mode == 0) {
        for (size_t i = 0; i < cases.size(); ++i) {
            ofs << case_to_json(cases[i], (int)i) << "\n";
        }
    } else {
        std::vector<size_t> idx_by_boxes(cases.size());
        for (size_t i = 0; i < cases.size(); ++i) idx_by_boxes[i] = i;
        std::partial_sort(idx_by_boxes.begin(),
                          idx_by_boxes.begin() + std::min<size_t>(30, cases.size()),
                          idx_by_boxes.end(),
                          [&](size_t a, size_t b) { return cases[a].res.boxes_processed > cases[b].res.boxes_processed; });
        std::vector<uint8_t> keep(cases.size(), 0);
        for (size_t k = 0; k < std::min<size_t>(30, cases.size()); ++k) keep[idx_by_boxes[k]] = 1;
        size_t cyc_kept = 0;
        size_t stride = std::max<size_t>(1, cases.size() / 60);
        for (size_t i = 0; i < cases.size(); ++i) {
            if (cases[i].res.status != CertStatus::ELIMINATED) keep[i] = 1;
            else if (cases[i].sp.is_cyclic && cyc_kept < 50) { keep[i] = 1; ++cyc_kept; }
            else if (i % stride == 0) keep[i] = 1;
        }
        for (size_t i = 0; i < cases.size(); ++i) {
            if (keep[i]) ofs << case_to_json(cases[i], (int)i) << "\n";
        }
    }
    ofs.close();

    double tot_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "\n=== PROOF RESULT N=" << N << " (R <= 1/" << R_denom << ") in " << std::setprecision(2) << tot_s << "s ===\n"
              << "  Total exact-unique cases : " << cases.size() << "\n"
              << "  ELIMINATED (certified)   : " << elim_cnt.load() << "\n"
              << "  MAX_BOXES_HIT            : " << maxbox_cnt.load() << "\n"
              << "  OVERFLOW_GUARD           : " << ovf_cnt.load() << "\n"
              << "  Total exact 7D boxes     : " << total_boxes.load() << "\n";
    if (elim_cnt.load() == cases.size()) {
        std::cout << "  >>> Q.E.D.: 100% OF LAYER N=" << N << " (B in [" << B_min << "," << B_max
                  << "]) RIGOROUSLY EXCLUDED FOR R <= 1/" << R_denom << "! <<<\n";
    }
    return 0;
}
