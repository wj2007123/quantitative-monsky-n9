// Exhaustive C++ planar skeleton enumerator & 7-parameter Levenberg-Marquardt screener
// for the Quantitative Monsky Problem (n = 9 triangles, N in {8, 9, 10, 11}).
//
// Usage:
//   search_n9_exhaustive.exe <N> <threads> <starts> <out_jsonl> [B_min] [B_max] [report_thresh]
//
// Architecture:
//   1. Enumerates 100% of simple 3-connected maximal planar graphs on V = N + 1 vertices
//      (verified exact against OEIS A000109: 50, 233, 1249, 7595).
//   2. Parallelizes across maximal planar graphs on `threads` worker threads:
//      - Picks exterior apex v_inf of degree B in [B_min, B_max], setting b = B - 4, t = 7 - 2j - b.
//      - Removes all valid t-subsets of interior edges forming 9 simple bounded faces
//        (keeping deg(interior) >= 3, at most 4 deg-2 boundary nodes, and |F cap V_int| >= |F| - 3).
//      - Assigns pairwise-disjoint straight-angle T-nodes of size |F| - 3 to each face F.
//      - Assigns 4 square corners (including all deg-2 boundary nodes), wires affine chains
//        (including cyclic T-junctions!), filters trivial forced-zero/full-diagonal cases,
//        and deduplicates via D4-invariant structural hash.
//      - Screens every unique topology with stack-allocated multi-start damped Gauss-Newton / LM
//        minimizing sum_i (a_i(u) - 1/9)^2 (+ negative-area barrier for j >= 1).
//      - Exports every valid topology with range < report_thresh to JSONL for Python TR-SLP
//        and ZERO-CHEATING exact rational/algebraic certification!

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>

static constexpr int MAXN = 12; // max skeleton nodes N <= 11 (+1 apex = 12)

// ---------------------------------------------------------------------------
// Step 1: Exact OEIS A000109 maximal planar graph enumerator
// ---------------------------------------------------------------------------
struct PlanarTri {
    int V;
    std::vector<std::vector<int>> adj; // CCW cyclic neighbor lists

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
        PlanarTri g;
        g.V = V;
        g.adj.resize(V);
        if (V == 4) {
            g.adj[0] = {1, 2, 3};
            g.adj[1] = {0, 3, 2};
            g.adj[2] = {0, 1, 3};
            g.adj[3] = {0, 2, 1};
            return g;
        }
        int m = V - 2;
        for (int i = 0; i < m; ++i) g.adj[0].push_back(2 + i);
        for (int i = m - 1; i >= 0; --i) g.adj[1].push_back(2 + i);
        for (int i = 0; i < m; ++i) {
            int cur = 2 + i;
            int nxt = 2 + ((i + 1) % m);
            int prv = 2 + ((i + m - 1) % m);
            g.adj[cur] = {nxt, 0, prv, 1};
        }
        return g;
    }

    bool flip_edge(int u, int v, PlanarTri& out) const {
        int pu = pos_in(u, v);
        int du = (int)adj[u].size();
        int a = adj[u][(pu + du - 1) % du];
        int b = adj[u][(pu + 1) % du];
        if (a == b || has_edge(a, b) || du <= 3 || (int)adj[v].size() <= 3) return false;
        out = *this;
        out.adj[u].erase(out.adj[u].begin() + pu);
        int pv = out.pos_in(v, u);
        out.adj[v].erase(out.adj[v].begin() + pv);
        int pa_v = out.pos_in(a, v);
        int da = (int)out.adj[a].size();
        if (out.adj[a][(pa_v + 1) % da] != u) return false;
        out.adj[a].insert(out.adj[a].begin() + pa_v + 1, b);
        int pb_u = out.pos_in(b, u);
        int db = (int)out.adj[b].size();
        if (out.adj[b][(pb_u + 1) % db] != v) return false;
        out.adj[b].insert(out.adj[b].begin() + pb_u + 1, a);
        return true;
    }

    std::string canonical_code() const {
        std::string best, cur;
        cur.reserve(6 * V);
        int id[16], qv[16], qp[16];
        for (int u = 0; u < V; ++u) {
            for (int v : adj[u]) {
                for (int dir : {1, -1}) {
                    std::fill(id, id + V, -1);
                    cur.clear();
                    int next_id = 0;
                    id[u] = next_id++;
                    id[v] = next_id++;
                    int head = 0, tail = 0;
                    qv[tail] = u; qp[tail++] = v;
                    qv[tail] = v; qp[tail++] = u;
                    bool worse = false;
                    while (head < tail) {
                        int x = qv[head];
                        int par = qp[head++];
                        const auto& ax = adj[x];
                        int dx = (int)ax.size();
                        int start = 0;
                        while (ax[start] != par) ++start;
                        for (int k = 0; k < dx; ++k) {
                            int nb = ax[(start + dir * k + dx) % dx];
                            if (id[nb] == -1) {
                                id[nb] = next_id++;
                                qv[tail] = nb;
                                qp[tail++] = x;
                            }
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
            }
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
        for (int u = 0; u < V; ++u) {
            for (int v : g.adj[u]) {
                if (u >= v) continue;
                PlanarTri nxt;
                if (g.flip_edge(u, v, nxt)) {
                    std::string c = nxt.canonical_code();
                    if (seen.insert(c).second) all.push_back(std::move(nxt));
                }
            }
        }
    }
    return all;
}

// ---------------------------------------------------------------------------
// Step 2: Fast Compact Topology Spec & Stack-Allocated LM Solver (d = 7, n = 9)
// ---------------------------------------------------------------------------
struct FastSpec {
    int n_nodes;
    // Nodes 0..3: corners (0,0),(1,0),(1,1),(0,1)
    // kind: 0=corner, 1=free (2 params), 2=aff (1 param: (1-lam)*a + lam*b)
    int kind[MAXN];
    int a[MAXN];
    int b[MAXN];
    int param_off[MAXN]; // starting param index in u[0..6]
    int tris[9][3];

    int aff_nodes[MAXN];
    int n_aff;
    int aff_pos[MAXN]; // node -> row in [0..n_aff-1], or -1

    // Acyclic fast path
    bool is_cyclic;
    int acyc_node[MAXN];
    int acyc_a[MAXN];
    int acyc_b[MAXN];
    int acyc_p[MAXN];

    bool finalize() {
        int off = 0;
        n_aff = 0;
        for (int i = 0; i < n_nodes; ++i) aff_pos[i] = -1;
        for (int i = 4; i < n_nodes; ++i) {
            param_off[i] = off;
            if (kind[i] == 1) {
                off += 2;
            } else if (kind[i] == 2) {
                aff_pos[i] = n_aff;
                aff_nodes[n_aff++] = i;
                off += 1;
            } else {
                return false;
            }
        }
        if (off != 7) return false;

        // Topological sort of affine nodes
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
                    acyc_node[placed] = v;
                    acyc_a[placed] = a[v];
                    acyc_b[placed] = b[v];
                    acyc_p[placed] = param_off[v];
                    known[v] = true;
                    ++placed;
                    prog = true;
                }
            }
            if (!prog) break;
        }
        is_cyclic = (placed < n_aff);

        // Quick reachability check if cyclic: every affine node must be able to reach an anchor
        // (otherwise I - M is identically singular!).
        if (is_cyclic) {
            bool reach[MAXN] = {};
            for (int i = 0; i < 4; ++i) reach[i] = true;
            for (int i = 4; i < n_nodes; ++i) if (kind[i] == 1) reach[i] = true;
            bool ch = true;
            while (ch) {
                ch = false;
                for (int k = 0; k < n_aff; ++k) {
                    int v = aff_nodes[k];
                    if (!reach[v] && (reach[a[v]] || reach[b[v]])) {
                        reach[v] = true;
                        ch = true;
                    }
                }
            }
            for (int k = 0; k < n_aff; ++k) {
                if (!reach[aff_nodes[k]]) return false;
            }
        }
        return true;
    }

    inline bool eval_coords(const double u[7], double cx[MAXN], double cy[MAXN]) const {
        cx[0] = 0.0; cy[0] = 0.0;
        cx[1] = 1.0; cy[1] = 0.0;
        cx[2] = 1.0; cy[2] = 1.0;
        cx[3] = 0.0; cy[3] = 1.0;
        for (int i = 4; i < n_nodes; ++i) {
            if (kind[i] == 1) {
                cx[i] = u[param_off[i]];
                cy[i] = u[param_off[i] + 1];
            }
        }
        if (!is_cyclic) {
            for (int k = 0; k < n_aff; ++k) {
                int v = acyc_node[k];
                int va = acyc_a[k];
                int vb = acyc_b[k];
                double lam = u[acyc_p[k]];
                double om = 1.0 - lam;
                cx[v] = om * cx[va] + lam * cx[vb];
                cy[v] = om * cy[va] + lam * cy[vb];
            }
            return true;
        }
        // Small Gaussian elimination on m x m (m <= 7)
        int m = n_aff;
        double M[8][10]; // augmented [A | Bx | By]
        for (int r = 0; r < m; ++r) {
            for (int c = 0; c < m + 2; ++c) M[r][c] = 0.0;
            M[r][r] = 1.0;
            int v = aff_nodes[r];
            double lam = u[param_off[v]];
            double om = 1.0 - lam;
            int pa = aff_pos[a[v]];
            int pb = aff_pos[b[v]];
            if (pa >= 0) M[r][pa] -= om;
            else { M[r][m] += om * cx[a[v]]; M[r][m + 1] += om * cy[a[v]]; }
            if (pb >= 0) M[r][pb] -= lam;
            else { M[r][m] += lam * cx[b[v]]; M[r][m + 1] += lam * cy[b[v]]; }
        }
        for (int col = 0; col < m; ++col) {
            int piv = col;
            double best = std::fabs(M[col][col]);
            for (int r = col + 1; r < m; ++r) {
                double val = std::fabs(M[r][col]);
                if (val > best) { best = val; piv = r; }
            }
            if (best < 1e-13) return false;
            if (piv != col) {
                for (int c = col; c < m + 2; ++c) std::swap(M[col][c], M[piv][c]);
            }
            double invp = 1.0 / M[col][col];
            for (int c = col; c < m + 2; ++c) M[col][c] *= invp;
            for (int r = 0; r < m; ++r) {
                if (r == col) continue;
                double fac = M[r][col];
                if (fac == 0.0) continue;
                for (int c = col; c < m + 2; ++c) M[r][c] -= fac * M[col][c];
            }
        }
        for (int r = 0; r < m; ++r) {
            int v = aff_nodes[r];
            cx[v] = M[r][m];
            cy[v] = M[r][m + 1];
        }
        return true;
    }

    inline bool eval_areas(const double u[7], double areas[9]) const {
        double cx[MAXN], cy[MAXN];
        if (!eval_coords(u, cx, cy)) return false;
        for (int i = 0; i < 9; ++i) {
            int p0 = tris[i][0], p1 = tris[i][1], p2 = tris[i][2];
            double da = (cx[p1] - cx[p0]) * (cy[p2] - cy[p0])
                      - (cy[p1] - cy[p0]) * (cx[p2] - cx[p0]);
            areas[i] = 0.5 * da;
        }
        return true;
    }
};

// Solve 7x7 SPD-ish linear system (J^T J + lam * diag) dx = g via Gaussian elimination
static bool solve_7x7(double A[7][7], const double b[7], double x[7]) {
    double M[7][8];
    for (int i = 0; i < 7; ++i) {
        for (int j = 0; j < 7; ++j) M[i][j] = A[i][j];
        M[i][7] = b[i];
    }
    for (int col = 0; col < 7; ++col) {
        int piv = col;
        double best = std::fabs(M[col][col]);
        for (int r = col + 1; r < 7; ++r) {
            double v = std::fabs(M[r][col]);
            if (v > best) { best = v; piv = r; }
        }
        if (best < 1e-18) return false;
        if (piv != col) {
            for (int c = col; c < 8; ++c) std::swap(M[col][c], M[piv][c]);
        }
        double invp = 1.0 / M[col][col];
        for (int c = col; c < 8; ++c) M[col][c] *= invp;
        for (int r = col + 1; r < 7; ++r) {
            double fac = M[r][col];
            for (int c = col; c < 8; ++c) M[r][c] -= fac * M[col][c];
        }
    }
    for (int i = 6; i >= 0; --i) {
        double s = M[i][7];
        for (int j = i + 1; j < 7; ++j) s -= M[i][j] * x[j];
        x[i] = s;
    }
    return true;
}

static inline double eval_resid(const FastSpec& sp, const double u[7], double r[9]) {
    double a[9];
    if (!sp.eval_areas(u, a)) return 1e30;
    double cost = 0.0;
    constexpr double tgt = 1.0 / 9.0;
    for (int i = 0; i < 9; ++i) {
        double neg = (a[i] < 1e-5) ? (a[i] - 1e-5) : 0.0;
        r[i] = (a[i] - tgt) + 12.0 * neg;
        cost += r[i] * r[i];
    }
    return cost;
}

// Fast Levenberg-Marquardt from one start u_in -> writes u_out, returns best valid range (or 1.0 if invalid)
static double lm_single_start(const FastSpec& sp, const double u_in[7], double u_out[7], int max_it = 35) {
    double u[7], r[9];
    for (int k = 0; k < 7; ++k) u[k] = std::max(1e-5, std::min(1.0 - 1e-5, u_in[k]));
    double cost = eval_resid(sp, u, r);
    if (cost >= 1e20) return 1.0;

    double damp = 1e-3;
    for (int it = 0; it < max_it; ++it) {
        if (cost < 1e-18) break;
        double J[9][7];
        double rp[9];
        for (int k = 0; k < 7; ++k) {
            double h = 1e-6;
            double old = u[k];
            if (old + h >= 1.0 - 1e-7) h = -h;
            u[k] = old + h;
            double cp = eval_resid(sp, u, rp);
            u[k] = old;
            if (cp >= 1e20) {
                for (int i = 0; i < 9; ++i) J[i][k] = 0.0;
            } else {
                double invh = 1.0 / h;
                for (int i = 0; i < 9; ++i) J[i][k] = (rp[i] - r[i]) * invh;
            }
        }
        double H[7][7], g[7];
        for (int j = 0; j < 7; ++j) {
            double gj = 0.0;
            for (int i = 0; i < 9; ++i) gj -= J[i][j] * r[i];
            g[j] = gj;
            for (int k = j; k < 7; ++k) {
                double s = 0.0;
                for (int i = 0; i < 9; ++i) s += J[i][j] * J[i][k];
                H[j][k] = H[k][j] = s;
            }
        }
        bool accepted = false;
        for (int tries = 0; tries < 6; ++tries) {
            double Hd[7][7];
            for (int j = 0; j < 7; ++j) {
                for (int k = 0; k < 7; ++k) Hd[j][k] = H[j][k];
                Hd[j][j] += damp * (H[j][j] + 1e-6);
            }
            double du[7];
            if (!solve_7x7(Hd, g, du)) { damp *= 10.0; continue; }
            double ut[7], rt[9];
            double max_step = 0.0;
            for (int k = 0; k < 7; ++k) {
                ut[k] = std::max(1e-6, std::min(1.0 - 1e-6, u[k] + du[k]));
                max_step = std::max(max_step, std::fabs(ut[k] - u[k]));
            }
            if (max_step < 1e-13) { accepted = false; break; }
            double ct = eval_resid(sp, ut, rt);
            if (ct < cost) {
                for (int k = 0; k < 7; ++k) u[k] = ut[k];
                for (int i = 0; i < 9; ++i) r[i] = rt[i];
                double rel_imp = (cost - ct) / (cost + 1e-30);
                cost = ct;
                damp = std::max(1e-9, damp * 0.3);
                accepted = true;
                if (rel_imp < 1e-11 && cost < 1e-7) it = max_it; // converged
                break;
            } else {
                damp = std::min(1e6, damp * 5.0);
            }
        }
        if (!accepted) break;
    }

    double a[9];
    if (!sp.eval_areas(u, a)) return 1.0;
    double mn = a[0], mx = a[0], sum = 0.0;
    for (int i = 0; i < 9; ++i) {
        if (a[i] <= 1e-7) return 1.0;
        mn = std::min(mn, a[i]);
        mx = std::max(mx, a[i]);
        sum += a[i];
    }
    if (std::fabs(sum - 1.0) > 1e-5) return 1.0;
    for (int k = 0; k < 7; ++k) u_out[k] = u[k];
    return mx - mn;
}

// Deterministic low-discrepancy quasi-random starts in (0.12, 0.88)^7
static void make_start(int idx, double u[7]) {
    if (idx == 0) {
        for (int k = 0; k < 7; ++k) u[k] = 0.5;
        return;
    }
    // Golden/prime Weyl sequence in 7D
    static constexpr double alphas[7] = {
        0.6180339887498949, 0.3247179572447460, 0.2207440846057595,
        0.1673039782614187, 0.1347919937483721, 0.1127756842789412,
        0.0969262348291746
    };
    for (int k = 0; k < 7; ++k) {
        double v = std::fmod(0.5 + idx * alphas[k], 1.0);
        u[k] = 0.12 + 0.76 * v;
    }
}

static double screen_spec(const FastSpec& sp, int n_starts, double best_u[7]) {
    double best_r = 1.0;
    double u0[7], u1[7];
    // Quick 1-pass check: if midpoint + starts find a great solution (< 0.002), do extra starts!
    for (int s = 0; s < n_starts; ++s) {
        make_start(s, u0);
        double r = lm_single_start(sp, u0, u1, 35);
        if (r < best_r) {
            best_r = r;
            for (int k = 0; k < 7; ++k) best_u[k] = u1[k];
        }
    }
    if (best_r < 0.0025) {
        for (int s = n_starts; s < n_starts + 14; ++s) {
            make_start(s, u0);
            double r = lm_single_start(sp, u0, u1, 55);
            if (r < best_r) {
                best_r = r;
                for (int k = 0; k < 7; ++k) best_u[k] = u1[k];
            }
        }
    }
    return best_r;
}

// ---------------------------------------------------------------------------
// Step 3: D4-Invariant Fast Structural Fingerprint (64-bit) to Deduplicate
// ---------------------------------------------------------------------------
static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static uint64_t spec_hash_d4(const FastSpec& sp) {
    static constexpr int d4[8][4] = {
        {0, 1, 2, 3}, {1, 2, 3, 0}, {2, 3, 0, 1}, {3, 0, 1, 2},
        {1, 0, 3, 2}, {3, 2, 1, 0}, {0, 3, 2, 1}, {2, 1, 0, 3}
    };
    uint64_t best = UINT64_MAX;
    uint64_t lbl[MAXN], nlbl[MAXN];
    uint64_t tri_h[9];

    for (int sym = 0; sym < 8; ++sym) {
        for (int i = 0; i < 4; ++i) lbl[i] = splitmix64(100 + d4[sym][i]);
        for (int i = 4; i < sp.n_nodes; ++i) lbl[i] = splitmix64(200 + sp.kind[i]);
        for (int it = 0; it < 3; ++it) {
            uint64_t acc[MAXN] = {};
            for (int ti = 0; ti < 9; ++ti) {
                uint64_t a0 = lbl[sp.tris[ti][0]];
                uint64_t a1 = lbl[sp.tris[ti][1]];
                uint64_t a2 = lbl[sp.tris[ti][2]];
                uint64_t th = splitmix64(a0 ^ a1 ^ a2) + splitmix64(a0 + a1 + a2);
                acc[sp.tris[ti][0]] += th;
                acc[sp.tris[ti][1]] += th;
                acc[sp.tris[ti][2]] += th;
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
            uint64_t a0 = lbl[sp.tris[ti][0]];
            uint64_t a1 = lbl[sp.tris[ti][1]];
            uint64_t a2 = lbl[sp.tris[ti][2]];
            tri_h[ti] = splitmix64(a0 ^ a1 ^ a2) ^ splitmix64(a0 + a1 + a2);
        }
        std::sort(tri_h, tri_h + 9);
        uint64_t h = splitmix64((uint64_t)sp.n_nodes * 13 + (sp.is_cyclic ? 1 : 0));
        for (int ti = 0; ti < 9; ++ti) h = splitmix64(h ^ tri_h[ti]);
        if (h < best) best = h;
    }
    return best;
}

// ---------------------------------------------------------------------------
// Step 4: Planar Triangulation -> All Valid (b, t, j) n=9 Dissection Topologies
// ---------------------------------------------------------------------------
struct BoundedFace {
    int len;
    int v[12]; // CCW cyclic vertex indices in 0..N-1 (where 0..B-1 are boundary!)
};

struct HitRecord {
    int N, B, t, j, tri_idx;
    bool is_cyclic;
    double l2_range;
    FastSpec sp;
    double best_u[7];
};

static std::string hit_to_json(const HitRecord& h, int hit_id) {
    std::ostringstream oss;
    oss << std::setprecision(16);
    oss << "{\"name\":\"cpp_N" << h.N << "_B" << h.B << "_t" << h.t
        << "_g" << h.tri_idx << "_" << hit_id << "\""
        << ",\"family\":\"cpp_enum_N" << h.N << "\""
        << ",\"n_nodes\":" << h.sp.n_nodes
        << ",\"B\":" << h.B << ",\"t\":" << h.t << ",\"j\":" << h.j
        << ",\"is_cyclic\":" << (h.is_cyclic ? "true" : "false")
        << ",\"l2_range\":" << h.l2_range
        << ",\"best_u\":[";
    for (int k = 0; k < 7; ++k) {
        if (k) oss << ",";
        oss << h.best_u[k];
    }
    oss << "],\"nodes\":[";
    static const char* cnames[4] = {"P", "Q", "T", "S"};
    for (int i = 0; i < h.sp.n_nodes; ++i) {
        if (i) oss << ",";
        const char* kd = (h.sp.kind[i] == 0) ? "corner" : ((h.sp.kind[i] == 1) ? "free" : "aff");
        oss << "{\"kind\":\"" << kd << "\",\"a\":" << h.sp.a[i]
            << ",\"b\":" << h.sp.b[i] << ",\"name\":\"";
        if (i < 4) oss << cnames[i];
        else oss << (h.sp.kind[i] == 1 ? "W" : "T") << i;
        oss << "\"}";
    }
    oss << "],\"triangles\":[";
    for (int i = 0; i < 9; ++i) {
        if (i) oss << ",";
        oss << "[" << h.sp.tris[i][0] << "," << h.sp.tris[i][1] << "," << h.sp.tris[i][2] << "]";
    }
    oss << "]}";
    return oss.str();
}

// Extract bounded faces of planar graph G = (0..N-1) with CCW adj lists `adj`,
// given that the outer boundary cycle in CCW order is 0 -> 1 -> ... -> B-1 -> 0.
// Returns true iff there are exactly `expected_faces` simple bounded faces.
static bool extract_bounded_faces(
    int N, int B, const std::vector<std::vector<int>>& adj,
    std::vector<BoundedFace>& faces, int expected_faces
) {
    // Directed edge (u -> v) lies on the outer (unbounded) face iff
    // u = (i+1)%B and v = i (i.e. CW along the outer boundary cycle 0->1->...->B-1->0!).
    // Wait: let's verify orientation!
    // If bounded square boundary CCW is 0 -> 1 -> 2 -> ... -> B-1 -> 0, then the bounded interior
    // is to the LEFT of (i -> (i+1)%B), while the UNBOUNDED exterior is to the LEFT of ((i+1)%B -> i).
    // For any directed edge (u -> v) on the left of a bounded face, the NEXT directed edge along
    // the same bounded face CCW is (v -> w) where w is the neighbor IMMEDIATELY BEFORE u in CCW adj[v]
    // (equivalently: turn sharpest LEFT at v = previous neighbor from u in CCW order around v)!
    // Check on triangle (0, 1, 2) CCW:
    //   adj[0]={1,2}, adj[1]={2,0}, adj[2]={0,1}.
    //   Start edge 0->1. At v=1, u=0 is at pos 1 in {2,0}. Prev in CCW is pos 0 = 2 -> edge 1->2!
    //   At v=2, u=1 is at pos 1 in {0,1}. Prev is pos 0 = 0 -> edge 2->0! YES! EXACT!
    bool vis[MAXN][MAXN] = {};
    // Mark outer (unbounded) face edges ((i+1)%B -> i) as already visited!
    for (int i = 0; i < B; ++i) {
        int u = (i + 1) % B;
        int v = i;
        vis[u][v] = true;
    }

    faces.clear();
    for (int u0 = 0; u0 < N; ++u0) {
        for (int v0 : adj[u0]) {
            if (vis[u0][v0]) continue;
            BoundedFace f;
            f.len = 0;
            bool in_face[MAXN] = {};
            int u = u0, v = v0;
            while (true) {
                if (vis[u][v]) return false;
                vis[u][v] = true;
                if (f.len >= 12 || in_face[u]) return false; // non-simple face cycle!
                in_face[u] = true;
                f.v[f.len++] = u;
                // Find u in adj[v], step -1 (CCW prev)
                const auto& av = adj[v];
                int dv = (int)av.size();
                int pos = -1;
                for (int k = 0; k < dv; ++k) if (av[k] == u) { pos = k; break; }
                if (pos < 0) return false;
                int w = av[(pos + dv - 1) % dv];
                u = v;
                v = w;
                if (u == u0 && v == v0) break;
            }
            if (f.len < 3) return false;
            faces.push_back(f);
            if ((int)faces.size() > expected_faces) return false;
        }
    }
    return (int)faces.size() == expected_faces;
}

struct WorkerStats {
    uint64_t skeletons_checked = 0;
    uint64_t specs_evaluated = 0;
    double best_range = 1.0;
    std::vector<HitRecord> hits;
};

static void process_triangulation(
    int tri_idx, const PlanarTri& gplus, int N, int B_min, int B_max,
    int n_starts, double report_thresh,
    std::unordered_set<uint64_t>& global_seen, std::mutex& seen_mtx,
    WorkerStats& stats
) {
    int V = N + 1;
    int j = 11 - N;
    int max_bt = 7 - 2 * j;

    // Local dedup batch before taking global lock occasionally? Actually local set per triangulation
    // + global lock only for unique specs keeps contention super low!
    std::unordered_set<uint64_t> local_seen;

    for (int apex = 0; apex < V; ++apex) {
        int B = (int)gplus.adj[apex].size();
        if (B < B_min || B > B_max) continue;
        int b = B - 4;
        int t = max_bt - b;
        if (t < 0) continue;

        // Relabel G = gplus \ {apex} to 0..N-1:
        // Boundary vertices in CCW order around bounded interior = REVERSE of CCW around apex!
        // Verify on tetrahedron: apex=0 has adj[0]={1,2,3} CCW looking from outside at 0 ->
        // looking at the remaining face (1,3,2) from inside,Wait:
        // In make_bipyramid(4): faces CCW are (0,1,2),(0,2,3),(0,3,1),(1,3,2).
        // adj[0]={1,2,3}. The bounded face opposite 0 is (1,3,2) CCW = REVERSE of {1,2,3}! YES!!
        int old_to_new[MAXN + 1];
        std::fill(old_to_new, old_to_new + V, -1);
        const auto& a_ap = gplus.adj[apex];
        for (int i = 0; i < B; ++i) {
            int ov = a_ap[B - 1 - i]; // reversed -> CCW outer boundary!
            old_to_new[ov] = i;
        }
        int nxt_id = B;
        for (int ov = 0; ov < V; ++ov) {
            if (ov != apex && old_to_new[ov] == -1) old_to_new[ov] = nxt_id++;
        }

        std::vector<std::vector<int>> adj(N);
        std::vector<std::pair<int, int>> int_edges;
        bool is_bd_edge[MAXN][MAXN] = {};
        for (int i = 0; i < B; ++i) {
            int j_i = (i + 1) % B;
            is_bd_edge[i][j_i] = is_bd_edge[j_i][i] = true;
        }

        for (int ov = 0; ov < V; ++ov) {
            if (ov == apex) continue;
            int u = old_to_new[ov];
            for (int onb : gplus.adj[ov]) {
                if (onb == apex) continue;
                int v = old_to_new[onb];
                adj[u].push_back(v);
                if (u < v && !is_bd_edge[u][v]) {
                    int_edges.emplace_back(u, v);
                }
            }
        }

        int deg[MAXN];
        for (int u = 0; u < N; ++u) deg[u] = (int)adj[u].size();

        // Check quick degree lower bound before removing t edges
        int deg2_bd = 0;
        bool ok_deg = true;
        for (int u = 0; u < B; ++u) if (deg[u] == 2) ++deg2_bd;
        for (int u = B; u < N; ++u) if (deg[u] < 3) ok_deg = false;
        if (!ok_deg || deg2_bd > 4) continue;

        int E_int = (int)int_edges.size();
        if (E_int < t) continue;

        // Backtrack over t interior edges to remove
        std::vector<int> removed;
        removed.reserve(t);

        auto on_skeleton = [&](const std::vector<std::vector<int>>& cur_adj, const int cur_deg[MAXN]) {
            std::vector<BoundedFace> faces;
            if (!extract_bounded_faces(N, B, cur_adj, faces, 9)) return;
            stats.skeletons_checked++;

            // Quick check: every face with len > 3 needs at least len - 3 interior vertices
            int extra_sum = 0;
            for (const auto& f : faces) {
                int need = f.len - 3;
                extra_sum += need;
                if (need > 0) {
                    int cnt_int = 0;
                    for (int k = 0; k < f.len; ++k) if (f.v[k] >= B) ++cnt_int;
                    if (cnt_int < need) return;
                }
            }
            if (extra_sum != t) return;

            // Enumerate all pairwise-disjoint T-node assignments S_r (size len-3) across the 9 faces!
            int face_t_mask[9] = {}; // bitmask of indices inside face.v[0..len-1] chosen as straight T-nodes
            bool t_used[MAXN] = {};

            auto on_t_assigned = [&]() {
                // Precompute for each face its 3 true corners and its straight-node wiring!
                int f_corners[9][3];
                int t_parent_a[MAXN], t_parent_b[MAXN];
                std::fill(t_parent_a, t_parent_a + N, -1);
                std::fill(t_parent_b, t_parent_b + N, -1);

                for (int fi = 0; fi < 9; ++fi) {
                    const auto& f = faces[fi];
                    int c_pos[3], nc = 0;
                    for (int k = 0; k < f.len; ++k) {
                        if (!(face_t_mask[fi] & (1 << k))) {
                            c_pos[nc++] = k;
                        }
                    }
                    if (nc != 3) return;
                    f_corners[fi][0] = f.v[c_pos[0]];
                    f_corners[fi][1] = f.v[c_pos[1]];
                    f_corners[fi][2] = f.v[c_pos[2]];

                    // Wire any T-nodes along each of the 3 sides c_pos[s] -> c_pos[(s+1)%3]
                    for (int s = 0; s < 3; ++s) {
                        int p_start = c_pos[s];
                        int p_end = c_pos[(s + 1) % 3];
                        int v_start = f.v[p_start];
                        int v_end = f.v[p_end];
                        int prev_v = v_start;
                        int pos = (p_start + 1) % f.len;
                        while (pos != p_end) {
                            int tv = f.v[pos];
                            t_parent_a[tv] = prev_v;
                            t_parent_b[tv] = v_end;
                            prev_v = tv;
                            pos = (pos + 1) % f.len;
                        }
                    }
                }

                // Collect mandatory corners (boundary nodes of degree 2 in cur_adj)
                int req_mask = 0;
                int req_cnt = 0;
                for (int u = 0; u < B; ++u) {
                    if (cur_deg[u] == 2) { req_mask |= (1 << u); ++req_cnt; }
                }
                if (req_cnt > 4) return;

                // Choose 4 square corners 0 <= c0 < c1 < c2 < c3 < B containing all req_mask!
                for (int c0 = 0; c0 < B; ++c0)
                for (int c1 = c0 + 1; c1 < B; ++c1)
                for (int c2 = c1 + 1; c2 < B; ++c2)
                for (int c3 = c2 + 1; c3 < B; ++c3) {
                    int cmask = (1 << c0) | (1 << c1) | (1 << c2) | (1 << c3);
                    if ((cmask & req_mask) != req_mask) continue;

                    // Quick check: no single face has all 3 corners on the SAME closed side of square!
                    // Side s (0..3) contains closed interval of boundary indices [cs, c_{s+1}]!
                    int cs[4] = {c0, c1, c2, c3};
                    int side_mask[4] = {};
                    for (int s = 0; s < 4; ++s) {
                        int p = cs[s];
                        while (true) {
                            side_mask[s] |= (1 << p);
                            if (p == cs[(s + 1) % 4]) break;
                            p = (p + 1) % B;
                        }
                    }
                    bool deg_tri = false;
                    for (int fi = 0; fi < 9; ++fi) {
                        int a0 = f_corners[fi][0], a1 = f_corners[fi][1], a2 = f_corners[fi][2];
                        if (a0 < B && a1 < B && a2 < B) {
                            int fm = (1 << a0) | (1 << a1) | (1 << a2);
                            for (int s = 0; s < 4; ++s) {
                                if ((fm & side_mask[s]) == fm) { deg_tri = true; break; }
                            }
                            if (deg_tri) break;
                        }
                    }
                    if (deg_tri) continue;

                    // Quick check: no full square diagonal (c0, c2) or (c1, c3) directly in cur_adj!
                    // (A full diagonal splits k vs 9-k triangles -> R >= 1/40 = 0.025!)
                    bool has_diag = false;
                    for (int nb : cur_adj[c0]) if (nb == c2) has_diag = true;
                    if (!has_diag) for (int nb : cur_adj[c1]) if (nb == c3) has_diag = true;
                    if (has_diag) continue;

                    // Build FastSpec mapping old node -> new node (corners -> 0,1,2,3)!
                    int map_v[MAXN];
                    std::fill(map_v, map_v + N, -1);
                    map_v[c0] = 0; map_v[c1] = 1; map_v[c2] = 2; map_v[c3] = 3;
                    int nxt = 4;
                    for (int u = 0; u < N; ++u) if (map_v[u] == -1) map_v[u] = nxt++;

                    FastSpec sp;
                    sp.n_nodes = N;
                    for (int i = 0; i < 4; ++i) { sp.kind[i] = 0; sp.a[i] = -1; sp.b[i] = -1; }

                    // Wire non-corner boundary nodes along each of the 4 square sides
                    for (int s = 0; s < 4; ++s) {
                        int p_start = cs[s];
                        int p_end = cs[(s + 1) % 4];
                        int prev_nv = map_v[p_start];
                        int end_nv = map_v[p_end];
                        int p = (p_start + 1) % B;
                        while (p != p_end) {
                            int nv = map_v[p];
                            sp.kind[nv] = 2;
                            sp.a[nv] = prev_nv;
                            sp.b[nv] = end_nv;
                            prev_nv = nv;
                            p = (p + 1) % B;
                        }
                    }
                    // Wire interior nodes (T-nodes -> aff, remaining -> free)
                    for (int u = B; u < N; ++u) {
                        int nv = map_v[u];
                        if (t_used[u]) {
                            sp.kind[nv] = 2;
                            sp.a[nv] = map_v[t_parent_a[u]];
                            sp.b[nv] = map_v[t_parent_b[u]];
                        } else {
                            sp.kind[nv] = 1;
                            sp.a[nv] = -1;
                            sp.b[nv] = -1;
                        }
                    }
                    for (int fi = 0; fi < 9; ++fi) {
                        sp.tris[fi][0] = map_v[f_corners[fi][0]];
                        sp.tris[fi][1] = map_v[f_corners[fi][1]];
                        sp.tris[fi][2] = map_v[f_corners[fi][2]];
                    }

                    if (!sp.finalize()) continue;

                    // Deduplicate via D4 hash!
                    uint64_t h = spec_hash_d4(sp);
                    if (!local_seen.insert(h).second) continue;
                    {
                        std::lock_guard<std::mutex> lk(seen_mtx);
                        if (!global_seen.insert(h).second) continue;
                    }

                    // Screen with multi-start Levenberg-Marquardt!
                    double best_u[7] = {};
                    double r_val = screen_spec(sp, n_starts, best_u);
                    stats.specs_evaluated++;
                    if (r_val < stats.best_range) stats.best_range = r_val;
                    if (r_val < report_thresh) {
                        HitRecord hr;
                        hr.N = N; hr.B = B; hr.t = t; hr.j = j;
                        hr.tri_idx = tri_idx;
                        hr.is_cyclic = sp.is_cyclic;
                        hr.l2_range = r_val;
                        hr.sp = sp;
                        for (int k = 0; k < 7; ++k) hr.best_u[k] = best_u[k];
                        stats.hits.push_back(hr);
                    }
                }
            };

            // Recursive assignment of straight-angle T-nodes across faces 0..8
            auto assign_face = [&](auto&& self, int fi) -> void {
                if (fi == 9) { on_t_assigned(); return; }
                const auto& f = faces[fi];
                int need = f.len - 3;
                if (need == 0) {
                    face_t_mask[fi] = 0;
                    self(self, fi + 1);
                    return;
                }
                // Available interior vertex positions in face `f` not yet used as T-node
                int cand[12], nc = 0;
                for (int k = 0; k < f.len; ++k) {
                    int v = f.v[k];
                    if (v >= B && !t_used[v]) cand[nc++] = k;
                }
                if (nc < need) return;

                // Choose `need` elements from cand[0..nc-1]
                auto pick = [&](auto&& pick_self, int idx, int left, int mask) -> void {
                    if (left == 0) {
                        face_t_mask[fi] = mask;
                        self(self, fi + 1);
                        return;
                    }
                    if (nc - idx < left) return;
                    for (int c = idx; c <= nc - left; ++c) {
                        int k = cand[c];
                        int v = f.v[k];
                        t_used[v] = true;
                        pick_self(pick_self, c + 1, left - 1, mask | (1 << k));
                        t_used[v] = false;
                    }
                };
                pick(pick, 0, need, 0);
            };
            assign_face(assign_face, 0);
        };

        // Recursive removal of `t` interior edges
        std::vector<std::vector<int>> cur_adj = adj;
        int cur_deg[MAXN];
        for (int u = 0; u < N; ++u) cur_deg[u] = deg[u];

        auto remove_edges = [&](auto&& self, int e_idx, int left, int cur_deg2_bd) -> void {
            if (left == 0) {
                on_skeleton(cur_adj, cur_deg);
                return;
            }
            if (E_int - e_idx < left) return;
            for (int ei = e_idx; ei <= E_int - left; ++ei) {
                int u = int_edges[ei].first;
                int v = int_edges[ei].second;
                // Check degree feasibility
                if (u >= B && cur_deg[u] <= 3) continue;
                if (v >= B && cur_deg[v] <= 3) continue;
                if (u < B && cur_deg[u] <= 2) continue;
                if (v < B && cur_deg[v] <= 2) continue;
                int add_d2 = ((u < B && cur_deg[u] == 3) ? 1 : 0) + ((v < B && cur_deg[v] == 3) ? 1 : 0);
                if (cur_deg2_bd + add_d2 > 4) continue;

                // Remove edge (u, v) preserving cyclic order!
                auto& au = cur_adj[u];
                auto& av = cur_adj[v];
                auto it_u = std::find(au.begin(), au.end(), v);
                auto it_v = std::find(av.begin(), av.end(), u);
                int pos_u = (int)(it_u - au.begin());
                int pos_v = (int)(it_v - av.begin());
                au.erase(it_u);
                av.erase(it_v);
                cur_deg[u]--;
                cur_deg[v]--;

                self(self, ei + 1, left - 1, cur_deg2_bd + add_d2);

                // Restore
                au.insert(au.begin() + pos_u, v);
                av.insert(av.begin() + pos_v, u);
                cur_deg[u]++;
                cur_deg[v]++;
            }
        };
        remove_edges(remove_edges, 0, t, deg2_bd);
    }
}

int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "Usage: search_n9_exhaustive <N> <threads> <starts> <out_jsonl> [B_min] [B_max] [report_thresh]\n";
        return 1;
    }
    int N = std::stoi(argv[1]);
    int n_threads = std::stoi(argv[2]);
    int n_starts = std::stoi(argv[3]);
    std::string out_path = argv[4];
    int j = 11 - N;
    int B_lo = 4;
    int B_hi = 11 - 2 * j;
    int B_min = (argc >= 6) ? std::max(B_lo, std::stoi(argv[5])) : B_lo;
    int B_max = (argc >= 7) ? std::min(B_hi, std::stoi(argv[6])) : B_hi;
    double report_thresh = (argc >= 8) ? std::stod(argv[7]) : 0.0015;

    auto t0 = std::chrono::steady_clock::now();
    auto tris = enumerate_triangulations(N + 1);
    auto t1 = std::chrono::steady_clock::now();
    double enum_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

    std::cout << "=== C++ EXHAUSTIVE n=9 SEARCH: N=" << N << " (j=" << j
              << ", B in [" << B_min << "," << B_max << "]) ===\n"
              << "Maximal planar graphs on V=" << (N + 1) << ": " << tris.size()
              << " (" << enum_ms << " ms) | Threads=" << n_threads
              << " | Starts=" << n_starts << " | Thresh=" << report_thresh << std::endl;

    std::atomic<size_t> next_idx{0};
    std::atomic<size_t> done_cnt{0};
    std::unordered_set<uint64_t> global_seen;
    global_seen.reserve(1 << 20);
    std::mutex seen_mtx;
    std::mutex print_mtx;

    std::vector<WorkerStats> wstats(n_threads);
    std::vector<std::thread> workers;

    for (int tid = 0; tid < n_threads; ++tid) {
        workers.emplace_back([&, tid]() {
            auto& st = wstats[tid];
            while (true) {
                size_t idx = next_idx.fetch_add(1);
                if (idx >= tris.size()) break;
                process_triangulation(
                    (int)idx, tris[idx], N, B_min, B_max,
                    n_starts, report_thresh, global_seen, seen_mtx, st
                );
                size_t dc = done_cnt.fetch_add(1) + 1;
                if (dc % std::max<size_t>(1, tris.size() / 10) == 0 || dc == tris.size()) {
                    std::lock_guard<std::mutex> lk(print_mtx);
                    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();
                    uint64_t tot_eval = 0;
                    double cur_best = 1.0;
                    for (const auto& ws : wstats) {
                        tot_eval += ws.specs_evaluated;
                        cur_best = std::min(cur_best, ws.best_range);
                    }
                    std::cout << "  [" << dc << "/" << tris.size() << " graphs] "
                              << std::fixed << std::setprecision(1) << el << "s | "
                              << "unique_eval=" << tot_eval << " (" << (int)(tot_eval / std::max(el, 1e-6)) << "/s) | "
                              << "best_L2_range=" << std::setprecision(12) << cur_best << std::endl;
                }
            }
        });
    }
    for (auto& th : workers) th.join();

    uint64_t total_skel = 0, total_eval = 0;
    double best_r = 1.0;
    std::vector<HitRecord> all_hits;
    for (auto& ws : wstats) {
        total_skel += ws.skeletons_checked;
        total_eval += ws.specs_evaluated;
        best_r = std::min(best_r, ws.best_range);
        for (auto& h : ws.hits) all_hits.push_back(std::move(h));
    }
    std::sort(all_hits.begin(), all_hits.end(), [](const HitRecord& a, const HitRecord& b) {
        return a.l2_range < b.l2_range;
    });

    std::ofstream ofs(out_path);
    int hid = 0;
    for (const auto& h : all_hits) {
        ofs << hit_to_json(h, hid++) << "\n";
    }
    ofs.close();

    double total_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "\n=== DONE N=" << N << " in " << std::fixed << std::setprecision(2) << total_s << "s ===\n"
              << "Skeletons=" << total_skel << " | Unique topologies evaluated=" << total_eval
              << " | Hits (<" << report_thresh << ")=" << all_hits.size()
              << " | Best L2 range=" << std::setprecision(14) << best_r << "\n";
    for (size_t i = 0; i < std::min<size_t>(20, all_hits.size()); ++i) {
        const auto& h = all_hits[i];
        std::cout << "  #" << std::setw(2) << (i + 1)
                  << "  L2_R=" << std::setprecision(14) << h.l2_range
                  << "  [N=" << h.N << " B=" << h.B << " t=" << h.t << " j=" << h.j
                  << " cyc=" << (h.is_cyclic ? "Y" : "N") << "]\n";
    }
    return 0;
}
