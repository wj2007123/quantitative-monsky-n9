// Exact enumeration of all simple 3-connected maximal planar graphs (triangulations)
// on V vertices via edge-flip BFS + exact canonical planar BFS code (up to reflection).
// Verification target: OEIS A000109:
//   V=4: 1, V=5: 1, V=6: 2, V=7: 5, V=8: 14, V=9: 50, V=10: 233, V=11: 1249, V=12: 7595.

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <queue>
#include <set>
#include <string>
#include <unordered_set>
#include <vector>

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

    // Build standard double-wheel / bipyramid triangulation on V >= 4 vertices:
    // North pole = 0, South pole = 1, equator = 2 .. V-1 (length V-2 >= 2; for V=4 tetrahedron)
    static PlanarTri make_bipyramid(int V) {
        PlanarTri g;
        g.V = V;
        g.adj.resize(V);
        if (V == 4) {
            // Tetrahedron: faces (0,1,2), (0,2,3), (0,3,1), (1,3,2) CCW
            g.adj[0] = {1, 2, 3};
            g.adj[1] = {0, 3, 2};
            g.adj[2] = {0, 1, 3};
            g.adj[3] = {0, 2, 1};
            return g;
        }
        int m = V - 2; // equator vertices 2 .. V-1
        // Around North pole 0 (CCW): 2, 3, ..., V-1
        for (int i = 0; i < m; ++i) g.adj[0].push_back(2 + i);
        // Around South pole 1 (CCW): V-1, ..., 3, 2
        for (int i = m - 1; i >= 0; --i) g.adj[1].push_back(2 + i);
        // Around equator vertex e_i = 2 + i:
        // Faces incident to e_i CCW:
        //   (0, e_i, e_{i+1}) -> around e_i: e_{i+1} then 0
        //   (0, e_{i-1}, e_i) -> around e_i: 0 then e_{i-1}
        //   (1, e_i, e_{i-1}) -> around e_i: e_{i-1} then 1
        //   (1, e_{i+1}, e_i) -> around e_i: 1 then e_{i+1}
        // So CCW around e_i: {e_{i+1}, 0, e_{i-1}, 1}
        for (int i = 0; i < m; ++i) {
            int cur = 2 + i;
            int nxt = 2 + ((i + 1) % m);
            int prv = 2 + ((i + m - 1) % m);
            g.adj[cur] = {nxt, 0, prv, 1};
        }
        return g;
    }

    // Flip edge (u, v) if flippable (returns true and writes result into `out`)
    bool flip_edge(int u, int v, PlanarTri& out) const {
        int pu = pos_in(u, v);
        int du = (int)adj[u].size();
        int a = adj[u][(pu + du - 1) % du];
        int b = adj[u][(pu + 1) % du];
        if (a == b || has_edge(a, b)) return false;
        // Ensure degrees of u and v stay >= 3 (always true since simple triangulation & a!=b -> du>=4)
        if (du <= 3 || (int)adj[v].size() <= 3) return false;

        out = *this;
        // Remove v from out.adj[u]
        out.adj[u].erase(out.adj[u].begin() + pu);
        // Remove u from out.adj[v]
        int pv = out.pos_in(v, u);
        out.adj[v].erase(out.adj[v].begin() + pv);
        // In out.adj[a], u immediately follows v -> insert b after v (before u)
        int pa_v = out.pos_in(a, v);
        int da = (int)out.adj[a].size();
        if (out.adj[a][(pa_v + 1) % da] != u) {
            // Sanity guard
            return false;
        }
        out.adj[a].insert(out.adj[a].begin() + pa_v + 1, b);
        // In out.adj[b], v immediately follows u -> insert a after u (before v)
        int pb_u = out.pos_in(b, u);
        int db = (int)out.adj[b].size();
        if (out.adj[b][(pb_u + 1) % db] != v) {
            return false;
        }
        out.adj[b].insert(out.adj[b].begin() + pb_u + 1, a);
        return true;
    }

    // Exact canonical string representation (invariant under relabeling & mirror reflection)
    std::string canonical_code() const {
        std::string best;
        std::string cur;
        cur.reserve(6 * V);
        int id[20];
        int qv[20];
        int qp[20]; // parent vertex from which qv was entered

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
                            char ch = (char)(id[nb] + 1);
                            cur.push_back(ch);
                        }
                        cur.push_back((char)0); // delimiter
                        if (!best.empty()) {
                            size_t cmp_len = std::min(cur.size(), best.size());
                            int c = cur.compare(0, cmp_len, best, 0, cmp_len);
                            if (c > 0) { worse = true; break; }
                        }
                    }
                    if (!worse && (best.empty() || cur < best)) {
                        best = cur;
                    }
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

    size_t q_idx = 0;
    while (q_idx < all.size()) {
        PlanarTri g = all[q_idx++];
        for (int u = 0; u < V; ++u) {
            for (int v : g.adj[u]) {
                if (u >= v) continue;
                PlanarTri nxt;
                if (g.flip_edge(u, v, nxt)) {
                    std::string code = nxt.canonical_code();
                    if (seen.insert(code).second) {
                        all.push_back(std::move(nxt));
                    }
                }
            }
        }
    }
    return all;
}

int main() {
    for (int V = 4; V <= 12; ++V) {
        auto t0 = std::chrono::steady_clock::now();
        auto tris = enumerate_triangulations(V);
        auto t1 = std::chrono::steady_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        std::cout << "V=" << V << " (N=" << (V - 1) << "): count=" << tris.size()
                  << "  (" << ms << " ms)\n";
    }
    return 0;
}
