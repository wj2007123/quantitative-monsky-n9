# Quantitative Monsky Problem ($n = 9$): Certified $17.54\times$ Upper Bound, Fixed-Topology Minimax, and Pure-Integer Elimination of $2.33\text{M}$ Topologies

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25288391.svg)](https://doi.org/10.5281/zenodo.25288391)

**English** | [简体中文](README_zh.md)

![Comparison between previous best tilted-strip bound and new certified record](results/figures/world_record_comparison.png)

Machine-certified algebraic upper bound, exact fixed-topology minimax & rigidity proof, and **100% zero-floating-point pure-integer 7D interval lower-bound elimination** (2,326,091 non-isomorphic topologies Q.E.D.) for the **Quantitative Monsky Problem at $n = 9$**:

$$\Delta(9) = \min_{D \in \mathcal{D}_9} \left(\max_i a_i - \min_i a_i\right)$$

where $\mathcal{D}_9$ denotes the space of all valid dissections of the unit square $[0,1]^2$ into $9$ nondegenerate triangles (allowing interior T-junctions / non-edge-to-edge dissections).

---

## Headline Result

We improve the September 2026 upper bound of M. Li ([arXiv:2609.22693](https://arxiv.org/abs/2609.22693), tilted-strip construction $r_9 \approx 0.000127349686$) by a factor of **$17.54\times$** (**94.3% reduction**):

$$\Delta(9) \le r_* = \mathbf{0.00000726005590512509153342794756355581288129388358\ldots}$$

| Property | Previous Best (`arXiv:2609.22693`) | **This Repository** |
|---|---|---|
| Topology | Tilted-strip $7+2$ (separable chord $EF$) | **Primitive 4-side nested-T (`cpp_N11_B8_t3_g2431_0`)** |
| Skeleton Layer | $N=11$ ($b=4, t=3, j=0$, acyclic) | $N=11$ ($b=4, t=3, j=0$, acyclic, **non-separable**) |
| Area Multiset | $5H + 4L$ | $5H + 4L$ ($H = \frac{1+4r_*}{9},\; L = \frac{1-5r_*}{9}$) |
| Certified Upper Bound | `0.00012734968612835533...` | **`0.00000726005590512509...`** (**$17.54\times$ smaller**) |
| Minimal Polynomial | Irreducible degree 4 over $\mathbb{Q}$ | **Irreducible degree 15 over $\mathbb{Q}$** |
| Fixed-Topology Minimax | Proven exact ($r_9$) | **Proven exact ($r_*$) + unique area-vector rigidity** |

> **Rigorous Scope Statement (v2.0.0):** The following three results are **100% formally certified with zero floating-point trust**: (1) the upper bound $\Delta(9) \le r_* = 7.2600559\ldots \times 10^{-6}$ ($17.54\times$ smaller than `arXiv:2609.22693`); (2) the exact fixed-topology minimax & area-vector rigidity theorem within `cpp_N11_B8_t3_g2431_0`; and (3) **NEW in v2.0.0**: pure-integer 7D Schur-complement interval elimination of **2,326,091** unique topologies across all of $N=8$ ($j=3$), $N=9$ ($j=2$), $N=10$ ($j=1$), and $N=11$ with $t \in \{0,1\}$ at threshold $R \le 1/100000$, rigorously proving that **every global minimizer of $\Delta(9)$ must satisfy $j = 0$ ($N=11$, zero free interior vertices) and $t \ge 2$ (at least two interior T-junctions)**, and that **all edge-to-edge triangulations ($t=0$) are strictly suboptimal**. Only the final frontier $N=11, B \in \{4..9\}$ ($t \in \{2..7\}$) remains to complete the full global lower bound $\Delta(9) \ge r_*$ (currently supported by exhaustive numerical screening + 40-start deep re-scans).

---

## Pure-Integer Exact Global Lower-Bound Elimination (New in `v2.0.0`)

Using a **100% zero-floating-point 128-bit integer (`__int128`) 7D multiaffine Schur-complement interval engine** (`src/cpp/prove_interval_n9.cpp`, with 64-bit `uint64_t` dyadic depth guards + exact collinear T-junction chain bijection) paired with an **independent arbitrary-precision Python `int` fallback & bit-exact auditor** (`src/verify_interval_cert_py.py`), we rigorously eliminated **2,326,091 unique topologies** (**122,751,417 exact 7D dyadic boxes**, zero unresolved):

| Certified Layer (OEIS A000109) | Unique Topologies | Threshold | C++ 128-bit Eliminated | Python `int` Fallback | Unresolved | Exact 7D Boxes |
|---|---:|---|---:|---:|---:|---:|
| $N=8$ ($j=3, B\in\{4,5\}$, 50 graphs) | 473 | $R \le 1/3000$ & $1/100000$ | 473 | 0 | **0** | 112,649 |
| $N=9$ ($j=2, B\in\{4..7\}$, 233 graphs) | 77,208 | $R \le 1/50000$ & $1/100000$ | 77,207 | 1 / 1 | **0** | 7,226,148 |
| $N=10$ ($j=1, B\in\{4..9\}$, 1,249 graphs) | 2,219,319 | $R \le 1/100000$ | 2,219,171 | 148 / 148 | **0** | 113,001,523 |
| $N=11, B=11$ ($j=0, t=0$, 7,595 graphs) | 1,977 | $R \le 1/100000$ | 1,977 | 0 | **0** | 120,981 |
| $N=11, B=10$ ($j=0, t=1$, 7,595 graphs) | 27,114 | $R \le 1/100000$ | 27,114 | 0 | **0** | 2,290,116 |
| **Total Certified Q.E.D.** | **2,326,091** | **$R \le 1/100000$** | **2,325,942** | **149 / 149** | **0** | **122,751,417** |

- **Independent Cross-Audit & Anti-False-Elimination Soundness:** 628/628 cross-layer bit-exact Python `int` matches, 5,200/5,200 exact rational signed-area sum checks ($\sum_{i=1}^9 2\operatorname{Area}_{\text{signed}}(T_i(u)) \equiv +2$), exact $\mathbb{Q}$ Schur determinant identity checks, and reverse soundness tests confirming real dissections survive when $R_{\text{th}} > R(D)$ ($N=8$ at $1/1000$, $N=9$ at $1/20000$, and the real $n=9$ champion $7.26\times 10^{-6}$ at $1/100000$).
- **Proven Structural Theorem:** *Every global minimizer of $\Delta(9)$ satisfies $j = 0$ ($N=11$) and $t \ge 2$; all edge-to-edge triangulations ($t=0$) and single-T-junction dissections ($t=1$) satisfy $R > 1/100000 > r_*$.*

### Reproducing the Pure-Integer Interval Elimination
```bash
g++ -O3 -march=native -std=c++17 -pthread src/cpp/prove_interval_n9.cpp -o prove_interval_n9
./prove_interval_n9 8 12 100000 500000 results/cert_exact_N8_R100000.jsonl 4 5 0
./prove_interval_n9 11 12 100000 500000 results/cert_exact_N11_B11_R100000.jsonl 11 11 0
python src/verify_interval_cert_py.py results/cert_exact_N8_R100000.jsonl 100000 --all
python src/verify_interval_cert_py.py results/cert_exact_N9_ovf_R100000.jsonl 100000 --resolve-unresolved
```

---

## Instant Independent Verification

### Option 1: Zero-Dependency Stdlib Verifier (< 5 ms)
Uses **only** Python 3's built-in `fractions.Fraction` (no `numpy`, `scipy`, or `sympy`):
```bash
python verify_world_record_standalone.py
```

### Option 2: Complete 5-Stage Proof & Certification Suite (~16 s)
```bash
pip install -r requirements.txt
python verify_all.py
```
`verify_all.py` executes five independent zero-cheating checks:
1. **Adversarial Cheat-Detection Tests** (`tests/test_verifier.py`): 9/9 tests catching $10^{-30}$ compensated overlap+gap cheats, duplicates, out-of-bounds vertices, degenerate zero-area pieces, and gaps.
2. **Baseline Reproduction** (`src/baseline_n9.py`): Exact algebraic reproduction of `arXiv:2609.22693` for $n=5$, $n=7$, and $n=9$ ($r_9$).
3. **Standalone Exact Rational Witnesses** (`verify_world_record_standalone.py`): 8-digit compact rational witness ($R = 7.2617\times 10^{-6}$) and 28-digit witness ($R = 7.2600559\times 10^{-6}$), verified via exact 2D Minkowski Separating Axis Theorem (SAT), exact area sum $= 1$, and exact $p_9(R) > 0 \iff R < r_9$.
4. **Pure-Algebra $\mathbb{Q}(r_*)$ Certification** (`src/certify_champion.py`): Symbolic resultant $\to$ irreducible degree-15 polynomial $P_{15}(r)$ $\to$ Sturm root isolation $\to$ exact linear GCD over $\mathbb{Q}(r_*)$ (no numerical input) $\to$ exact verification that all 9 areas equal $\{5H_*, 4L_*\}$ identically and all 36 triangle pairs are SAT-disjoint.
5. **Fixed-Topology Minimax & Rigidity Proof** (`src/certify_fixed_topology_minimax.py`): 100% exact `Fraction` interval arithmetic + automatic differentiation proof (0.18 s) showing that over **arbitrary continuous positive areas** in topology `cpp_N11_B8_t3_g2431_0` (no two-level ansatz), every legal dissection satisfies $R(D) \ge r_*$, with equality forcing the unique area vector $(L_*, L_*, H_*, H_*, H_*, L_*, L_*, H_*, H_*)$ and $u_0 = \frac{1}{2}$.

---

## Exact Construction Details

- **Square corners:** $P=(0,0),\; Q=(1,0),\; T=(1,1),\; S=(0,1)$
- **4 boundary nodes** (one on each side):
  $T_4 = (1-u_0)S + u_0 P$ ($u_0 = \frac{1}{2}$ exact), $T_5 = (1-u_1)P + u_1 Q$, $T_6 = (1-u_2)Q + u_2 T$, $T_7 = (1-u_3)T + u_3 S$
- **3 nested interior T-junctions:**
  $T_9 = (1-u_5)T_6 + u_5 T_5$, $T_8 = (1-u_4)T_7 + u_4 T_9$, $T_{10} = (1-u_6)S + u_6 T_8$
- **9 CCW triangles:**
  `T1(L)=(T4,P,T10)`, `T2(L)=(T4,T10,S)`, `T3(H)=(P,T5,T10)`, `T4(H)=(T5,Q,T6)`, `T5(H)=(T5,T9,T8)`, `T6(L)=(T5,T8,T10)`, `T7(L)=(T6,T,T7)`, `T8(H)=(T6,T7,T9)`, `T9(H)=(T7,S,T8)`

**Compact 8-digit exact rational witness** ($R = 7.261703569347 \times 10^{-6}$, $17.54\times$ smaller than $r_9$):
```text
u0 = 1/2
u1 = 28055447 / 100000000
u2 = 30888881 / 100000000
u3 = 3215317  / 10000000
u4 = 40629101 / 100000000
u5 = 37253287 / 100000000
u6 = 12694129 / 20000000
```

**Exact irreducible degree-15 minimal polynomial** $P_{15}(r_*) = 0$, unique real root in $(\frac{363}{5\times 10^7},\, \frac{727}{10^8})$:
```text
P_15(r) = 1762174503485440 r^15 + 9384905784950784 r^14 - 1450028572016640 r^13
        - 22938112675151872 r^12 - 16522678856503296 r^11 + 6876918830696448 r^10
        + 196125996929536 r^9 - 1324337677445376 r^8 + 449362778047488 r^7
        - 32849666181632 r^6 - 28437474328128 r^5 + 11041953479328 r^4
        - 1960197746992 r^3 + 175596564600 r^2 - 6931111182 r + 50311 = 0
```

---

## Exhaustive 4-Layer Screening & 40-Start Anti-Miss Audit

Every valid $n=9$ dissection satisfies $b + t + 2j = 7$ and $N = 11 - j \in \{8, 9, 10, 11\}$, and its augmented skeleton is a subgraph of a simple 3-connected maximal planar graph on $V = N+1$ vertices (OEIS A000109: `50, 233, 1249, 7595`).

### Pass 1: Complete 4-Layer C++ Screening (`src/cpp/search_n9_exhaustive.cpp`)
| Layer | Maximal Planar Graphs | Skeletons Checked | Unique Topologies | Certified Layer Best $R$ |
|---|---:|---:|---:|---|
| $N=8$ ($j=3$) | 50 / 50 | 1,285 | 473 | `0.000681516614` (matches LRZ 2020 $L_2$: `0.0009616` / `0.0011479`) |
| $N=9$ ($j=2$) | 233 / 233 | 110,210 | 69,844 | `0.000056239365` (matches Mansow 2003 $t=0$: `0.0001408`) |
| $N=10$ ($j=1$) | 1,249 / 1,249 | 3,817,343 | 1,584,954 | `0.000027476391` ($4.63\times$ better than $r_9$) |
| $N=11$ ($j=0$) | 7,595 / 7,595 | 84,688,367 | 5,768,530 | **`0.000007260056`** (**$17.54\times$ better than $r_9$**) |
| **Total** | **9,127 / 9,127 (100%)** | **88,617,205** | **7,423,801** | **Global Champion: `0.000007260055905...`** |

### Pass 2: Deep 40-Start Anti-Miss Re-Scan (`src/cpp/rescan_deep32.cpp`)
To guard against missed basins in cyclic T-junction or multi-modal topologies (>100M Levenberg-Marquardt solves):
- **$N=9$ all cyclic T-junctions** (5,727 at 40 starts): best `0.00102400`
- **$N=10$ full layer** (1,570,880 topologies; all 526,328 cyclic at 40 starts, acyclic 12→40 starts): best `0.00002748` (best cyclic `0.00002937`)
- **$N=11$ high-potential slice $B \in [8,10]$** (867,014 topologies; all 231,230 cyclic at 40 starts, acyclic 12→40 starts): best **`0.000007260056`**
- **$N=11$ cyclic T-junctions $B \in [6,9]$** (1,931,185 topologies at 40 starts = 77M LM solves): best cyclic `0.000027280534`

### Curated Certified Sub-$r_9$ Leaderboard (`results/`)
| Rank | Certified Range $R$ | Layer | Notes |
|---:|---|---|---|
| **1** | **`0.000007260055905...`** | $N=11, B=8, t=3, j=0$ | **Champion ($17.54\times$)**, deg-15, fixed-topology minimax proven |
| 2 | `0.000012297455124...` | $N=11, B=7, t=4, j=0$ | Runner-up ($10.36\times$), non-separable 4-corner wrap ([figure](results/figures/record_runnerup_1p23e-5.png)) |
| 3 | `0.000027476391189...` | $N=10, B=6, t=3, j=1$ | Best $j=1$ ($4.63\times$) |
| 4 | `0.000029374776108...` | $N=10, B=7, t=2, j=1$ | Degree-6 irreducible polynomial (also realized by cyclic T-junction) |
| 5 | `0.000056239365216...` | $N=9, B=5, t=2, j=2$ | Best $j=2$ ($2.26\times$) |
| 6 | `0.000105076702652...` | $N=10, B=8, t=1, j=1$ | Clean cubic $1792r^3 + 8160r^2 + 9516r - 1 = 0$ |
| 7 | `0.000125208898953...` | $N=11, B=8, t=3, j=0$ | Alternate sign pattern `(+, -, +, -, -, +)` inside tilted-strip |

---

## Repository Structure

```text
.
├── verify_world_record_standalone.py          # Zero-dependency stdlib Fraction verifier (<5 ms)
├── verify_all.py                              # One-command 5-stage proof suite
├── CITATION.cff / .zenodo.json                # Standard GitHub & Zenodo citation metadata
├── requirements.txt / LICENSE
├── src/
│   ├── verifier.py                            # 4-tier zero-cheating verifier (Fraction, Q(alpha), mpmath, float64)
│   ├── baseline_n9.py                         # Exact algebraic certification of arXiv:2609.22693 baselines
│   ├── certify_champion.py                    # Pure-algebra Q(r_*) degree-15 certification (no floats)
│   ├── certify_fixed_topology_minimax.py      # Exact rational interval fixed-topology minimax & rigidity proof
│   ├── topology.py                            # Unified multiaffine (I - M)X = B topology engine (supports cycles)
│   ├── minimax.py                             # Multi-start L2 + Trust-Region SLP minimax solver
│   ├── audit_record.py                        # Zero-shared-code SymPy Polygon audit & plotting
│   ├── make_comparison_figure.py              # Side-by-side comparison figure generator
│   ├── verify_interval_cert_py.py             # Independent arbitrary-precision Python int verifier & overflow resolver
│   └── cpp/
│       ├── test_enum_triangulations.cpp       # Exact OEIS A000109 maximal planar graph verifier
│       ├── search_n9_exhaustive.cpp           # Multithreaded C++17 exhaustive skeleton enumerator + LM screener
│       ├── rescan_deep32.cpp                  # 40-start cyclic & deep anti-miss C++ re-scanner
│       └── prove_interval_n9.cpp              # 128-bit integer 7D Schur-complement interval prover (uint64 dyadic depth guard)
├── tests/
│   └── test_verifier.py                       # 9 adversarial cheat-detection unit tests
└── results/
    ├── EXACT_ALGEBRAIC_CERTIFICATE_DEG15_7p26e-6.json
    ├── FIXED_TOPOLOGY_MINIMAX_PROOF_CERT.json
    ├── ROUTE2_EXACT_LOWER_BOUND_SUMMARY.json  # Summary of 2,326,091 Q.E.D. pure-integer topology eliminations
    ├── cert_exact_*.jsonl / resolved_py_*.jsonl # Full N=8, N=11(B=11) + all 149 Python int overflow certs
    ├── baseline_n9_tilted_strip.json
    ├── WORLD_RECORD_CERTIFIED_*.json          # Curated top certified configurations
    └── figures/                               # Comparison & certified dissection figures
```

### Reproducing the C++ Enumeration
Requires `g++` (C++17, pthreads):
```bash
g++ -O3 -march=native -std=c++17 -pthread src/cpp/search_n9_exhaustive.cpp -o search_n9_exhaustive
./search_n9_exhaustive 11 14 6 results/cpp_hits_N11_B8to11.jsonl 8 11 0.00015
python src/polish_cpp_hits.py results/cpp_hits_N11_B8to11.jsonl
```

---

## Acknowledgments & AI Tool Disclosure

AI coding and mathematical-reasoning assistants were used during exploratory search, C++17/Python verifier implementation, and documentation drafting. Every mathematical claim, algebraic certificate, fixed-topology minimax bound, and pure-integer interval exclusion in this repository is deterministically verified with zero floating-point trust by self-contained scripts and reviewed by the author, who takes full responsibility for all results.

---

## References
- P. Monsky (1970), *On Dividing a Square Into Triangles*, Amer. Math. Monthly 77(2), 161–164.
- J.-P. Labbé, G. Rote, G. M. Ziegler (2020), *Area Difference Bounds for Dissections of a Square into an Odd Number of Triangles*, Experimental Mathematics 29(3), 253–275 ([arXiv:1708.02891](https://arxiv.org/abs/1708.02891)).
- M. Li (2026), *Exact Area-Range Minima in the Quantitative Monsky Problem for Five and Seven Triangles*, [arXiv:2609.22693](https://arxiv.org/abs/2609.22693).
- W. Ji (2026), *Quantitative Monsky Problem: Doubly-Exponential Upper Bound $\Delta(n) \le \exp(-c \cdot 2^{n/4})$ and Certified Exact Rational Records for $n = 11\ldots 31$*, Zenodo, [10.5281/zenodo.25292557](https://doi.org/10.5281/zenodo.25292557) ([companion repo](https://github.com/wj2007123/quantitative-monsky-doubly-exponential)).

---

## Citation

If you use this software, exact algebraic certificates, or dissection coordinates in your work, please cite:

```bibtex
@software{ji_2026_quantitative_monsky_n9,
  author       = {Ji, Wangkailai},
  title        = {{Quantitative Monsky Problem (n = 9): Certified 17.54x Improved Upper Bound, Fixed-Topology Minimax Proof, and Pure-Integer Elimination of 2.33M Topologies}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v2.0.0},
  doi          = {10.5281/zenodo.25288391},
  url          = {https://doi.org/10.5281/zenodo.25288391}
}
```
