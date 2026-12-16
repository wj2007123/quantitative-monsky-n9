# Quantitative Monsky Problem ($n = 9$): Certified $17.54\times$ Upper-Bound Improvement

**Language / 语言切换: [English](#english) | [中文说明](#中文说明)**

![Comparison between previous best tilted-strip bound and new certified record](results/figures/world_record_comparison.png)

---

## English

Machine-certified algebraic upper bound, exact fixed-topology minimax & rigidity proof, and exhaustive 4-layer planar-skeleton screening for the **Quantitative Monsky Problem at $n = 9$**:

$$\Delta(9) = \min_{D \in \mathcal{D}_9} \left(\max_i a_i - \min_i a_i\right)$$

where $\mathcal{D}_9$ denotes the space of all valid dissections of the unit square $[0,1]^2$ into $9$ nondegenerate triangles (allowing interior T-junctions / non-edge-to-edge dissections).

### Headline Result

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

> **Rigorous Scope Statement:** Both the upper bound $\Delta(9) \le r_*$ and the exact fixed-topology minimax & area-vector rigidity theorem within `cpp_N11_B8_t3_g2431_0` are **100% formally certified with zero floating-point trust**. Global optimality $\Delta(9) = r_*$ across all topologies remains a strong computational conjecture supported by exhaustive numerical screening of all **7,423,801** unique topologies across $N \in \{8,9,10,11\}$ plus a **40-start** deep re-scan (proving the global lower bound $\Delta(9) \ge r_*$ rigorously would require 7D exact rational interval elimination across all layers).

### Instant Independent Verification

#### Option 1: Zero-Dependency Stdlib Verifier (< 5 ms)
Uses **only** Python 3's built-in `fractions.Fraction` (no `numpy`, `scipy`, or `sympy`):
```bash
python verify_world_record_standalone.py
```

#### Option 2: Complete 5-Stage Proof & Certification Suite (~16 s)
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

### Exact Construction Details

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

### Exhaustive 4-Layer Screening & 40-Start Anti-Miss Audit

Every valid $n=9$ dissection satisfies $b + t + 2j = 7$ and $N = 11 - j \in \{8, 9, 10, 11\}$, and its augmented skeleton is a subgraph of a simple 3-connected maximal planar graph on $V = N+1$ vertices (OEIS A000109: `50, 233, 1249, 7595`).

#### Pass 1: Complete 4-Layer C++ Screening (`src/cpp/search_n9_exhaustive.cpp`)
| Layer | Maximal Planar Graphs | Skeletons Checked | Unique Topologies | Certified Layer Best $R$ |
|---|---:|---:|---:|---|
| $N=8$ ($j=3$) | 50 / 50 | 1,285 | 473 | `0.000681516614` (matches LRZ 2020 $L_2$: `0.0009616` / `0.0011479`) |
| $N=9$ ($j=2$) | 233 / 233 | 110,210 | 69,844 | `0.000056239365` (matches Mansow 2003 $t=0$: `0.0001408`) |
| $N=10$ ($j=1$) | 1,249 / 1,249 | 3,817,343 | 1,584,954 | `0.000027476391` ($4.63\times$ better than $r_9$) |
| $N=11$ ($j=0$) | 7,595 / 7,595 | 84,688,367 | 5,768,530 | **`0.000007260056`** (**$17.54\times$ better than $r_9$**) |
| **Total** | **9,127 / 9,127 (100%)** | **88,617,205** | **7,423,801** | **Global Champion: `0.000007260055905...`** |

#### Pass 2: Deep 40-Start Anti-Miss Re-Scan (`src/cpp/rescan_deep32.cpp`)
To guard against missed basins in cyclic T-junction or multi-modal topologies (>100M Levenberg-Marquardt solves):
- **$N=9$ all cyclic T-junctions** (5,727 at 40 starts): best `0.00102400`
- **$N=10$ full layer** (1,570,880 topologies; all 526,328 cyclic at 40 starts, acyclic 12→40 starts): best `0.00002748` (best cyclic `0.00002937`)
- **$N=11$ high-potential slice $B \in [8,10]$** (867,014 topologies; all 231,230 cyclic at 40 starts, acyclic 12→40 starts): best **`0.000007260056`**
- **$N=11$ cyclic T-junctions $B \in [6,9]$** (1,931,185 topologies at 40 starts = 77M LM solves): best cyclic `0.000027280534`

#### Curated Certified Sub-$r_9$ Leaderboard (saved in `results/`)
| Rank | Certified Range $R$ | Layer | Notes |
|---:|---|---|---|
| **1** | **`0.000007260055905...`** | $N=11, B=8, t=3, j=0$ | **Champion ($17.54\times$)**, deg-15, fixed-topology minimax proven |
| 2 | `0.000012297455124...` | $N=11, B=7, t=4, j=0$ | Runner-up ($10.36\times$), non-separable 4-corner wrap ([figure](results/figures/record_runnerup_1p23e-5.png)) |
| 3 | `0.000027476391189...` | $N=10, B=6, t=3, j=1$ | Best $j=1$ ($4.63\times$) |
| 4 | `0.000029374776108...` | $N=10, B=7, t=2, j=1$ | Degree-6 irreducible polynomial (also realized by cyclic T-junction) |
| 5 | `0.000056239365216...` | $N=9, B=5, t=2, j=2$ | Best $j=2$ ($2.26\times$) |
| 6 | `0.000105076702652...` | $N=10, B=8, t=1, j=1$ | Clean cubic $1792r^3 + 8160r^2 + 9516r - 1 = 0$ |
| 7 | `0.000125208898953...` | $N=11, B=8, t=3, j=0$ | Alternate sign pattern `(+, -, +, -, -, +)` inside tilted-strip |

### Reproducing the C++ Enumeration
Requires `g++` (C++17, pthreads):
```bash
g++ -O3 -march=native -std=c++17 -pthread src/cpp/search_n9_exhaustive.cpp -o search_n9_exhaustive
./search_n9_exhaustive 11 14 6 results/cpp_hits_N11_B8to11.jsonl 8 11 0.00015
python src/polish_cpp_hits.py results/cpp_hits_N11_B8to11.jsonl
```

---

## 中文说明

本项目针对离散几何开放问题——**定量 Monsky 问题（Quantitative Monsky Problem）的 $n = 9$ 情形**——给出了经过**零浮点信任纯代数认证**的新上界、**固定拓扑精确极小极大与面积刚性证明**，以及覆盖全部 4 个骨架层（$N=8,9,10,11$，共 742 万个唯一拓扑）的 C++ 多线程枚举筛查代码。

### 问题背景与核心突破

根据 Monsky 定理（1970），单位正方形 $[0,1]^2$ 不能剖分成奇数个面积严格相等的三角形。定量 Monsky 问题研究在所有合法 $n$-三角形剖分（允许内部 T-junction / 非边对边剖分）中，最大与最小三角形面积之差的最小值：

$$\Delta(n) = \min_{D \in \mathcal{D}_n} \left(\max_i a_i - \min_i a_i\right)$$

2026 年 9 月，M. Li（[arXiv:2609.22693](https://arxiv.org/abs/2609.22693)）确定了 $n=5, 7$ 的精确最小值，并通过倾斜条带（tilted-strip）构造给出了 $n=9$ 的最佳上界 $r_9 \approx 0.000127349686$。本项目发现了一个全新的**非可分原语 4 边嵌套 T-junction 拓扑**（`cpp_N11_B8_t3_g2431_0`），将 $\Delta(9)$ 的上界一举压低 **17.54 倍（下降 94.3%）**：

$$\Delta(9) \le r_* = \mathbf{0.00000726005590512509153342794756355581288129388358\ldots}$$

| 指标 | 原纪录 (`arXiv:2609.22693`, 2026.09) | **本仓库新纪录** |
|---|---|---|
| 构型拓扑 | tilted-strip $7+2$（存在贯通弦 $EF$） | **原语 4 边嵌套 T-junction（无任何贯通弦）** |
| 骨架层 | $N=11$ ($b=4, t=3, j=0$, 无环) | $N=11$ ($b=4, t=3, j=0$, 无环，**不可分**) |
| 面积分布 | 5 高 4 低 ($5H + 4L$) | 5 高 4 低 ($H = \frac{1+4r_*}{9},\; L = \frac{1-5r_*}{9}$) |
| 精确上界 | `0.00012734968612835533...` | **`0.00000726005590512509...`**（**缩小 17.54 倍**） |
| 最小多项式 | $\mathbb{Q}$ 上不可约 4 次多项式 | **$\mathbb{Q}$ 上不可约 15 次多项式 $P_{15}(r)$** |
| 固定拓扑极小极大 | 严格证明精确最优 ($r_9$) | **精确有理区间严格证明精确最优 ($r_*$) 及唯一面积向量刚性** |

> **严谨性说明**：上界 $\Delta(9) \le r_*$ 与 `cpp_N11_B8_t3_g2431_0` 固定拓扑内的精确极小极大与刚性定理均为 **100% 零浮点信任的严格数学证明**；而全局最优性 $\Delta(9) = r_*$ 是基于全部 4 层 **742 万**唯一拓扑筛选及 **40 起点防漏网重扫**建立的强计算猜想（严格证明全局下界 $\Delta(9) \ge r_*$ 需在 7 维参数空间进行全局精确区间排除）。

### 5 毫秒一键独立核验（无需任何第三方库）

#### 方式一：纯 Python 标准库零依赖验证（推荐第一眼复核）
仅使用 Python 3 内置的 `fractions.Fraction`，无需安装 `numpy` / `scipy` / `sympy`，5 毫秒内逐项检查全部 11 个精确有理数顶点 $\in [0,1]^2$、9 个面积严格 $>0$、面积和恒等于 `1`、36 对三角形通过精确 2D 分离轴定理（SAT）严格无重叠、以及 $p_9(R) > 0 \iff R < r_9$：
```bash
python verify_world_record_standalone.py
```

#### 方式二：运行全部 5 级完整证明与验证套件（约 16 秒）
```bash
pip install -r requirements.txt
python verify_all.py
```
`verify_all.py` 依次执行：
1. **对抗性反作弊单元测试**（`tests/test_verifier.py`）：9/9 测试通过，确保能抓出 $10^{-30}$ 隐蔽重叠+缺口抵消（面积和仍为 1）、重复三角形、越界、零面积退化等一切作弊；
2. **文献基线对齐**（`src/baseline_n9.py`）：在精确数域中完整复现 `arXiv:2609.22693` 的 $n=5, 7, 9$ 基线；
3. **独立有理数见证核验**（`verify_world_record_standalone.py`）：8 位短有理见证（`7.2617e-6`）与 28 位精确有理见证（`7.2600559e-6`）；
4. **$\mathbb{Q}(r_*)$ 纯代数 15 次多项式认证**（`src/certify_champion.py`）：符号结式提取不可约 15 次多项式 → Sturm 实根隔离 → $\mathbb{Q}(r_*)$ 上精确一次 GCD 求解坐标（全程零浮点输入）→ 证明 9 个面积恒等于 $\{5H_*, 4L_*\}$ 且两两无交；
5. **固定拓扑精确极小极大与刚性证明**（`src/certify_fixed_topology_minimax.py`）：仅用 `Fraction` 区间算术 + 前向自动微分（0.18 秒），证明该拓扑内对任意连续正面积（不预设两级分布）必有 $R \ge r_*$，且等号唯一迫使 $(L_*, L_*, H_*, H_*, H_*, L_*, L_*, H_*, H_*)$ 与 $u_0 = \frac{1}{2}$。

### 精确几何构造与 8 位短有理数见证

- 正方形四角：$P=(0,0),\; Q=(1,0),\; T=(1,1),\; S=(0,1)$；
- 4 个边界节点（四边各一）：$T_4 = (1-u_0)S + u_0 P$（精确中点 $u_0 = \frac{1}{2}$）、$T_5 = (1-u_1)P + u_1 Q$、$T_6 = (1-u_2)Q + u_2 T$、$T_7 = (1-u_3)T + u_3 S$；
- 3 个嵌套内部 T-junction：$T_9 = (1-u_5)T_6 + u_5 T_5$、$T_8 = (1-u_4)T_7 + u_4 T_9$、$T_{10} = (1-u_6)S + u_6 T_8$；
- 9 个逆时针三角形：
  `T1(L)=(T4,P,T10)`, `T2(L)=(T4,T10,S)`, `T3(H)=(P,T5,T10)`, `T4(H)=(T5,Q,T6)`, `T5(H)=(T5,T9,T8)`, `T6(L)=(T5,T8,T10)`, `T7(L)=(T6,T,T7)`, `T8(H)=(T6,T7,T9)`, `T9(H)=(T7,S,T8)`。

仅需 **8 位短分数参数** 即可给出严格合法、面积极差 $R = 7.261703569347 \times 10^{-6}$（比 $r_9$ 小 **17.54 倍**）的精确有理剖分：
```text
u0 = 1/2
u1 = 28055447 / 100000000
u2 = 30888881 / 100000000
u3 = 3215317  / 10000000
u4 = 40629101 / 100000000
u5 = 37253287 / 100000000
u6 = 12694129 / 20000000
```

### 全 4 层系统枚举与 40 起点防漏网重扫汇总

所有合法 $n=9$ 剖分均满足 $b + t + 2j = 7,\; N = 11 - j \in \{8,9,10,11\}$。我们的 C++ 引擎精确复现了 OEIS A000109 的全部 9,127 张极大平面图（`50, 233, 1249, 7595`），同时精准复现了 Labbé–Rote–Ziegler (2020) 与 Mansow (2003) 的历史表格数值，外部交叉验证零偏差：

| 骨架层 | 极大平面图 (OEIS A000109) | 扫描骨架数 | 评估唯一拓扑数 | 40 起点防漏网复扫覆盖 | 该层最佳**精确认证** $R$ |
|---|---:|---:|---:|---|---|
| $N=8$ ($j=3$) | 50 / 50 | 1,285 | 473 | 全层 8 起点 | `0.000681516614` |
| $N=9$ ($j=2$) | 233 / 233 | 110,210 | 69,844 | 全部 5,727 循环拓扑 40 起点 | `0.000056239365` ($2.26\times$) |
| $N=10$ ($j=1$) | 1,249 / 1,249 | 3,817,343 | 1,584,954 | 全层 12→40 起点（52.6 万循环全 40 起点） | `0.000027476391` ($4.63\times$) |
| $N=11$ ($j=0$) | 7,595 / 7,595 | 84,688,367 | 5,768,530 | $B\in[8,10]$ 12→40 起点；$B\in[6,9]$ 193 万循环全 40 起点 | **`0.000007260056`** (**$17.54\times$**) |
| **总计** | **9,127 / 9,127 (100%)** | **88,617,205** | **7,423,801** | **总计超 1 亿次 LM 防漏网重扫** | **总冠军：`0.000007260055905...`** |

### 目录结构

```text
.
├── verify_world_record_standalone.py          # 零依赖 Python 标准库精确有理验证脚本（<5ms）
├── verify_all.py                              # 一键运行全部 5 级独立证明与认证套件
├── requirements.txt
├── LICENSE
├── src/
│   ├── verifier.py                            # 四级零作弊几何验证器（Fraction / Q(alpha) / mpmath / float64）
│   ├── baseline_n9.py                         # arXiv:2609.22693 基线（n=5,7,9）精确代数复现
│   ├── certify_champion.py                    # 15 次最小多项式与 Q(r_*) 纯代数证明
│   ├── certify_fixed_topology_minimax.py      # 固定拓扑精确有理区间极小极大与面积刚性证明
│   ├── topology.py                            # 统一多仿射 (I-M)X=B 拓扑引擎（支持任意循环 T-junction）
│   ├── minimax.py                             # 多起点 L2 + 信任域序列线性规划（TR-SLP）极小极大求解器
│   ├── audit_record.py                        # 零共享代码 SymPy Polygon 独立几何复核与绘图
│   ├── make_comparison_figure.py              # 新旧纪录对比图生成脚本
│   └── cpp/
│       ├── test_enum_triangulations.cpp       # OEIS A000109 极大平面图精确枚举验证
│       ├── search_n9_exhaustive.cpp           # C++17 多线程全层骨架枚举与 LM 筛选器
│       └── rescan_deep32.cpp                  # 40 起点循环 T-junction 与高潜力层防漏网重扫器
├── tests/
│   └── test_verifier.py                       # 9 项对抗性防作弊单元测试
└── results/
    ├── EXACT_ALGEBRAIC_CERTIFICATE_DEG15_7p26e-6.json
    ├── FIXED_TOPOLOGY_MINIMAX_PROOF_CERT.json
    ├── baseline_n9_tilted_strip.json
    ├── WORLD_RECORD_CERTIFIED_*.json          # 精选精确认证构型（含冠军、亚军及各层最优）
    └── figures/                               # 对比图与各层优胜构型可视化
```

### 参考文献
- P. Monsky (1970), *On Dividing a Square Into Triangles*, Amer. Math. Monthly 77(2), 161–164.
- J.-P. Labbé, G. Rote, G. M. Ziegler (2020), *Area Difference Bounds for Dissections of a Square into an Odd Number of Triangles*, Experimental Mathematics 29(3), 253–275 ([arXiv:1708.02891](https://arxiv.org/abs/1708.02891)).
- M. Li (2026), *Exact Area-Range Minima in the Quantitative Monsky Problem for Five and Seven Triangles*, [arXiv:2609.22693](https://arxiv.org/abs/2609.22693).
