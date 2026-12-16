# 定量 Monsky 问题（$n = 9$）：经精确认证的 $17.54\times$ 上界突破

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25288391.svg)](https://doi.org/10.5281/zenodo.25288391)

[English](README.md) | **简体中文**

![新旧世界纪录构型对比图](results/figures/world_record_comparison.png)

本项目针对离散几何开放问题——**定量 Monsky 问题（Quantitative Monsky Problem）的 $n = 9$ 情形**——给出了经过**零浮点信任纯代数认证**的新上界、**固定拓扑精确极小极大与面积刚性证明**，以及覆盖全部 4 个骨架层（$N=8,9,10,11$，共 742 万个唯一拓扑）的 C++ 多线程枚举筛查代码。

---

## 问题背景与核心突破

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

> **严谨性声明**：上界 $\Delta(9) \le r_*$ 与 `cpp_N11_B8_t3_g2431_0` 固定拓扑内的精确极小极大及面积向量刚性定理均为 **100% 零浮点信任的严格数学证明**；而全局最优性 $\Delta(9) = r_*$ 是基于全部 4 层 **7,423,801** 个唯一拓扑筛查及 **40 起点防漏网重扫**建立的强计算猜想（严格证明全局下界 $\Delta(9) \ge r_*$ 需在 7 维参数空间进行全局精确区间排除）。

---

## 5 毫秒一键独立核验（无需任何第三方库）

### 方式一：纯 Python 标准库零依赖验证（< 5 ms）
仅使用 Python 3 内置的 `fractions.Fraction`，无需安装 `numpy` / `scipy` / `sympy`，5 毫秒内逐项检查全部 11 个精确有理数顶点 $\in [0,1]^2$、9 个面积严格 $>0$、面积和恒等于 `1`、36 对三角形通过精确 2D 分离轴定理（SAT）严格无重叠、以及 $p_9(R) > 0 \iff R < r_9$：
```bash
python verify_world_record_standalone.py
```

### 方式二：运行全部 5 级完整证明与认证套件（约 16 秒）
```bash
pip install -r requirements.txt
python verify_all.py
```
`verify_all.py` 依次执行 5 项独立检查：
1. **对抗性反作弊单元测试**（`tests/test_verifier.py`）：9/9 测试通过，确保能抓出 $10^{-30}$ 隐蔽重叠+缺口抵消（面积和仍为 1）、重复三角形、越界、零面积退化等一切作弊；
2. **文献基线对齐**（`src/baseline_n9.py`）：在精确数域中完整复现 `arXiv:2609.22693` 的 $n=5, 7, 9$ 基线；
3. **独立有理数见证核验**（`verify_world_record_standalone.py`）：8 位短有理见证（`7.2617e-6`）与 28 位精确有理见证（`7.2600559e-6`）；
4. **$\mathbb{Q}(r_*)$ 纯代数 15 次多项式认证**（`src/certify_champion.py`）：符号结式提取不可约 15 次多项式 → Sturm 实根隔离 → $\mathbb{Q}(r_*)$ 上精确一次 GCD 求解坐标（全程零浮点输入）→ 证明 9 个面积恒等于 $\{5H_*, 4L_*\}$ 且 36 对两两无交；
5. **固定拓扑精确极小极大与刚性证明**（`src/certify_fixed_topology_minimax.py`）：仅用 `Fraction` 区间算术 + 前向自动微分（0.18 秒），证明该拓扑内对任意连续正面积（不预设两级分布）必有 $R \ge r_*$，且等号唯一迫使 $(L_*, L_*, H_*, H_*, H_*, L_*, L_*, H_*, H_*)$ 与 $u_0 = \frac{1}{2}$。

---

## 精确几何构造与 8 位短有理数见证

- **正方形四角**：$P=(0,0),\; Q=(1,0),\; T=(1,1),\; S=(0,1)$；
- **4 个边界节点**（四边各一）：$T_4 = (1-u_0)S + u_0 P$（精确中点 $u_0 = \frac{1}{2}$）、$T_5 = (1-u_1)P + u_1 Q$、$T_6 = (1-u_2)Q + u_2 T$、$T_7 = (1-u_3)T + u_3 S$；
- **3 个嵌套内部 T-junction**：$T_9 = (1-u_5)T_6 + u_5 T_5$、$T_8 = (1-u_4)T_7 + u_4 T_9$、$T_{10} = (1-u_6)S + u_6 T_8$；
- **9 个逆时针三角形**：
  `T1(L)=(T4,P,T10)`, `T2(L)=(T4,T10,S)`, `T3(H)=(P,T5,T10)`, `T4(H)=(T5,Q,T6)`, `T5(H)=(T5,T9,T8)`, `T6(L)=(T5,T8,T10)`, `T7(L)=(T6,T,T7)`, `T8(H)=(T6,T7,T9)`, `T9(H)=(T7,S,T8)`。

**8 位短有理数见证**（面积极差 $R = 7.261703569347 \times 10^{-6}$，比 $r_9$ 小 **17.54 倍**）：
```text
u0 = 1/2
u1 = 28055447 / 100000000
u2 = 30888881 / 100000000
u3 = 3215317  / 10000000
u4 = 40629101 / 100000000
u5 = 37253287 / 100000000
u6 = 12694129 / 20000000
```

**精确不可约 15 次最小多项式** $P_{15}(r_*) = 0$，唯一实根位于 $(\frac{363}{5\times 10^7},\, \frac{727}{10^8})$：
```text
P_15(r) = 1762174503485440 r^15 + 9384905784950784 r^14 - 1450028572016640 r^13
        - 22938112675151872 r^12 - 16522678856503296 r^11 + 6876918830696448 r^10
        + 196125996929536 r^9 - 1324337677445376 r^8 + 449362778047488 r^7
        - 32849666181632 r^6 - 28437474328128 r^5 + 11041953479328 r^4
        - 1960197746992 r^3 + 175596564600 r^2 - 6931111182 r + 50311 = 0
```

---

## 全 4 层系统枚举与 40 起点防漏网重扫汇总

所有合法 $n=9$ 剖分均满足 $b + t + 2j = 7,\; N = 11 - j \in \{8,9,10,11\}$。我们的 C++ 引擎精确复现了 OEIS A000109 的全部 9,127 张极大平面图（`50, 233, 1249, 7595`），并一字不差地独立复现了 Labbé–Rote–Ziegler (2020) 与 Mansow (2003) 的历史表格数值：

| 骨架层 | 极大平面图 (OEIS A000109) | 扫描骨架数 | 评估唯一拓扑数 | 40 起点防漏网复扫覆盖 | 该层最佳**精确认证** $R$ |
|---|---:|---:|---:|---|---|
| $N=8$ ($j=3$) | 50 / 50 | 1,285 | 473 | 全层 8 起点 | `0.000681516614` |
| $N=9$ ($j=2$) | 233 / 233 | 110,210 | 69,844 | 全部 5,727 循环拓扑 40 起点 | `0.000056239365` ($2.26\times$) |
| $N=10$ ($j=1$) | 1,249 / 1,249 | 3,817,343 | 1,584,954 | 全层 12→40 起点（52.6 万循环全 40 起点） | `0.000027476391` ($4.63\times$) |
| $N=11$ ($j=0$) | 7,595 / 7,595 | 84,688,367 | 5,768,530 | $B\in[8,10]$ 12→40 起点；$B\in[6,9]$ 193 万循环全 40 起点 | **`0.000007260056`** (**$17.54\times$**) |
| **总计** | **9,127 / 9,127 (100%)** | **88,617,205** | **7,423,801** | **总计超 1 亿次 LM 防漏网重扫** | **总冠军：`0.000007260055905...`** |

### 精选已认证构型排行榜（保存在 `results/`）
| 排名 | 精确认证极差 $R$ | 骨架层 | 说明 |
|---:|---|---|---|
| **1** | **`0.000007260055905...`** | $N=11, B=8, t=3, j=0$ | **总冠军（$17.54\times$）**，15 次多项式，已证固定拓扑极小极大 |
| 2 | `0.000012297455124...` | $N=11, B=7, t=4, j=0$ | 亚军（$10.36\times$），非可分四角包络构型（[构型图](results/figures/record_runnerup_1p23e-5.png)） |
| 3 | `0.000027476391189...` | $N=10, B=6, t=3, j=1$ | $j=1$ 层最佳（$4.63\times$） |
| 4 | `0.000029374776108...` | $N=10, B=7, t=2, j=1$ | 不可约 6 次多项式（亦存在循环 T-junction 实现） |
| 5 | `0.000056239365216...` | $N=9, B=5, t=2, j=2$ | $j=2$ 层最佳（$2.26\times$） |
| 6 | `0.000105076702652...` | $N=10, B=8, t=1, j=1$ | 极简 3 次多项式 $1792r^3 + 8160r^2 + 9516r - 1 = 0$ |
| 7 | `0.000125208898953...` | $N=11, B=8, t=3, j=0$ | tilted-strip 族内反转方向序列 `(+, -, +, -, -, +)` |

---

## 目录结构

```text
.
├── verify_world_record_standalone.py          # 零依赖 Python 标准库精确有理验证脚本（<5ms）
├── verify_all.py                              # 一键运行全部 5 级独立证明与认证套件
├── CITATION.cff / .zenodo.json                # GitHub 与 Zenodo 标准学术引用元数据
├── requirements.txt / LICENSE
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

---

## 参考文献
- P. Monsky (1970), *On Dividing a Square Into Triangles*, Amer. Math. Monthly 77(2), 161–164.
- J.-P. Labbé, G. Rote, G. M. Ziegler (2020), *Area Difference Bounds for Dissections of a Square into an Odd Number of Triangles*, Experimental Mathematics 29(3), 253–275 ([arXiv:1708.02891](https://arxiv.org/abs/1708.02891)).
- M. Li (2026), *Exact Area-Range Minima in the Quantitative Monsky Problem for Five and Seven Triangles*, [arXiv:2609.22693](https://arxiv.org/abs/2609.22693).

---

## 引用方式（Citation）

如果你在研究中使用了本项目的代码、精确代数证书或剖分坐标，请按如下方式引用：

```bibtex
@software{ji_2026_quantitative_monsky_n9,
  author       = {Ji, Wangkailai},
  title        = {{Quantitative Monsky Problem (n = 9): Certified 17.54x Improved Upper Bound and Exact Fixed-Topology Minimax Proof}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v1.0.0},
  doi          = {10.5281/zenodo.25288391},
  url          = {https://doi.org/10.5281/zenodo.25288391}
}
```
