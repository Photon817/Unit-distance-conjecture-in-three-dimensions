# 05 可调用证书（判据与证书 API）

文件：`ai4math/tools/certificates.py`。这是所有已证明/已测量/条件性陈述的单一 import 点。
每个函数返回普通 dict，含显式 `status` 字段：
`PROVED`（精确整数证书）/ `MEASURED`（有限见证）/ `CONDITIONAL`（需未证假设）/ `REFUTED`（反例）。

## 最小用法

```python
import sys; sys.path.insert(0, "tools")
from certificates import Certificates

c = Certificates(spec_path="specs/udhd.yaml")
c.selftest()                             # 20/20 全过
c.degree_bound(points, s)                # T1
c.box_certificate(s, B)                  # T2 + 等号情形
c.deficit_identity(points, s, B)         # 平移亏损
c.parity_fingerprint(points, s)          # L1（编码相关！）
c.energy_certificate(points, s)          # L2（编码无关）
c.commensurability(points, s)            # 修正指纹
c.report(points, s, B)                   # 一次全出
c.verify(points_list, s)                 # 冻结 verifier（仅编码内）
```

## 函数清单

| 方法 | status | 内容 | 限制 |
|---|---|---|---|
| `degree_bound(P,s)` | PROVED | `E ≤ (n−1)r₃(s²)/2` | 无 |
| `box_certificate(s,B)` | PROVED | `E ≤ U(s,B)`，等号 iff 整盒 | P⊂[0,B)³ |
| `deficit_identity(P,s,B)` | PROVED | `Δ=2(U−E)` | 无 |
| `parity_fingerprint(P,s)` | PROVED | 二分 + 奇偶权重 | **仅完全平方 s²** |
| `energy_certificate(P,s)` | PROVED | `A ≥ 4U²/r₃(s²)` | 无（编码无关） |
| `commensurability(P,s)` | PROVED-computable | Q-秩 ≤ 3 | **仅对整数点和边方向；不能处理一般实点集** |
| `two_adic_law(limit)` | PROVED | v₂(N) 偶 ⟺ 二分 | N≤120 自检 101 例 |
| `refutation()` | REFUTED | D3/N=66 等反例 | — |
| `verify(...)` | MEASURED | 冻结 verifier + selftest | 仅 s² 完全平方 |
| `report(P,s,B)` | MIXED | 上述全部汇总 | — |
| `selftest()` | — | 20 项精确断言 | 20/20 通过 |

## 关键警告（写死在 docstring 里）

```python
"""IMPORTANT (updated 2026-11-25): the bipartite/triangle-free fingerprint (L1)
holds ONLY inside the perfect-square encoding.  At non-square squared distance
N with v2(N) odd, D3 lattice sets are non-bipartite with U/n^{4/3} up to 1.50
(see reverse_implication.py).  Use commensurability as the encoding-independent
arithmetic fingerprint."""
```

**2026-11-25 追加（探针 4.5A）**：`commensurability()` 只在整数三元组上做边方向消元，
因此 (i) 秩恒 ≤3，(ii) 看不见连通分量之间的相对位移。对一般实点集须先做坐标嵌入，
并把**全部点差**（不只单位边方向）送入 Q-秩计算；字面 H2′ 已被非连通构造否证。
进一步，加精确桥点连通后（n=1001/1002，秩 6）仍否证“单个 rank-3 格”的连通版。
详见 `commensurability_probe.py` 与 `connected_bridge_probe.py`。

## 自检结果（2026-11-25）

- 2-adic dichotomy：101 例零失配
- T1/T2/deficit/L1/L2/commensurability 对 s=3(B=8)、5(B=12)、9(B=20) 全过
- refutation present：通过
- 冻结 spec hash 一致：`f2e8d8a7…c38895`；verifier 9/9

## 调用时的隔离原则

`certificates.py` 自身只读工具模块，不写盘、不改 spec。
需要 verifier 时用 `verify()`（临时 spec + 子进程语义由 verifier 保证）；
需要证明"格点法封顶"时先调用 `commensurability()`，
通过后再用 `degree_bound()` / `box_certificate()`，顺序不可颠倒。
