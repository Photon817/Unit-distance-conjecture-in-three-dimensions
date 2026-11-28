# 01 问题与界

## 问题

`f₃(n)` = n 个 R³ 中的点最多张成多少条单位距离。

- 下界：Ω(n^{4/3} log log n)（Erdős 格点 + r₃ 极值；本项目重做并优化常数）。
- 上界：O(n^{295/197+ε})，295/197 ≈ 1.4975（Zahl 2022）；d≥4 偶数维精确指数 (d−2)/(2d)。
- 猜想：f₃(n) = Θ(n^{4/3} log log n)。
  > **口径更正（30 号 §5.2）**：文献口径（Zahl, arXiv:1706.05118v3, Theorem 1.1 之后）是
  > “the conjectured optimal bound of `O(n^{4/3})`”，即 `f₃(n) = O(n^{4/3+ε})`。
  > `Θ(n^{4/3}loglog n)` 把下界的对数因子写进了猜想本体，是**更强**的陈述；
  > 而 12 号已把 `0.75 loglog` 降级为小尺度拟合。建议读作：上界 `O(n^{4/3+o(1)})` / 下界 `Ω(n^{4/3}loglog n)`。
  > 实践含义：**做到 `n^{4/3+ε}` 就算解决猜想**，不必匹配 `loglog`。

## 文献定位（2026-11-25 核实，两处必须修正）

1. **多项式分割 2011 年就给出 O(n^{3/2})**（Kaplan–Matoušek–Šafernová–Sharir 与 Zahl 独立），此后停滞十年。它不是缺口。
2. Zahl 2022 的 `n^{3/2−1/394}` 真正新工具是**把 R³ 中的圆切成伪线段 + 点圆关联界**，分割只是配套。
3. 2025 王虹–Zahl 的三维 Kakeya 证明靠**多尺度（multiscale）递归**——这才是当代前沿，与本项目强调的 scale 层一致。

结论：缺口在关联链的**分类步**与 scale 层，不在分割深度。

## 尺度不变量（比较构造的正确指标）

见证为整数点集 P⊂Z³，距离 s 缩放 1/s 为单位距离。

- `u³/n⁴ = (u/n^{4/3})³` **只在 n 相同时可比**；
- 跨 n 必须用 `u/n^{4/3}`，且对齐 s；
- 任何"提升"声明必须先扫基线超参（本项目在此犯过一次错，见 02）。

## 工程纪律（铁律，全程未破）

1. `specs/udhd.yaml` 是唯一真相源；statement + bounds + targets + encoding + tests 进 freeze hash。
2. hash 变 → verifier selftest 全量重跑。全程 hash 保持
   `f2e8d8a7…c38895` 未变（所有改进都在非冻结字段或工具层）。
3. 精确整数：`type(x) is int`，`|p−q|² == s²`，禁用浮点做见证。
4. 见证优先、负例自测（SCALE_MISMATCH / CLAIM_MISMATCH / NON_INTEGER / DUPLICATE / DIMENSION）。
5. 跨层隔离：proposer 在禁读 spec/verifier/search/ledger 的 audit-hook 子进程中生成。
6. 不编造：所有声明标注 PROVED / MEASURED / CONDITIONAL / OPEN / REFUTED。

## 插件接口

- `Verifier.check(spec, witness) -> Verdict`
- `Proposer.propose(spec, feedback, k)`
- `Search.run(spec, proposer, verifier, budget)`
- `Filter.accept(spec, witness, history)`

reward 从 `u/n²` 改为 `u/n²−1/d`，`normalize: fixed_n`；d=3_alt 用 `log(u)/log(n)`。
去重 `canonical_form: quotient_by_isometry`（平移×正交×缩放×点置换）。

## 四步法（用户诊断 "searches too late" 后的执行原则）

1. 钉死界；2. spec 最小 diff；3. 算子像测量（`support_audit.py`，200 次/算子）；
4. Gate 通过后才演化（`evolve.py`，斜率≈0 即停）；d=3 模板另起独立轨道。
