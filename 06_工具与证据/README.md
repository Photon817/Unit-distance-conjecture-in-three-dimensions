# 06 工具与证据清单

工作目录 `/Users/jiaoyu/WorkBuddy/2026-11-24-19-40-33/ai4math`
（以下命令均在此目录执行）。

## 核心基础设施

| 文件 | 作用 |
|---|---|
| `specs/udhd.yaml` | 唯一真相源，冻结 hash `f2e8d8a7…c38895` |
| `verifiers/udhd.py` | 精确校验器，9/9 selftest，5 类负例 |
| `propose/udhd.py`, `propose/template.py` | 结构化 proposer / 隔离模板 proposer |
| `search/loop.py` | 题无关搜索循环，audit-hook 隔离，SQLite 记账 |
| `filter/novelty.py` | SHA256 去重 + isometry novelty |

## 工具（按时间顺序）

| 工具 | 作用 | feed |
|---|---|---|
| `tools/support_audit.py` | 200 次/算子测 novelty_rate、Δexcess、等距轨道 | support_audit.json |
| `tools/evolve.py` | d4 fixed-n 演化，斜率≈0 停 | — |
| `tools/d3_template.py`, `template_audit.py`, `evolve_template.py` | d3 独立模板线，最佳 n=64,u=176 | — |
| `tools/scale_sweep.py` | 固定尺度扫描 | scale_sweep_d3.json |
| `tools/erdos_sphere.py` | 正交球面族逐 scale 投影验证 | erdos_sweep_d3.json |
| `tools/class_number_layer.py` | Hurwitz 类数盒构造，逐 scale verifier | class_number_probe.json |
| `tools/extremal_sphere.py` | 方案 A1 单球面 / A2 厚壳 | extremal_sphere.json |
| `tools/four_square_section.py` | 方案 B A₃/r₄ 截面 | four_square_section.json |
| `tools/box_side_opt.py` | 盒边长优化（公平基线，B/s≈2.2） | box_side_opt.json |
| `tools/crt_discriminant.py` | CRT 极值判别式，乘性 r₃ 公式 | crt_discriminant.json |
| `tools/inverse_stability.py` | T1/T2/亏损引理/压缩/稳定性 | inverse_stability.json |
| `tools/incidence_chain.py` | 三角形判据 + 共同邻居圆 + 关联链地图 | incidence_chain.json |
| `tools/parity_energy_fingerprint.py` | 2-adic 奇偶模板 + 球面能量 | parity_energy_fingerprint.json |
| `tools/reverse_implication.py` | **反向蕴含反例 + 2-adic 律 + 修正指纹** | reverse_implication.json |
| `代码副本/commensurability_probe.py` | **对易性探针：代数旋转 + 平移并集 + 全点差 Q-秩** | feed副本/commensurability_probe.json/.csv |
| `代码副本/connected_bridge_probe.py` | **连通化反例：精确桥点 + 16 次域 + 全点差秩** | feed副本/connected_bridge_probe.json |
| `代码副本/fill_factor_probe.py` | **因式分解 U/n^{4/3}=f·m/n^{1/3} + 填充率实测 + 8-立方核占比** | feed副本/fill_factor_probe.json |
| `代码副本/distance_spectrum_probe.py` | **旧窗口扫描：最优 N 非平方；结论已被无窗口引擎修正** | feed副本/distance_spectrum_probe.json |
| `代码副本/box_spectrum_v2.py` | **WP0 三路校验 + 无窗口全谱：轨道权重闭式、距离谱守恒、旧实现交叉复核** | ../../evidence/wp0_validation.json / box_spectrum_summary.json / box_spectrum_v2.csv |
| `代码副本/weighted_representations.py` | **WP2 无条件下界：r₃ 类数恒等式、CRT 分裂、权重不等式、C(ρ)** | feed副本/weighted_crt_sequences.json |
| `代码副本/incidence_toy_models.py` | **WP3 精确圆分类：四量、六构型、否证两个旧圆断言** | feed副本/incidence_toy_models.json |
| `代码副本/nonlattice_search.py` | **WP4 非格点搜索：4 族 127 候选、100 嵌入种子完整失败统计** | feed副本/nonlattice_candidates.json |
| `代码副本/nonlattice_verify.py` | **WP4 独立验证：方向直方图 + 矩恒等式，24 精确候选零差异** | feed副本/nonlattice_verification.json |
| `代码副本/degree_moment_probe.py` | **WP5a 二阶矩：U 闭式 vs 度数求和、cherry↔圆关联恒等式、奇数 N 无三角形、球壳复杂度 K、局部密度 L、圆重数** | feed副本/degree_moment_evidence.json |
| `代码副本/lstar_counterexample_probe.py` | **WP5b 判定：奇数 N 星形精确反例（最小 9 点）、盒+星形可加性，L★ REFUTED** | feed副本/lstar_counterexample_evidence.json |
| `代码副本/circle_shell_probe.py` | **WP5c：圆族互异枚举，单位球/平面含圆数 ≤ n 的小盒精确校验（7/7）** | feed副本/circle_shell_evidence.json |
| `代码副本/truncated_moment_probe.py` | **WP5d：D、Σd²、截断度矩比值，T★ 候选的 7/7 证伪测试** | feed副本/truncated_moment_evidence.json |
| `代码副本/chain_optimizer.py` | **WP5p：复原 Zahl §6.6 的 23 项 min-max，复算 `295/197` 与 7 项并列** | feed副本/chain_optimizer_evidence.json / chain_whatif_evidence.json |
| `代码副本/chain_whatif2.py` | **WP5p：三条灵敏度数字 `θ_all=0.166`/`θ_others=0.383`/残差 `0.376`** | feed副本/chain_whatif2_evidence.json |
| `代码副本/incidence_optimal_whatif.py` | **WP5q 判定：点–圆界换成猜想最优后指数不降（改善量 0），单杠杆关闭** | feed副本/incidence_optimal_whatif_evidence.json |
| `代码副本/cross_domain_probe.py` | **WP6 跨领域筛选：U/度数二阶矩/垂直平分面能量/平分面数/近单位壳/球面浓度；34 盒 + 23 星 + 1 拼接全精确** | feed副本/cross_domain_probe_evidence.json |
| `代码副本/bisector_route_probe.py` | **34 号路线 B：盒族 + 20 球壳的 `\|𝒫\|ℰ/n^{8/3}` 配平、Cauchy gap=1、loglog 指数核对** | feed副本/bisector_route_evidence.json |
| `代码副本/fourier_route_probe.py` | **34 号路线 C：`Z_q³` 离散 Fourier 恒等式 12/12 精确验证 + Parseval + 频谱分解（无符号抵消诊断）** | feed副本/fourier_route_evidence.json |
| `代码副本/heuristic_reverse_probe.py` | **35 号：四条非严格论证的逆推引理反例检验（P1 hub 度、P2 格点片凸性、P3 子集 λ 衰减、P4 并集 λ 不超）** | feed副本/heuristic_reverse_evidence.json |
| `代码副本/construction_search.py` | **36 号：6 族精确构造搜索（cubic/fcc/bcc 球、删点、CRT、层移）+ Z³ 剪切刚性（原边保留 16.7%）** | feed副本/construction_search_evidence.json |
| `tools/certificates.py` | **可调用证书 API（20/20 selftest）** | — |

## 关键证据数值

- 账本：112 runs（含 24 个 reverse-* 行）；spec hash 未变；verifier selftest 9/9。
- CRT：平均 g→2π（N=3000 实测 6.28198）；极值 g→3e^γ log log（k=24 比值 1.004）。
- 公平比较最优盒：s=231,B=508 → u/n^{4/3}=1.5243。
- 非平方反例：D3,N=66,B=16 → n=2048,U=38952,U/n^{4/3}=1.4977，**非二分**，Q-秩=3。
- 对易性反例：cubic,N=26,B=10 → n=1000,U=14472,U/n^{4/3}=1.4472，两个 500 点分量；
  分量独立平移 `(0,0,0)`/`(√2,√3,√5)` 后，旧 API 秩 3，**全点差秩 4**。字面 H2′ 对非连通集为假。
- 连通化反例：单桥 → n=1001,U=14474,U/n^{4/3}=1.4455；双桥 → n=1002,U=14476,U/n^{4/3}=1.4437；
  两者连通，**全点差秩均 6**，不含于任何单个 rank-3 格。H2′ 的连通单格版也为假。
- 填充率（2026-11-26）：恒等式 `U/n^{4/3} = f·m/n^{1/3}`（f = U/(n·m)，m 为实现的无向方向数）。
  盒族闭式 `U = Σ_v Π(B−|v_i|)`（已逐位验证）。实测 f 只依赖形状：`(20,8)/(40,16)` 均 0.6000，
  `(20,10)/(40,20)` 均 0.4360，`(30,12)/(60,24)` 均 0.4929。
- 8-立方核占比：`B=20,s=9` → 1.0e-3（=((B−2s)/B)³），`B=40,s=18` → 1.0e-3。
  即"大周期核"路线不可能给出 o(n) 例外。
- 方向多重度均衡：`B=20,s=9` 的 `max r_v/mean=1.24`、`A_unit/(U²/m)=1.006`，**无热门方向**。
- 全能量：`A/n³ = 0.1499`（n=1000）/`0.1491`（n=2744），L2 型下界 `4U²/r₃` 比 A 小 26–69 倍。
- WP0（2026-11-26）：B=2..8 全部 N 上三路计数一致；15 项旧数据抽查通过；20 个扫描尺度距离谱守恒且全局最优交叉复核通过。
- 无窗口全谱：B=10..200（步长 10），全局最优 N 全非平方；旧窗口在 B=60 漏掉 N=1154；
  旧平方比较含未声明的 `s<0.6B` 上限；`ratio/loglog n` 从 0.7353 增至 0.7876，
  旧 `0.75 log log n` 常数降级。详见 `11_命题审计与勘误.md`、`12_盒族全谱报告.md`。

## 可视化

- 仪表盘：`http://127.0.0.1:8765`（`/api/state` 返回 revision / counts / feed / witnesses）
- 点集查看器：`http://127.0.0.1:8765/points`（旋转/缩放/选点/度数直方图，浏览器端整数复算边数）
- feed 目录：`viz/feed/*.json`，共 12 份；新增 feed 均在 `viz/server.py` 有专用渲染分支。

## 复现命令

```bash
cd /Users/jiaoyu/WorkBuddy/2026-11-24-19-40-33/ai4math

python3 verifiers/udhd.py --spec specs/udhd.yaml --mode hash
python3 verifiers/udhd.py --spec specs/udhd.yaml --mode selftest
python3 tools/certificates.py --spec specs/udhd.yaml            # 20/20
python3 tools/reverse_implication.py --spec specs/udhd.yaml    # 反例 + 2-adic 律
python3 tools/parity_energy_fingerprint.py --spec specs/udhd.yaml
python3 tools/crt_discriminant.py --spec specs/udhd.yaml --count 24
python3 viz/server.py                                           # 后台服务
```

对易性探针（独立于 ai4math，输出到 `feed副本/`）：

```bash
cd "/Users/jiaoyu/Desktop/三维单位距离猜想/06_工具与证据/代码副本"
python3 commensurability_probe.py       # 61 个单格/随机子集 + 非连通反例
python3 connected_bridge_probe.py       # 精确桥点，连通反例，全点差秩 6
python3 box_spectrum_v2.py --validate-only  # WP0：B=2..8 三路计数 + 旧数据抽查
python3 box_spectrum_v2.py                  # 无窗口全谱，输出到 ../../evidence/
```

## 已知坑（避免重犯）

1. 跨 n 比 u³/n⁴ 是错的；用 u/n^{4/3} 并先扫基线超参。
2. compress_axis 首版保留原坐标（bug），已修正为 fibre 落到 0..k−1。
3. 稳定性探针基线必须真是极值构型；带随机空洞的盒非局部最优，小扰动会增边。
4. random control 曾采到整个宇宙（n 等于全集）；非平方构型不能塞进 verifier（编码外）。
5. 类数归一化 w(3)=3,w(4)=2；r₃ 公式偶数 s 要先除尽 2（4|s² ⇒ r₃(s²)=r₃((s/2)²)）。
6. 大 scale 盒见证会产生数百 MB JSON 拖死 viz——仅 n≤verify_cap 落盘。
