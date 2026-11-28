# unit-distance-r3 — 路线一：CRT 极值判别式与 r₃ 的最优常数

三维单位距离问题 $f_3(n)$ 的格点下界，本质上是三平方和表示数
$r_3(k)$ 的极值问题。本目录把这条路线完整跑通：

1. **精确 $r_3$ 引擎**：$O(\sqrt n\log\log n)$ 的素数筛法，$n=10^{13}$ 3 秒。
   三重验证：暴力枚举（$n\le5000$）、Gauss 类数恒等式（10127 个 $n\le20000$）、
   平均律 $\overline{g}\to2\pi$（$10^7$ 时 6.2832）。
2. **CRT 构造**（Chowla/Erdős）：$n\equiv-1\pmod p$（所有奇素数 $p\le y$），
   取 $n=2Pm-1$ 无平方、$n\equiv1\pmod4$，于是 $\chi_{-4n}(p)=+1$ 对所有 $p\le y$。
3. **主结果**：

   $$g(n):=\frac{r_3(n)}{\sqrt n}\approx\frac{12e^\gamma}{\pi}\ln y_{\rm eff}
   =6.8032\ln y_{\rm eff}$$

   渐近常数是 $12e^\gamma/\pi=6.803$（不是 10）；记录值 $\approx10\ln\ln n$
   是有限尺寸极值统计，修正因子 $1+\ln\ln\ln n/\ln\ln n$，衰减极慢。
   常数是 $e^\gamma/2$ 而非 $e^\gamma$，因为 $\chi(2)=0$。
4. **几何**：球面整点两两平方距离恒为偶数 ⇒ **无单位弦**（无三角形）；
   立方体窗口 $L\approx2.25\sqrt n$ 时几何效率 $\approx0.10$，即
   $f_3(N)\approx0.68\,N^{4/3}\ln\ln N$。

完整推导、数据表与战略含义见 [报告_路线一.md](报告_路线一.md)，图见
[route1_figure.png](route1_figure.png)。

## 文件

| 文件 | 作用 |
|---|---|
| `r3tools.py` | 素数筛、模平方根、精确 r₃、类数、CRT、球面枚举 |
| `proto_validate.py` | r₃ 与类数恒等式的暴力验证 |
| `route1.py` | CRT 序列主实验（y=5..37） |
| `run_y41.py` | 扩展点 y=41 |
| `records.py` | 枚举 n≤1e7 的全部 r₃，提取真实记录 |
| `geometry.py` | 球面整点、单位弦、立方体精确边数 |
| `make_figure.py` | 生成图和 `route1_table.csv` |
| `square_trick.py` | 方向一：平方技巧定理的构造与数值 |
| `make_figure_dir1.py` | 三档构造对比图 |
| `报告_路线一.md` | 路线一完整报告 |
| `方向一与方向二.md` | 研究备忘录：幸运 n 的定理化 + 逆定理纲领 |
| `paper_square_trick.md` | 正式短文：平方技巧定理 + Hurwitz 下界 + 数值表 |
| `方向二_周期构型最优常数与条件定理.md` | 穷举最优常数、N=r₃/2 证明、A″ 两版本、条件定理与更正 |
| `test_conjB.py` | 周期构型效率/三角形计数 |
| `enumerate_periodic.py` | 穷举 m≤4, d≤6 的最优周期构型 |

## 复现

```bash
PY=/Users/jiaoyu/.dsh/dsh-runtimes/dsh-primary-runtime/dependencies/python/bin/python3
$PY proto_validate.py
$PY route1.py
$PY records.py
$PY geometry.py
$PY make_figure.py
```
