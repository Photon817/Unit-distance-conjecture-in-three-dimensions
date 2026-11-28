#!/usr/bin/env python3
"""Figure for doc 28: the (D*, lambda) locus and the scale-invariant Psi.

  D* = D / (n^(1/3) log log n)      lambda = U / (n^(4/3) log log n)
  Psi = (D* lambda^2)^(1/3)         level sets: lambda = sqrt(Psi^3 / D*)
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import direction_norm_probe as m

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.normpath(os.path.join(HERE, "..", ".."))

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.4))

for B, c in ((60, "#8ecae6"), (100, "#219ebc"), (200, "#023047")):
    n, L, tau, D, U, Q, MIN, S1 = m.sweep(B)
    xs, ys = [], []
    for N in U:
        xs.append(D[N] / (n ** (1.0 / 3.0) * L))
        ys.append(U[N] / (n ** (4.0 / 3.0) * L))
    ax.scatter(xs, ys, s=9, alpha=.55, color=c, edgecolors="none", label=f"B={B}  (n={n:,})")

d = [i / 100 for i in range(40, 620)]
for psi, st in ((1.00, ":"), (1.12, "-"), (2.0, "--")):
    ax.plot(d, [(psi ** 3 / x) ** .5 for x in d], st, color="#c1121f" if psi > 1 else "#606c38",
            lw=1.6, label=r"$\Psi=%.2f$" % psi)
ax.set_xlim(0, 6.2); ax.set_ylim(0, .95)
ax.set_xlabel(r"$D^\ast = D/(n^{1/3}\log\log n)$")
ax.set_ylabel(r"$\lambda = U/(n^{4/3}\log\log n)$")
ax.set_title(r"every box $[0,B)^3$, all $N$: $\Psi=(D^\ast\lambda^2)^{1/3}$ is the pull-back along hyperbolas")
ax.legend(fontsize=8, loc="upper right"); ax.grid(alpha=.25)

Bs, psis, lams, dss = [], [], [], []
for B in (10, 20, 30, 40, 50, 60, 80, 100, 120, 160, 200, 240):
    n, L, tau, D, U, Q, MIN, S1 = m.sweep(B)
    best = max(((D[N] * U[N] ** 2) ** (1 / 3.) / (n * L), N) for N in U)
    Bs.append(B); psis.append(best[0])
    lams.append(max(U[N] / (n ** (4 / 3.) * L) for N in U))
    dss.append(max(D[N] / (n ** (1 / 3.) * L) for N in U))
    print("B=%3d Psi*=%.4f lam_max=%.4f D*_max=%.4f" % (B, psis[-1], lams[-1], dss[-1]))

ax2.plot(Bs, psis, "o-", color="#c1121f", label=r"$\max_N \Psi$")
ax2.plot(Bs, lams, "s-", color="#023047", label=r"$\max_N \lambda$ (edge ratio)")
ax2.plot(Bs, dss, "^-", color="#606c38", label=r"$\max_N D^\ast$ (direction ratio)")
ax2.set_xscale("log"); ax2.set_xlabel("B  (n = B^3)"); ax2.set_ylim(0, 4.6)
ax2.set_title("the three maxima sit at different $N$: the trade-off")
ax2.legend(fontsize=8); ax2.grid(alpha=.25, which="both")

fig.tight_layout()
p = os.path.join(OUTDIR, "28_fig_direction_norm.png")
fig.savefig(p, dpi=170)
print("figure:", p)
