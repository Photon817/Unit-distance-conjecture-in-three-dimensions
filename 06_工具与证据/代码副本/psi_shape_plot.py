#!/usr/bin/env python3
"""Figure for doc 29: shape comparison for Psi, and the (eps, lambda) phase diagram."""
import json, math, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.normpath(os.path.join(HERE, "..", ".."))
rows = json.load(open(os.path.join(HERE, "..", "feed副本", "psi_shape_evidence.json")))
K = 12 * math.exp(0.5772156649) / math.pi          # 6.8032
COL = {"box": "#023047", "ball": "#c1121f", "ellipsoid": "#8ecae6",
       "octahedron": "#606c38", "shell": "#fb8500", "plate": "#8338ec",
       "ball_cyl": "#219ebc"}

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.4))

for k in COL:
    xs = [r["B"] for r in rows if r["kind"] == k]
    ys = [r["psi"] for r in rows if r["kind"] == k]
    if xs:
        ax.plot(xs, ys, "o-", color=COL[k], label=k, lw=1.8, ms=7)
ax.set_xscale("log"); ax.set_xlabel("B  (lattice body scale)"); ax.set_ylabel(r"$\max_N \Psi$")
ax.set_title(r"$\Psi=(DU^2)^{1/3}/(n\log\log n)$ : the ball beats the cube at every scale")
ax.legend(fontsize=8, ncol=2); ax.grid(alpha=.25, which="both")

for k in COL:
    xs = [r["eps"] for r in rows if r["kind"] == k]
    ys = [r["lam"] for r in rows if r["kind"] == k]
    if xs:
        ax2.scatter(xs, ys, s=55, color=COL[k], label=k, edgecolors="k", linewidths=.4)
e = [i / 1000 for i in range(20, 600)]
for psi, st, c in ((1.15, "-", "#c1121f"), (1.469, "--", "#606c38")):
    ax2.plot(e, [psi / x for x in e], st, color=c, lw=1.3,
             label=r"$\lambda=\Psi/\varepsilon$ (set $\Psi=%.3f$)" % psi)
ax2.set_xlim(0.05, 0.5); ax2.set_ylim(0, 1.1)
ax2.set_xlabel(r"$\varepsilon=U/(Dn)$  (mean direction multiplicity $/n$)")
ax2.set_ylabel(r"$\lambda=U/(n^{4/3}\log\log n)$")
ax2.set_title(r"phase diagram: high $\lambda$ forces $\varepsilon=\Theta(1)$")
ax2.legend(fontsize=7, loc="lower right"); ax2.grid(alpha=.25)

fig.tight_layout()
p = os.path.join(OUTDIR, "29_fig_shape_search.png")
fig.savefig(p, dpi=170)
print("figure:", p)
