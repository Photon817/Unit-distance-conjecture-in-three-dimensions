#!/usr/bin/env python3
"""下一插入点 T★（截断度二阶矩）的精确测试台。

对整数构型（单位距离 = sqrt(N)）计算最大度 D、Σd²、
截断矩 Σ min(d,τ)²（τ=n^(1/3) 与 τ=n^(1/3)·max(1,loglog n)），
并给出与 n^(5/3)(loglog n)^2 的比值。
"""
import argparse
import json
import math
import os


def reps3(N):
    R = math.isqrt(N)
    return [(x, y, z) for x in range(-R, R + 1)
            for y in range(-R, R + 1)
            for z in range(-R, R + 1) if x * x + y * y + z * z == N]


def d2(p, q):
    return sum((p[i] - q[i]) ** 2 for i in range(3))


def measure(points, N, label):
    n = len(points)
    deg = [0] * n
    U = 0
    for i in range(n):
        for j in range(i + 1, n):
            if d2(points[i], points[j]) == N:
                deg[i] += 1
                deg[j] += 1
                U += 1
    ll = math.log(math.log(n)) if n > 16 else 1.0
    tau1 = n ** (1.0 / 3.0)
    tau2 = tau1 * max(1.0, ll)
    s2 = sum(d * d for d in deg)
    t1 = sum(min(d, tau1) ** 2 for d in deg)
    t2 = sum(min(d, tau2) ** 2 for d in deg)
    return {
        "label": label,
        "N": N,
        "n": n,
        "U": U,
        "D": max(deg),
        "sum_d2": s2,
        "tau1": tau1,
        "truncated1": t1,
        "tau2": tau2,
        "truncated2": t2,
        "Tstar_ratio_tau1": t1 / (n ** (5.0 / 3.0) * max(1.0, ll) ** 2),
        "Tstar_ratio_tau2": t2 / (n ** (5.0 / 3.0) * max(1.0, ll) ** 2),
        "full_ratio": s2 / (n ** (5.0 / 3.0) * max(1.0, ll) ** 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--small", action="store_true")
    args = ap.parse_args()
    rows = []
    N = 11
    vec = reps3(N)
    rows.append(measure([(0, 0, 0)] + vec, N, "star_N11"))
    cases = [(4, 11), (6, 19)] if args.small else [(4, 11), (6, 19), (8, 27)]
    for B, NN in cases:
        v = reps3(NN)
        box = [(x, y, z) for x in range(B) for y in range(B) for z in range(B)]
        rows.append(measure(box, NN, f"box_B{B}_N{NN}"))
        T = 4 * math.isqrt(NN) + 4 * B + 16
        rows.append(measure([(0, 0, 0)] + v + [(T + x, y, z) for x in range(B)
                                               for y in range(B) for z in range(B)],
                            NN, f"box_star_B{B}_N{NN}"))
    out = {
        "scope": "L1 exact integer certificates; unit distance = sqrt(N)",
        "T_star": "sum_p min(d(p), n^(1/3) max(1,loglog n))^2 = O(n^(5/3)(loglog n)^2)?",
        "cases": rows,
    }
    path = os.path.normpath(os.path.join(os.path.dirname(__file__), "..", "feed副本",
                                         "truncated_moment_evidence.json"))
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("wrote", path)
    for r in rows:
        print(f"  {r['label']:18s} n={r['n']:4d} D={r['D']:4d} "
              f"full={r['full_ratio']:.3f} trunc1={r['Tstar_ratio_tau1']:.3f} "
              f"trunc2={r['Tstar_ratio_tau2']:.3f}")


if __name__ == "__main__":
    main()
