#!/usr/bin/env python3
"""路线 B 严格检验：垂直平分面计数 |P| 与能量 E 的 loglog 配平。

关键背景：33 号提 B1 |P|<=C n loglog n, B2 E<=C n^(5/3)(loglog n)^2，
由 Cauchy U^2<=|P|E 实际只给 U<=n^(4/3) L^(3/2)，多了 sqrt(L)。
本探针检验正确的配平形式 a+b=2，并比较两类极值机制：
  - 格点盒：|P|/n = O(1)，E/n^(5/3) = O(1/L^2)  -> |P|E ~ n^(8/3)/L^2
  - 球壳（所有平分面过球心）：|P| 可达 U，E ~ U -> |P|E ~ n^(8/3)
联合引理 |P|*E <= C n^(8/3) L^2 同时容纳两种机制。

全部精确整数运算；这是 L1/L2 筛选证据，不是 L0 定理。
"""
import argparse
import json
import math
import os
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "feed副本"))
if not os.path.isdir(OUT):
    OUT = "."

BOX_CASES = [
    (6, 11), (8, 59), (10, 41), (12, 131), (16, 251), (20, 395), (24, 563),
]
# (radius^2 M of sphere shell, unit squared distance N)
SHELL_CASES = [
    (9, 2), (25, 2), (49, 2), (81, 2), (121, 2), (169, 2), (225, 2),
    (65, 10), (125, 10), (169, 10), (225, 10), (325, 10),
    (9, 1), (25, 1), (49, 1), (81, 1), (121, 1),
    (49, 4), (121, 4), (225, 4),
]


def vecs_norm(N):
    R = math.isqrt(N)
    return [(x, y, z) for x in range(-R, R + 1)
            for y in range(-R, R + 1)
            for z in range(-R, R + 1) if x * x + y * y + z * z == N]


def canon(v):
    g = 0
    for t in v:
        g = math.gcd(g, abs(t))
    if g == 0:
        return None
    v0 = tuple(t // g for t in v)
    for t in v0:
        if t:
            if t < 0:
                v0 = tuple(-s for s in v0)
            break
    return v0


def pos_side(v):
    for t in v:
        if t:
            return t > 0
    return False


def stats(pts, edges):
    """edges: list of (p,q) unordered unit edges. Returns exact invariants."""
    deg = defaultdict(int)
    bis = defaultdict(int)
    for p, q in edges:
        deg[p] += 1
        deg[q] += 1
        v = tuple(q[i] - p[i] for i in range(3))
        v0 = canon(v)
        c2 = sum((p[i] + q[i]) * v0[i] for i in range(3))  # doubled offset
        bis[(v0, c2)] += 1
    U = len(edges)
    Pcnt = len(bis)
    E = sum(b * b for b in bis.values())
    maxb = max(bis.values()) if bis else 0
    return U, Pcnt, E, maxb


def box_case(B, N):
    pts = [(x, y, z) for x in range(B) for y in range(B) for z in range(B)]
    edges = []
    for v in vecs_norm(N):
        if not pos_side(v):
            continue
        lo = [max(0, -v[i]) for i in range(3)]
        hi = [B - 1 - max(0, v[i]) for i in range(3)]
        if any(lo[i] > hi[i] for i in range(3)):
            continue
        for x in range(lo[0], hi[0] + 1):
            for y in range(lo[1], hi[1] + 1):
                for z in range(lo[2], hi[2] + 1):
                    p = (x, y, z)
                    edges.append((p, (x + v[0], y + v[1], z + v[2])))
    n = len(pts)
    U, Pcnt, E, maxb = stats(pts, edges)
    L = math.log(math.log(n)) if n > 16 else None
    return pack("box", B, N, n, U, Pcnt, E, maxb, L,
                {"B": B, "N": N})


def shell_case(M, N):
    """Sphere shell {p: |p|^2=M}; unit edges |p-q|^2=N.
    All bisector planes pass through origin (|p|=|q|), so c2=0 always.
    Hence number of bisector planes <= number of primitive directions.
    """
    R = math.isqrt(M)
    pts = [(x, y, z) for x in range(-R, R + 1)
           for y in range(-R, R + 1)
           for z in range(-R, R + 1)
           if x * x + y * y + z * z == M]
    S = set(pts)
    edges = []
    for p in pts:
        for v in vecs_norm(N):
            if not pos_side(v):
                continue
            q = (p[0] + v[0], p[1] + v[1], p[2] + v[2])
            if q in S:
                edges.append((p, q))
    n = len(pts)
    if n < 3:
        return None
    U, Pcnt, E, maxb = stats(pts, edges)
    L = math.log(math.log(n)) if n > 16 else None
    return pack("sphere_shell", M, N, n, U, Pcnt, E, maxb, L,
                {"M": M, "N": N})


def pack(kind, key1, key2, n, U, Pcnt, E, maxb, L, extra):
    d = dict(extra)
    d.update({
        "kind": kind, "n": n, "U": U, "bisector_planes": Pcnt,
        "bisector_energy": E, "max_b": maxb,
        "L": L,
        "P_over_n": Pcnt / n if n else None,
        "E_over_n53": E / n ** (5 / 3) if n else None,
        "E_L2_over_n53": E * (L * L) / n ** (5 / 3) if L else None,
        "P_E_over_n83": Pcnt * E / n ** (8 / 3) if n else None,
        "P_E_over_n83_L2": Pcnt * E / (n ** (8 / 3) * L * L) if L else None,
        "U_over_n43_L": U / (n ** (4 / 3) * L) if L else None,
        "U2_over_PE": U * U / (Pcnt * E) if Pcnt and E else None,
        "cauchy_gap": math.sqrt(Pcnt * E) / U if U else None,
    })
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--small", action="store_true")
    args = ap.parse_args()
    boxes = [box_case(B, N) for B, N in (BOX_CASES[:6] if args.small else BOX_CASES)]
    shells = []
    for M, N in (SHELL_CASES[:5] if args.small else SHELL_CASES):
        r = shell_case(M, N)
        if r is not None:
            shells.append(r)
    d = {
        "scope": "L1/L2 screening; exact integer arithmetic; not an L0 theorem",
        "loglog_accounting": "B1(a=1)+B2(b=2) gives U<=n^(4/3)L^(3/2); "
                             "need a+b=2 for target L^1",
        "boxes": boxes,
        "sphere_shells": shells,
        "box_joint_ok": all((r["P_E_over_n83_L2"] is None) or (r["P_E_over_n83_L2"] <= 1)
                            for r in boxes),
        "shell_joint_ok": all((r["P_E_over_n83_L2"] is None) or (r["P_E_over_n83_L2"] <= 1)
                              for r in shells),
    }
    path = os.path.join(OUT, "bisector_route_evidence.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(d, f, ensure_ascii=False, indent=1)
    print("wrote", path)
    print("boxes", len(boxes), "shells", len(shells))
    for r in boxes:
        if r["B"] in (8, 12, 16, 20, 24):
            print("BOX B=%2d N=%3d n=%6d U=%6d P/n=%.3f E/n53=%.4f "
                  "PE/n83L2=%.5f gap=%.3f" %
                  (r["B"], r["N"], r["n"], r["U"], r["P_over_n"],
                   r["E_over_n53"], r["P_E_over_n83_L2"] or -1,
                   r["cauchy_gap"] or -1))
    for r in shells:
        if r["U"] > 0:
            print("SHELL M=%4d N=%2d n=%4d U=%5d P/n=%.3f E/n53=%.4f "
                  "PE/n83L2=%.5f gap=%.3f" %
                  (r["M"], r["N"], r["n"], r["U"], r["P_over_n"],
                   r["E_over_n53"], r["P_E_over_n83_L2"] or -1,
                   r["cauchy_gap"] or -1))


if __name__ == "__main__":
    main()
