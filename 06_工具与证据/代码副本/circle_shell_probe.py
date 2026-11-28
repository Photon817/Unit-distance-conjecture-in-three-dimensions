#!/usr/bin/env python3
"""圆族壳稀疏引理的小盒精确校验（L1 整数证书）。

对整数盒 P=[0,B)^3、平方距离 N（单位距离 = sqrt(N)），枚举所有
由 0<|p-q|²<4N 生成的互异圆 C_{pq}=S(p,sqrt N)∩S(q,sqrt N)。
检查：
  1) 每个以 P 中点为心的“单位球”上至多 n 个圆（引理的密集情形）；
  2) 每个圆所在平面上至多 n 个圆（引理的平面情形，完整枚举有限平面）。
任意其他球面/平面由证明处理，这里只做可枚举部分的独立复核。
"""
import argparse
import json
import math
import os
from collections import defaultdict


def gcd3(a, b, c):
    return math.gcd(math.gcd(abs(a), abs(b)), abs(c))


def canon_normal(v):
    g = gcd3(*v)
    if g == 0:
        return v
    w = tuple(x // g for x in v)
    for x in w:
        if x:
            return w if x > 0 else tuple(-y for y in w)
    return w


def circle_key(p, q, N):
    """返回 (doubled centre, primitive normal, 4*radius²)，整数精确。"""
    d2 = sum((p[i] - q[i]) ** 2 for i in range(3))
    if d2 == 0 or d2 >= 4 * N:
        return None
    cx2 = tuple(p[i] + q[i] for i in range(3))
    normal = canon_normal(tuple(q[i] - p[i] for i in range(3)))
    return (cx2, normal, 4 * N - d2)


def analyze(B, N):
    pts = [(x, y, z) for x in range(B) for y in range(B) for z in range(B)]
    n = len(pts)
    circles = set()
    on_unit_sphere = defaultdict(set)
    on_plane = defaultdict(set)
    gen_pairs = 0
    for i in range(n):
        for j in range(i + 1, n):
            p, q = pts[i], pts[j]
            key = circle_key(p, q, N)
            if key is None:
                continue
            gen_pairs += 1
            circles.add(key)
            on_unit_sphere[i].add(key)
            on_unit_sphere[j].add(key)
            # plane: normal . x = normal . centre = (normal . cx2)/2
            normal = key[1]
            offset2 = sum(normal[k] * key[0][k] for k in range(3))
            on_plane[(normal, offset2)].add(key)

    sphere_counts = [len(v) for v in on_unit_sphere.values()]
    plane_counts = [len(v) for v in on_plane.values()]
    return {
        "B": B,
        "N": N,
        "n": n,
        "generating_pairs_with_circle": gen_pairs,
        "distinct_circles": len(circles),
        "unit_sphere_max_circles": max(sphere_counts) if sphere_counts else 0,
        "unit_sphere_bound_n": n,
        "plane_max_circles": max(plane_counts) if plane_counts else 0,
        "plane_bound_n": n,
        "unit_sphere_ok": all(c <= n for c in sphere_counts),
        "plane_ok": all(c <= n for c in plane_counts),
        "number_of_planes": len(plane_counts),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--small", action="store_true")
    args = ap.parse_args()
    cases = [(2, 3), (3, 3), (4, 11), (5, 11), (6, 19)] if args.small else \
            [(2, 3), (3, 3), (4, 11), (5, 11), (6, 19), (7, 27), (8, 27)]
    rows = [analyze(B, N) for B, N in cases]
    out = {
        "scope": "L1 exact integer boxes; circle family from pairs with 0<|p-q|^2<4N",
        "lemma": "any sphere or plane contains at most n circles of the family (proof in 19)",
        "cases": rows,
        "all_unit_sphere_ok": all(r["unit_sphere_ok"] for r in rows),
        "all_plane_ok": all(r["plane_ok"] for r in rows),
    }
    path = os.path.normpath(os.path.join(os.path.dirname(__file__), "..", "feed副本",
                                         "circle_shell_evidence.json"))
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("wrote", path)
    print("unit spheres:", out["all_unit_sphere_ok"], "planes:", out["all_plane_ok"])
    for r in rows:
        print(f"  B={r['B']} N={r['N']} n={r['n']} circles={r['distinct_circles']} "
              f"max/sphere={r['unit_sphere_max_circles']} max/plane={r['plane_max_circles']}")


if __name__ == "__main__":
    main()
