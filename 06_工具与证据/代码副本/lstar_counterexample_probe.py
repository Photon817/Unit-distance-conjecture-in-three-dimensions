#!/usr/bin/env python3
"""L★(稠密核引理) 的精确反例探针。

所有坐标与平方距离都是整数；单位距离取 sqrt(N)（等价于缩放后距离为 1）。
输出：
  1) 星形构型 P={0} ∪ {u∈Z^3: |u|²=N}，N 奇数：
     U=r3(N), Σd²=r3(N)²+r3(N), L=n（半径 2sqrt(N) 球）。
  2) 盒 + 星形拼接：U 与 Σd² 严格可加，密度与二阶矩同时可任意大。
据此判定 17 号文档中字面 L★ 为 REFUTED（L1 精确证书）。
"""
import argparse
import json
import math
import os


def reps3(N):
    """返回所有整数向量 u 满足 |u|²=N（精确整数枚举）。"""
    R = math.isqrt(N)
    return [(x, y, z)
            for x in range(-R, R + 1)
            for y in range(-R, R + 1)
            for z in range(-R, R + 1)
            if x * x + y * y + z * z == N]


def dist2(p, q):
    return (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2


def analyze(points, N, label):
    """精确计算 U、度数分布、二阶矩、半径 2sqrt(N) 球内最大点数。"""
    n = len(points)
    deg = [0] * n
    U = 0
    for i in range(n):
        for j in range(i + 1, n):
            if dist2(points[i], points[j]) == N:
                deg[i] += 1
                deg[j] += 1
                U += 1
    d2 = sum(d * d for d in deg)
    L = max(sum(1 for q in points if dist2(p, q) <= 4 * N) for p in points)
    ll = math.log(math.log(n)) if n > 16 else None
    return {
        "label": label,
        "N": N,
        "n": n,
        "U": U,
        "degree_max": max(deg),
        "degree_second_moment": d2,
        "second_moment_over_n53": d2 / n ** (5.0 / 3.0),
        "second_moment_over_target": None if ll is None
                                     else d2 / (n ** (5.0 / 3.0) * ll * ll),
        "L_radius_2sqrtN": L,
        "L_threshold_110_297": n ** (110.0 / 297.0),
        "U_over_n43": U / n ** (4.0 / 3.0),
    }


def star_case(N):
    vec = reps3(N)
    points = [(0, 0, 0)] + vec
    r = analyze(points, N, "star")
    k = len(vec)
    # 奇数 N 的独立证明：任意 u·v=N/2 不可能是整数
    leaf_edges = sum(1 for i in range(1, len(points))
                     for j in range(i + 1, len(points))
                     if dist2(points[i], points[j]) == N)
    r.update({
        "r3_N": k,
        "N_odd": N % 2 == 1,
        "leaf_leaf_unit_edges": leaf_edges,
        "expected_U": k,
        "expected_second_moment": k * k + k,
        "U_matches_expected": r["U"] == k,
        "d2_matches_expected": r["degree_second_moment"] == k * k + k,
        "literal_Lstar_violated": (r["L_radius_2sqrtN"] > r["L_threshold_110_297"]
                                   and r["degree_second_moment"] > r["n"] ** (5.0 / 3.0)),
    })
    return r


def box_star_case(B, N):
    """完整盒与星形远距离拼接；所有跨边为零（T 足够大）。"""
    vec = reps3(N)
    T = 4 * math.isqrt(N) + 4 * B + 16
    box = [(T + x, y, z) for x in range(B) for y in range(B) for z in range(B)]
    points = [(0, 0, 0)] + vec + box
    box_only = analyze(box, N, "box_only")
    joined = analyze(points, N, "box_plus_star")
    k = len(vec)
    cross_edges = sum(1 for p in points[:k + 1] for q in points[k + 1:]
                      if dist2(p, q) == N)
    joined.update({
        "B": B,
        "r3_N": k,
        "box_U": box_only["U"],
        "box_second_moment": box_only["degree_second_moment"],
        "expected_U": box_only["U"] + k,
        "expected_second_moment": box_only["degree_second_moment"] + k * k + k,
        "cross_unit_edges": cross_edges,
        "additivity_ok": (joined["U"] == box_only["U"] + k
                          and joined["degree_second_moment"]
                              == box_only["degree_second_moment"] + k * k + k),
    })
    return joined


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--small", action="store_true", help="只跑最小证书 N=3 与 B=2")
    args = ap.parse_args()

    if args.small:
        ns = [3, 11]
        pairs = [(2, 3)]
    else:
        ns = [3, 11, 19, 27, 35, 59, 123, 171, 531, 819, 1011]
        pairs = [(2, 3), (4, 11), (6, 19), (8, 27)]

    stars = [star_case(N) for N in ns]
    mixes = [box_star_case(B, N) for B, N in pairs]

    out = {
        "scope": "L1 exact integer certificates (unit distance = sqrt(N))",
        "claim": "literal L★ (dense core ⇒ Σd² ≤ O*(n^{5/3})) is REFUTED",
        "stars": stars,
        "box_plus_star": mixes,
        "all_star_exact": all(r["U_matches_expected"] and r["d2_matches_expected"]
                              and r["leaf_leaf_unit_edges"] == 0 for r in stars),
        "all_star_violate": all(r["literal_Lstar_violated"] for r in stars),
        "all_mixes_exact": all(r["additivity_ok"] and r["cross_unit_edges"] == 0
                               for r in mixes),
    }
    path = os.path.join(os.path.dirname(__file__), "..", "feed副本",
                        "lstar_counterexample_evidence.json")
    path = os.path.normpath(path)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("wrote", path)
    print("stars exact:", out["all_star_exact"], "all violate:", out["all_star_violate"])
    for r in stars:
        print(f"  N={r['N']:4d} k={r['r3_N']:4d} n={r['n']:4d} U={r['U']:4d} "
              f"d2={r['degree_second_moment']:7d} d2/n^(5/3)={r['second_moment_over_n53']:.3f} "
              f"L/n^0.3704={r['L_radius_2sqrtN']/r['L_threshold_110_297']:.2f}")
    print("mixes exact:", out["all_mixes_exact"])
    for r in mixes:
        print(f"  B={r['B']} N={r['N']} n={r['n']} U={r['U']} "
              f"d2/n^(5/3)={r['second_moment_over_n53']:.3f} add={r['additivity_ok']}")


if __name__ == "__main__":
    main()
