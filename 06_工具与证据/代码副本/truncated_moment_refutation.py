#!/usr/bin/env python3
"""WP5e: T★ 是恒真式；H 被“多阈值 hub”构造否证。

三部分：
  A. 对 20 号文档的 7 组证据做独立复算，并验证 T★ 的恒真界
     sum_p min(d(p),tau)^2 <= n*tau^2。
  B. 构造一个精确有理数 L0 证书：WP2 盒 + 多个“刚好越过阈值”的私有星形，
     用 Fraction 精确验证 U = U_box + h*s、度数、以及没有跨边。
  C. 渐近账本：沿 WP2 盒序列取 h = n^(2/3)/(loglog n)^2、s = 2C n^(1/3)loglog n，
     验证 h*s = o(n) 且 h/(n^(1/3)loglog n) -> infinity。

输出：truncated_moment_refutation_evidence.json（同目录）。
"""
import json
import math
import os
import sys
from fractions import Fraction as F

GAMMA = 0.5772156649015329
C_STAR = 81.0 * math.exp(GAMMA) / (64.0 * math.pi)   # 0.717525...
# 注：13 号文档写成 27e^gamma/(64 pi)，但 (12 e^gamma/pi)(1/4)(3/4)^3 = 81 e^gamma/(64 pi)。
# 数值 0.7175 对应后者；27 版只有 0.2392。


def ll(n):
    """log log n, with the project's convention for tiny n."""
    if n <= math.e:
        return 1.0
    return math.log(math.log(n))


# ---------------------------------------------------------------------------
# A. 独立复算 20 号的 7 组证据 + T★ 恒真界
# ---------------------------------------------------------------------------

def reps3(N):
    R = math.isqrt(N)
    out = []
    for x in range(-R, R + 1):
        for y in range(-R, R + 1):
            z2 = N - x * x - y * y
            if z2 < 0:
                continue
            z = math.isqrt(z2)
            if z * z == z2:
                out.append((x, y, z))
                if z != 0:
                    out.append((x, y, -z))
    return out


def measure_integer(points, N, label):
    n = len(points)
    assert len(set(points)) == n, "duplicate point in witness"
    deg = [0] * n
    U = 0
    for i in range(n):
        xi, yi, zi = points[i]
        for j in range(i + 1, n):
            xj, yj, zj = points[j]
            dx, dy, dz = xi - xj, yi - yj, zi - zj
            if dx * dx + dy * dy + dz * dz == N:
                deg[i] += 1
                deg[j] += 1
                U += 1
    tau = n ** (1.0 / 3.0) * max(1.0, ll(n))
    trunc = sum(min(d, tau) ** 2 for d in deg)
    s2 = sum(d * d for d in deg)
    return {
        "label": label,
        "N": N,
        "n": n,
        "U": U,
        "D": max(deg),
        "sum_d2": s2,
        "tau": tau,
        "truncated2": trunc,
        "trunc_ratio": trunc / (n ** (5.0 / 3.0) * max(1.0, ll(n)) ** 2),
        "full_ratio": s2 / (n ** (5.0 / 3.0) * max(1.0, ll(n)) ** 2),
        # T★ 恒真界：n * tau^2 / [n^(5/3)(loglog n)^2]
        "tautology_bound_ratio": (n * tau * tau) /
                                 (n ** (5.0 / 3.0) * max(1.0, ll(n)) ** 2),
        "slack_in_n_tau2": 1.0 - trunc / (n * tau * tau),
    }


def legacy_cases():
    rows = []
    N = 11
    rows.append(measure_integer([(0, 0, 0)] + reps3(N), N, "star_N11"))
    for B, NN in [(4, 11), (6, 19), (8, 27)]:
        v = reps3(NN)
        box = [(x, y, z) for x in range(B) for y in range(B) for z in range(B)]
        rows.append(measure_integer(box, NN, "box_B%d_N%d" % (B, NN)))
        T = 4 * math.isqrt(NN) + 4 * B + 16
        shifted = [(T + x, y, z) for (x, y, z) in box]
        rows.append(measure_integer([(0, 0, 0)] + v + shifted, NN,
                                    "box_star_B%d_N%d" % (B, NN)))
    return rows


# ---------------------------------------------------------------------------
# B. 精确有理数 L0 证书
# ---------------------------------------------------------------------------

def rational_unit(p, q):
    """(2p, 2q, 1-p^2-q^2)/(1+p^2+q^2) 是单位球面上的有理点。"""
    p, q = F(p), F(q)
    d = 1 + p * p + q * q
    u = (2 * p / d, 2 * q / d, (1 - p * p - q * q) / d)
    assert sum(c * c for c in u) == 1
    return u


def pt(a, b):
    """点 a + b/sqrt(N) 的精确表示；a 是 Fraction 三元组，b 是整数三元组。"""
    return (tuple(a), tuple(b))


def is_unit(P, Q, N):
    da = tuple(P[0][i] - Q[0][i] for i in range(3))
    db = tuple(P[1][i] - Q[1][i] for i in range(3))
    dot = sum(da[i] * db[i] for i in range(3))
    if dot != 0:
        return False
    return (sum(c * c for c in da) +
            F(sum(c * c for c in db), N)) == 1


def exact_witness():
    B, N = 4, 11
    s = 6
    hubs = [(0, 0, 0), (3, 0, 0), (0, 3, 0), (0, 0, 3),
            (3, 3, 0), (3, 0, 3), (0, 3, 3), (3, 3, 3)]
    box = [(x, y, z) for x in range(B) for y in range(B) for z in range(B)]
    # 小球冠上的有理单位向量：两两距离远小于 1，避免同一 hub 的叶子互为单位距离。
    pool = []
    for p in (-1, 0, 1):
        for q in (-1, 0, 1):
            u = rational_unit(F(p, 20), F(q, 20))
            if u not in pool:
                pool.append(u)
    pool = pool[:s]
    assert len(pool) == s

    points = [pt((0, 0, 0), v) for v in box]
    box_index = {v: i for i, v in enumerate(box)}
    edges = []
    for hcoord in hubs:
        hi = box_index[hcoord]
        for u in pool:
            points.append(pt(u, hcoord))
            edges.append((len(points) - 1, hi))

    n = len(points)
    assert len(set(points)) == n, "duplicate point in witness"
    deg = [0] * n
    unit_pairs = []
    for i in range(n):
        for j in range(i + 1, n):
            if is_unit(points[i], points[j], N):
                deg[i] += 1
                deg[j] += 1
                unit_pairs.append((i, j))

    box_edges = []
    for i in range(len(box)):
        for j in range(i + 1, len(box)):
            if sum((box[i][k] - box[j][k]) ** 2 for k in range(3)) == N:
                box_edges.append((i, j))
    intended = set(tuple(sorted(e)) for e in edges + box_edges)
    got = set(tuple(sorted(e)) for e in unit_pairs)
    extra = got - intended
    missing = intended - got

    U = len(unit_pairs)
    box_U = sum(1 for i in range(len(box)) for j in range(i + 1, len(box))
                if sum((box[i][k] - box[j][k]) ** 2 for k in range(3)) == N)
    hub_deg = {}
    for hcoord in hubs:
        hi = box_index[hcoord]
        dbox = sum(1 for j in range(len(box))
                   if sum((box[j][k] - hcoord[k]) ** 2 for k in range(3)) == N)
        hub_deg[str(hcoord)] = {"d_box": dbox, "d_total": deg[hi],
                               "s": len(pool)}
    C = 1.0
    tau = C * n ** (1.0 / 3.0) * ll(n)
    h_count = sum(1 for d in deg if d > tau)
    return {
        "B": B,
        "N": N,
        "h": len(hubs),
        "s": s,
        "n": n,
        "U": U,
        "U_box": box_U,
        "U_additivity_ok": U == box_U + len(hubs) * s,
        "no_cross_edges": len(extra) == 0 and len(missing) == 0,
        "n_extra_edges": len(extra),
        "n_missing_edges": len(missing),
        "degrees": deg,
        "degree_histogram": {d: deg.count(d) for d in sorted(set(deg))},
        "hub_degrees": hub_deg,
        "tau_C1": tau,
        "h_count_C1": h_count,
        "H_bound_C1_Cprime1": n ** (1.0 / 3.0) * ll(n),
        "H_fails_at_this_n": h_count > n ** (1.0 / 3.0) * ll(n),
        "U_over_n_4_3_loglog": U / (n ** (4.0 / 3.0) * ll(n)),
    }


# ---------------------------------------------------------------------------
# C. 渐近账本
# ---------------------------------------------------------------------------

def asymptotic_table(C=1.0, delta=0.01):
    """固定叶子占比 delta，s=2C n^(1/3)loglog n，h=delta*n/s。

    n = m/(1-delta) 精确成立（m 为 WP2 盒点数），故 h*s = delta*n。
    """
    rows = []
    for B in (20, 50, 100, 200, 500, 1000, 2000, 5000,
              10 ** 4, 10 ** 5, 10 ** 6):
        m = B ** 3
        n = m / (1.0 - delta)
        s = int(math.ceil(2.0 * C * n ** (1.0 / 3.0) * ll(n)))
        h = int(delta * n / s)
        U_low = C_STAR * m ** (4.0 / 3.0) * math.log(math.log(m))
        rows.append({
            "C": C,
            "delta": delta,
            "B": B,
            "m": m,
            "n": n,
            "leaves": h * s,
            "leaves_over_n": (h * s) / n,
            "h": h,
            "s": s,
            "s_over_tau": s / (C * n ** (1.0 / 3.0) * ll(n)),
            "n_13_ll": n ** (1.0 / 3.0) * ll(n),
            "h_over_n_13_ll": h / (n ** (1.0 / 3.0) * ll(n)),
            "U_lower": U_low,
            "U_lower_over_n_4_3_ll":
                U_low / (n ** (4.0 / 3.0) * ll(n)),
        })
    return rows


# ---------------------------------------------------------------------------

def main():
    out = {"scope": "L0 construction; L1 exact reproduction; L0 rational certificate",
           "C_star": C_STAR}

    rows = legacy_cases()
    # 与桌面档案中的旧 JSON 对照（若可读）。
    base = os.path.dirname(os.path.abspath(__file__))
    feed = os.path.normpath(os.path.join(base, "..", "feed副本"))
    legacy_path = os.path.join(base, "truncated_moment_evidence.json")
    if not os.path.exists(legacy_path):
        legacy_path = os.path.join(feed, "truncated_moment_evidence.json")
    if not os.path.exists(legacy_path):
        alt = ("/Users/jiaoyu/Desktop/三维单位距离猜想/06_工具与证据/feed副本/"
               "truncated_moment_evidence.json")
        legacy_path = alt if os.path.exists(alt) else None
    cmp_rows = []
    if legacy_path:
        old = json.load(open(legacy_path, encoding="utf-8"))["cases"]
        oldmap = {r["label"]: r for r in old}
        for r in rows:
            o = oldmap.get(r["label"])
            if not o:
                continue
            cmp_rows.append({
                "label": r["label"],
                "U_equal": r["U"] == o["U"],
                "n_equal": r["n"] == o["n"],
                "sum_d2_equal": r["sum_d2"] == o["sum_d2"],
                "truncated_rel_diff":
                    abs(r["truncated2"] - o["truncated2"]) /
                    max(1.0, abs(o["truncated2"])),
            })
    out["legacy_cases"] = rows
    out["legacy_comparison"] = cmp_rows
    out["legacy_comparison_all_ok"] = all(
        c["U_equal"] and c["n_equal"] and c["sum_d2_equal"] and
        c["truncated_rel_diff"] < 1e-9 for c in cmp_rows)

    out["tautology_audit"] = {
        "statement": "sum_p min(d(p),tau)^2 <= n*tau^2",
        "max_trunc_over_n_tau2": max(r["truncated2"] / (r["n"] * r["tau"] ** 2)
                                     for r in rows),
        "all_within_bound": all(r["truncated2"] <= r["n"] * r["tau"] ** 2 * (1 + 1e-12)
                                for r in rows),
        "max_ratio_over_target": max(r["trunc_ratio"] for r in rows),
        "note": "with tau = n^(1/3)loglog n the ratio is <= 1 identically",
    }

    out["exact_witness"] = exact_witness()
    out["asymptotic"] = asymptotic_table()

    outdir = feed if os.path.isdir(feed) else base
    path = os.path.join(outdir, "truncated_moment_refutation_evidence.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)

    print("wrote", path)
    print("\nA. legacy 7 cases: recomputed vs archived")
    print("  all equal:", out["legacy_comparison_all_ok"])
    print("  max trunc/(n tau^2) =", out["tautology_audit"]["max_trunc_over_n_tau2"])
    print("  max trunc ratio     =", out["tautology_audit"]["max_ratio_over_target"])
    for r in rows:
        print("  %-18s n=%4d D=%3d full=%.3f trunc=%.3f  trunc/(n tau2)=%.3f"
              % (r["label"], r["n"], r["D"], r["full_ratio"],
                 r["trunc_ratio"], r["truncated2"] / (r["n"] * r["tau"] ** 2)))

    w = out["exact_witness"]
    print("\nB. exact L0 witness: n=%d U=%d (=%d+%d) cross_edges=%d missing=%d"
          % (w["n"], w["U"], w["U_box"], w["h"] * w["s"],
             w["n_extra_edges"], w["n_missing_edges"]))
    print("  hub degrees:", {k: v["d_total"] for k, v in w["hub_degrees"].items()})
    print("  h(d>tau)=%d  n^(1/3)loglog=%.2f  tau=%.2f"
          % (w["h_count_C1"], w["H_bound_C1_Cprime1"], w["tau_C1"]))

    print("\nC. asymptotic (C=1, leaves = 1% of n):")
    print("  %5s %12s %12s %8s %8s %10s %10s"
          % ("B", "n", "h", "s", "leaves/n", "h/(n^1/3 ll)", "U/n^4/3 ll"))
    for r in out["asymptotic"]:
        print("  %5d %12.0f %12d %8d %8.3f %10.2f %10.3f"
              % (r["B"], r["n"], r["h"], r["s"], r["leaves_over_n"],
                 r["h_over_n_13_ll"], r["U_lower_over_n_4_3_ll"]))


if __name__ == "__main__":
    main()
