#!/usr/bin/env python3
"""路线 C：Fourier 恒等式的离散可复现类比 + 频率集中度探针。

R^3 恒等式：2U = ∫ |muhat(xi)|^2 * sigma_hat(xi) dxi, sigma_hat = 2 sin(2 pi |xi|)/|xi|.
直接对 R^3 数值积分不可行（无 numpy，且振荡积分发散）。本探针用有限阿贝尔群
G = Z_q^3 上的严格离散类比：

  muhat(k) = sum_{p in P} exp(-2 pi i k.p / q)
  parseval: (1/q^3) sum_k |muhat(k)|^2 = n
  设 D = {v != 0 : |v|^2 = N}（在整数意义下的"单位"向量集），
  定义 sigma_hat(k) = sum_{v in D} exp(2 pi i k.v / q)。
  则 (1/q^3) sum_k |muhat(k)|^2 * conj(sigma_hat(k))
       = #{(p,p') in P^2 : p-p' in D} = 2U  （有序，含 p=p' 不可能因为 v!=0）。

这是 Fourier 恒等式的精确离散版本（用 cmath 复数，逐项求和，无 FFT）。
探针记录：
  * 恒等式左右是否吻合（数值误差）
  * |muhat|^2 的基尼/集中度：最大的 k 频率质量占比
  * "平坦度"：|muhat|^2/n 在 sigma_hat 非零频率上的变异系数
用来检验路线 C 的"平坦/集中二分"是否有可分离的信号。

范围：L1/L2 数值探针，不是 L0 定理。有限群类比不能替代 R^3 的振荡积分。
"""
import argparse
import cmath
import json
import math
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "feed副本"))
if not os.path.isdir(OUT):
    OUT = "."

TWOPI = 2.0 * math.pi


def vecs_norm(N):
    R = math.isqrt(N)
    return [(x, y, z) for x in range(-R, R + 1)
            for y in range(-R, R + 1)
            for z in range(-R, R + 1) if x * x + y * y + z * z == N]


def make_points(kind, q, seed=0, approx_n=40):
    rng = random.Random(seed)
    if kind == "box":
        m = max(2, int(round(approx_n ** (1 / 3))))
        pts = [(x, y, z) for x in range(m) for y in range(m) for z in range(m)]
        return [tuple(c % q for c in p) for p in pts]
    if kind == "subgrid":
        # lattice sub-grid (even residues): Fourier-concentrated
        pts = [(x, y, z) for x in range(0, q, 3) for y in range(0, q, 3)
               for z in range(0, q, 3)]
        return pts[:approx_n]
    if kind == "random":
        seen = set()
        out = []
        while len(out) < approx_n:
            p = (rng.randrange(q), rng.randrange(q), rng.randrange(q))
            if p not in seen:
                seen.add(p)
                out.append(p)
        return out
    if kind == "star":
        P = [(0, 0, 0)]
        N = 1
        for v in vecs_norm(N):
            for s in (1, -1):
                p = tuple((s * v[i]) % q for i in range(3))
                if p not in P:
                    P.append(p)
        return P[:approx_n]
    raise ValueError(kind)


def count_ordered_edges(P, Dset):
    S = set(P)
    c = 0
    for p in P:
        for v in Dset:
            q = tuple((p[i] + v[i]) for i in range(3))
            if q in S:
                c += 1
    return c


def probe(kind, q, N, approx_n=40, seed=0):
    P = make_points(kind, q, seed, approx_n)
    n = len(P)
    D = vecs_norm(N)
    Dset = set(D)
    Dmod = [tuple(t % q for t in v) for v in D]

    # direct ordered count of pairs at "unit" difference in Z_q^3
    S = set(P)
    direct = 0
    for p in P:
        for v in Dmod:
            qq = tuple((p[i] + v[i]) % q for i in range(3))
            if qq in S:
                direct += 1

    # muhat(k) by direct DFT over all k in Z_q^3
    # (q small: q=7 -> 343 freqs, q=9 -> 729; fine)
    mag2 = []
    rhs = 0.0
    for k1 in range(q):
        for k2 in range(q):
            for k3 in range(q):
                s = 0j
                for p in P:
                    s += cmath.exp(-TWOPI * 1j * (k1 * p[0] + k2 * p[1] + k3 * p[2]) / q)
                m2 = abs(s) ** 2
                mag2.append(m2)
                # sigma_hat(k) = sum_v exp(2pi i k.v/q); we need conj -> exp(-2pi i k.v/q)
                sh = 0j
                for v in D:
                    sh += cmath.exp(-TWOPI * 1j * (k1 * v[0] + k2 * v[1] + k3 * v[2]) / q)
                rhs += m2 * sh.real
    rhs /= (q ** 3)

    # parseval check
    parseval = sum(mag2) / (q ** 3)
    mag2_sorted = sorted(mag2, reverse=True)
    top1 = mag2_sorted[0] / sum(mag2)
    top10 = sum(mag2_sorted[:10]) / sum(mag2)
    # concentration among nonzero frequencies: fraction with |muhat|^2 > 4 * mean
    mean = sum(mag2) / len(mag2)
    heavy = sum(1 for m in mag2 if m > 4 * mean) / len(mag2)

    return {
        "kind": kind, "q": q, "N": N, "n": n,
        "direct_ordered": direct,
        "fourier_rhs": rhs,
        "identity_match": abs(rhs - direct) < 1e-6 * max(1, direct),
        "abs_error": abs(rhs - direct),
        "parseval": parseval,
        "parseval_ok": abs(parseval - n) < 1e-6 * n,
        "top1_fraction": top1,
        "top10_fraction": top10,
        "heavy_freq_fraction": heavy,
        "mean_mag2": mean,
    }


def spectral_analysis(kind, q, N, approx_n=27, seed=42):
    """按频率半径分层，看有符号贡献 |muhat|^2*conj(sigmahat) 落在哪个频段。
    若低频（|k| 小）同号主导，则 sin 振荡抵消无效——这是路线 C 的判定证据。"""
    P = make_points(kind, q, seed, approx_n)
    D = vecs_norm(N)
    half = q // 2

    def wrap(t):
        return t - q if t > half else t

    # bucket by wrapped |k| radius (integer bins 0,1,2,...)
    contrib = {}
    abscontrib = {}
    for k1 in range(q):
        for k2 in range(q):
            for k3 in range(q):
                s = 0j
                for p in P:
                    s += cmath.exp(-TWOPI * 1j * (k1 * p[0] + k2 * p[1] + k3 * p[2]) / q)
                m2 = abs(s) ** 2
                sh = 0j
                for v in D:
                    sh += cmath.exp(-TWOPI * 1j * (k1 * v[0] + k2 * v[1] + k3 * v[2]) / q)
                kr = math.sqrt(wrap(k1) ** 2 + wrap(k2) ** 2 + wrap(k3) ** 2)
                b = int(math.floor(kr))
                c = m2 * sh.real / (q ** 3)
                a = m2 * abs(sh.real) / (q ** 3)
                contrib[b] = contrib.get(b, 0.0) + c
                abscontrib[b] = abscontrib.get(b, 0.0) + a
    total_signed = sum(contrib.values())
    total_abs = sum(abscontrib.values())
    # low band = bins 0,1 ; high band = bins >= 2
    low = sum(c for b, c in contrib.items() if b <= 1)
    high = sum(c for b, c in contrib.items() if b >= 2)
    low_abs = sum(a for b, a in abscontrib.items() if b <= 1)
    high_abs = sum(a for b, a in abscontrib.items() if b >= 2)
    bands = [{"bin": b, "signed": round(contrib[b], 3),
              "abs": round(abscontrib[b], 3)}
             for b in sorted(contrib)]
    return {
        "kind": kind, "q": q, "N": N, "n": len(P),
        "total_signed": round(total_signed, 3),
        "total_abs": round(total_abs, 3),
        "low_signed_bins0_1": round(low, 3),
        "high_signed_bins2plus": round(high, 3),
        "low_abs_bins0_1": round(low_abs, 3),
        "high_abs_bins2plus": round(high_abs, 3),
        "low_share_of_abs": round(low_abs / total_abs, 4) if total_abs else None,
        "bands": bands[:8],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--small", action="store_true")
    args = ap.parse_args()
    cases = []
    # q=7, N=1: D = 6 axis vectors; small enough for direct DFT
    qs = [(7, 1)] if args.small else [(7, 1), (9, 1), (7, 2)]
    for q, N in qs:
        for kind in ("box", "subgrid", "random", "star"):
            r = probe(kind, q, N, approx_n=27, seed=42)
            if r["n"] >= 2:
                cases.append(r)
    spectral = [spectral_analysis(k, 15, 1, approx_n=27, seed=42)
                for k in ("box", "random", "star")]
    d = {
        "scope": "L1/L2 discrete-torus analogue of the Fourier identity; "
                 "NOT an R^3 theorem; used only to test flat/concentrated separability",
        "identity_formula": "(1/q^3) sum_k |muhat(k)|^2 conj(sigmahat(k)) "
                            "= ordered pairs at unit difference = 2U",
        "cases": cases,
        "spectral": spectral,
        "all_identity_ok": all(r["identity_match"] for r in cases),
        "all_parseval_ok": all(r["parseval_ok"] for r in cases),
        "separation_signal": None,
    }
    # crude separation: random (flat) should have much lower top10 than box/subgrid
    rnd = [r["top10_fraction"] for r in cases if r["kind"] == "random"]
    struct = [r["top10_fraction"] for r in cases if r["kind"] in ("box", "subgrid")]
    if rnd and struct:
        d["separation_signal"] = (sum(struct) / len(struct)) / max(1e-9, sum(rnd) / len(rnd))
    path = os.path.join(OUT, "fourier_route_evidence.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(d, f, ensure_ascii=False, indent=1)
    print("wrote", path)
    print("identity", d["all_identity_ok"], "parseval", d["all_parseval_ok"],
          "separation(x)", d["separation_signal"])
    for r in cases:
        print("%-8s q=%d N=%d n=%2d direct=%3d rhs=%8.3f top10=%.3f heavy=%.3f" %
              (r["kind"], r["q"], r["N"], r["n"], r["direct_ordered"],
               r["fourier_rhs"], r["top10_fraction"], r["heavy_freq_fraction"]))


if __name__ == "__main__":
    main()
