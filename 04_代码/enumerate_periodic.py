"""Exhaustive search over periodic configurations:
basis size m <= 4, denominator d <= 6.

For a periodic set S = (Z^3 + B)/sqrt(k), |B| = m, the asymptotic efficiency
    e/n^{4/3} = sum_{i,j} N_ij / (2 m^{4/3} sqrt k),
and the ratio to the single lattice (m=1) is
    R(B,k) = (m r3(k) + 2*sum_{i<j} N(b_i-b_j)) / (m^{4/3} r3(k)).
We translate so that 0 in B, and search all subsets B of (Z/d)^3 of size m.
"""
from math import isqrt
from itertools import combinations
import numpy as np
from r3tools import r3_sieve


def class_counts(k, d):
    """C[b] = #{v in Z^3 : |v + b/d|^2 = k}  (b in (Z/d)^3)."""
    K = k * d * d
    C = {}
    R = isqrt(K)
    for x in range(-R, R + 1):
        rem1 = K - x * x
        if rem1 < 0:
            continue
        for y in range(-isqrt(rem1), isqrt(rem1) + 1):
            rem2 = rem1 - y * y
            z = isqrt(rem2)
            if z * z != rem2:
                continue
            for zz in ((z, -z) if z else (0,)):
                key = (x % d, y % d, zz % d)
                C[key] = C.get(key, 0) + 1
    return C


def optimize(k, d, m):
    C = class_counts(k, d)
    r3 = C.get((0, 0, 0), 0)
    shifts = [(a, b, c) for a in range(d) for b in range(d) for c in range(d)]
    idx = {s: i for i, s in enumerate(shifts)}
    n = len(shifts)
    W = np.zeros((n, n), dtype=np.int64)
    for i, s1 in enumerate(shifts):
        for j, s2 in enumerate(shifts):
            key = tuple((s1[t] - s2[t]) % d for t in range(3))
            W[i, j] = C.get(key, 0)
    z = idx[(0, 0, 0)]
    others = [i for i in range(n) if i != z]
    best = -1
    bestB = None
    if m == 1:
        best, bestB = 0, [z]
    elif m == 2:
        for i in others:
            if W[z, i] > best:
                best, bestB = W[z, i], [z, i]
    elif m == 3:
        for a, b in combinations(others, 2):
            S = W[z, a] + W[z, b] + W[a, b]
            if S > best:
                best, bestB = S, [z, a, b]
    elif m == 4:
        for a, b in combinations(others, 2):
            vals = W[z] + W[a] + W[b]        # index l
            vals[:max(a, b) + 1] = -1         # l > b
            l = int(np.argmax(vals))
            S = W[z, a] + W[z, b] + W[a, b] + vals[l]
            if S > best:
                best, bestB = S, [z, a, b, l]
    R = (m * r3 + 2 * best) / (m ** (4 / 3) * r3)
    return R, [shifts[i] for i in bestB], r3


if __name__ == "__main__":
    for k in [1105, 3979, 6254, 30014]:
        r3 = r3_sieve(k)
        print(f"\n===== k={k} (k mod 3 = {k%3}), r3={r3}, g={r3/k**0.5:.3f} =====")
        print(f"{'d':>2} {'m':>2} {'R':>8}  best basis B (mod d)")
        global_best = (0, None, None)
        for d in range(1, 7):
            for m in range(1, 5):
                if m > d ** 3:
                    continue
                R, B, _ = optimize(k, d, m)
                if R > global_best[0]:
                    global_best = (R, d, B)
                if m >= 2:
                    print(f"{d:>2} {m:>2} {R:8.4f}  {B}")
        print(f"  >>> best: R={global_best[0]:.4f} at d={global_best[1]}, B={global_best[2]}")
