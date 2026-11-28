"""Exact r3(n) for ALL n <= N via  r3 = w * r2  (r2 by lattice enumeration).

Used to locate the true record values of g(n) = r3(n)/sqrt(n), which is the
quantity governing max_g ~ const * log log n.
"""
import time
import numpy as np
from math import isqrt


def all_r3(N, dtype=np.int32):
    t0 = time.time()
    r2 = np.zeros(N + 1, dtype=np.int64)
    for x in range(isqrt(N) + 1):
        rem = N - x * x
        ys = np.arange(isqrt(rem) + 1)
        vals = x * x + ys * ys
        w = 1 if x == 0 else 2
        r2[vals] += w * (1 + (ys > 0))
    r2 = r2.astype(dtype)
    print(f"  r2 done {time.time()-t0:.1f}s", flush=True)
    r3 = np.zeros(N + 1, dtype=dtype)
    for x in range(isqrt(N) + 1):
        w = 1 if x == 0 else 2
        r3[x * x:] += w * r2[:N + 1 - x * x]
    print(f"  r3 done {time.time()-t0:.1f}s", flush=True)
    return r3


def records(r3):
    N = len(r3) - 1
    n = np.arange(1, N + 1)
    g = r3[1:] / np.sqrt(n)
    best = -1.0
    out = []
    for i in range(N):
        if g[i] > best:
            best = g[i]
            out.append((i + 1, int(r3[i + 1]), float(g[i])))
    return out


if __name__ == "__main__":
    import json
    N = 10_000_000
    r3 = all_r3(N)
    np.save("r3_upto_1e7.npy", r3)
    rec = records(r3)
    with open("records_1e7.json", "w") as f:
        json.dump(rec, f)
    print("record count:", len(rec))
    from math import log
    for n, r, g in rec[-25:]:
        ll = log(log(n))
        print(f"n={n:>9d} r3={r:>8d} g={g:8.3f} loglog={ll:5.3f} g/loglog={g/ll:6.3f}")
