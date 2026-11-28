"""Route 1: CRT construction of discriminants with chi_{-4n}(p)=1 for all odd p<=y.

For every odd prime p <= y we want the real character chi = chi_{-4n} to satisfy
chi(p) = +1, i.e. (-4n/p) = 1.  Since (-4n/p) = (-1/p)(n/p), the single choice
n = -1 (mod p) works for *every* p.  Hence n = k*P - 1 with P = prod_{3<=p<=y} p
and we take the smallest squarefree n = 1 (mod 4), i.e. n = 2*P*m - 1 (m odd).

Then  r3(n) = 12 h(-4n) = (24/pi) sqrt(n) L(1,chi_{-4n}),
and     g(n) := r3(n)/sqrt(n) = (24/pi) L(1,chi).
"""
import json
import time
import numpy as np
from math import isqrt, log
from r3tools import (primes_upto, r3_sieve, h_class, is_squarefree,
                     build_P, sphere_points)

GAMMA = 0.5772156649015329


def chi_minus4n(p, n):
    """Kronecker symbol (-4n/p) for odd prime p."""
    a = (-4 * n) % p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def extremal_n(y, primes):
    P = build_P(y, primes)
    m = 1
    while True:
        n = 2 * P * m - 1
        if n % 4 == 1 and is_squarefree(n, primes):
            return n, P, m
        m += 2


def run(y_values, out="route1_results.json"):
    primes = primes_upto(10 ** 7)          # enough for P and squarefree tests
    rows = []
    for y in y_values:
        t0 = time.time()
        n, P, m = extremal_n(y, primes)
        t1 = time.time()
        r3 = r3_sieve(n)
        t2 = time.time()
        sqn = isqrt(n)
        g = r3 / sqn
        ll = log(log(n)) if n > 2 else float("nan")
        # truncated Euler product at p<=y
        Lprod = 1.0
        for p in primes:
            p = int(p)
            if p > y:
                break
            c = chi_minus4n(p, n)
            if c == 1:
                Lprod /= (1 - 1 / p)
            elif c == -1:
                Lprod /= (1 + 1 / p)
        # all odd p<=y must give +1
        qr_frac = 1.0
        Lval = 3.141592653589793 * g / 24.0
        h4 = r3 // 12 if n % 4 in (1, 2) else r3 // 24
        rows.append(dict(y=y, P=str(P), m=m, n=str(n), digits=len(str(n)),
                         loglogn=ll, r3=r3, g=g, ratio=g / ll,
                         L_from_r3=Lval, L_euler_trunc=Lprod,
                         h=h4, qr_frac=qr_frac,
                         t_r3=t2 - t1))
        print(f"y={y:3d}  n={n:.3e}  loglog={ll:6.3f}  r3={r3:>10d}  "
              f"g={g:9.3f}  g/loglog={g/ll:7.3f}  L={Lval:6.3f}  "
              f"Lprod={Lprod:6.3f}  ({t2-t1:.1f}s)", flush=True)
    with open(out, "w") as f:
        json.dump(rows, f, indent=1)
    return rows


if __name__ == "__main__":
    ys = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    run(ys)
