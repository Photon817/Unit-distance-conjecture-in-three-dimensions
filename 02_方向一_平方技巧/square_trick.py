"""Direction 1: a *provable* improvement over the CRT construction.

CRT:        n = P - 1            ->  y(n) ~ ln n
Square trick: n = P - m^2, m ~ sqrt(P)  ->  y(n) ~ 2 ln n   (this file)

Theorem.  Let P = prod_{3<=p<=y} p.  For every y there is a squarefree
n = P - m^2 with  gcd(m,P)=1,  n = 1 or 2 (mod 4),  and
      n <= 2*J*sqrt(P),   J = O(log y),
so  y(n) >= 2 ln n - O(log log y).  Moreover chi_{-4n}(p) = 1 for every
odd p <= y, because n = -m^2 (mod p) and p does not divide m.
"""
import time
from math import isqrt, log
from r3tools import primes_upto, r3_sieve, is_squarefree
from route1 import chi_minus4n

GAMMA = 0.5772156649015329
C = 12 * 2.718281828459045 ** GAMMA / 3.141592653589793


def square_trick(y, primes, window=4000):
    P = 1
    for p in primes:
        p = int(p)
        if p > y:
            break
        if p >= 3:
            P *= p
    m0 = isqrt(P)
    best = None
    for j in range(window):
        m = m0 - j
        if m <= 1:
            break
        if m % 2 == 0:
            # want n = P - m^2 = 1 or 2 mod 4
            n = P - m * m
            if n % 4 not in (1, 2):
                continue
        else:
            n = P - m * m
            if n % 4 not in (1, 2):
                continue
        from math import gcd
        if gcd(m, P) != 1:
            continue
        if not is_squarefree(n, primes):
            continue
        best = (m, n)
        break
    return P, best


if __name__ == "__main__":
    primes = primes_upto(10 ** 7)
    print(f"{'y':>3} {'n=P-m^2':>16} {'ln n':>6} {'r3(n)':>10} {'g':>8} "
          f"{'lnln n':>6} {'y_eff':>5} {'g/ln y':>7} {'g/(C lnln)':>10}")
    for y in [11, 13, 17, 19, 23, 29, 31, 37, 41, 43]:
        t0 = time.time()
        P, best = square_trick(y, primes)
        if best is None:
            print(y, "no candidate")
            continue
        m, n = best
        r3 = r3_sieve(n)
        g = r3 / (n ** 0.5)
        ll = log(log(n))
        # effective cutoff
        yef = 1
        for p in primes:
            p = int(p)
            if p > 100000:
                break
            if p == 2:
                continue
            if chi_minus4n(p, n) == 1:
                yef = p
            else:
                break
        print(f"{y:>3} {n:>16} {log(n):6.2f} {r3:>10} {g:8.3f} {ll:6.3f} "
              f"{yef:5d} {g/log(y):7.3f} {g/(C*ll):10.3f}   ({time.time()-t0:.1f}s)",
              flush=True)
