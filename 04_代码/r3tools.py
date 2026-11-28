"""Core tools: exact r3(n), class numbers, CRT construction of extremal n."""
import numpy as np
from math import isqrt, gcd


# ---------------------------------------------------------------- primes
def primes_upto(n):
    if n < 2:
        return np.array([], dtype=np.int64)
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i:: i] = False
    return np.nonzero(s)[0].astype(np.int64)


# ------------------------------------------------------- modular square root
def sqrt_mod(a, p):
    """Return one square root of a mod p (p odd prime) or None."""
    a %= p
    if a == 0:
        return 0
    if p == 2:
        return a
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    # Tonelli-Shanks
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = b * b % p
        t = t * c % p
        r = r * b % p
    return r


# ------------------------------------------------------------- exact r3(n)
def r3_sieve(n):
    """Exact number of (x,y,z) in Z^3 with x^2+y^2+z^2 = n, via a prime sieve.

    r3(n) = sum_x w(x) r2(n-x^2), and all M_x = n-x^2 are factored
    simultaneously by sieving x in the two residue classes x^2 = n (mod p).
    """
    X = isqrt(n)
    perfect = (X * X == n)
    R = (n - np.arange(X + 1, dtype=np.int64) ** 2).astype(np.int64)
    if perfect:
        R[X] = 1                      # will be overwritten: r2(0)=1
    G = np.ones(X + 1, dtype=np.int64)  # product of local factors
    # --- p = 2 is handled unconditionally (its local factor in r2 is 1)
    if X >= 1:
        xs2 = np.arange(n & 1, X + 1, 2, dtype=np.int64)  # x^2 = n (mod 2)
        sel = xs2
        while sel.size:
            m = (R[sel] & 1) == 0
            if not m.any():
                break
            sel = sel[m]
            R[sel] >>= 1
    # --- odd primes p <= X
    for p in primes_upto(X):
        p = int(p)
        if p == 2:
            continue
        a = n % p
        if a == 0:
            roots = (0,)
        else:
            r = sqrt_mod(a, p)
            if r is None:
                continue
            roots = (r,) if r == 0 else (r, p - r)
        for r0 in roots:
            xs = np.arange(r0, X + 1, p, dtype=np.int64)
            if xs.size == 0:
                continue
            exps = np.zeros(xs.size, dtype=np.int64)
            pos = np.arange(xs.size, dtype=np.int64)
            sel = xs
            while pos.size:
                m = (R[sel] % p) == 0
                if not m.any():
                    break
                pos, sel = pos[m], sel[m]
                R[sel] //= p
                exps[pos] += 1
            if (p & 3) == 1:
                G[xs] *= (exps + 1)
            else:
                G[xs] *= np.where(exps & 1, 0, 1)
    left = R > 1
    if left.any():
        v = R[left]
        G[left] *= np.where(v % 4 == 1, 2, 0)
    r2 = 4 * G
    if perfect:
        r2[X] = 1
    w = np.full(X + 1, 2, dtype=np.int64)
    w[0] = 1
    return int(np.dot(w, r2))


def r3_brute(n):
    c = 0
    for x in range(-isqrt(n), isqrt(n) + 1):
        rem = n - x * x
        for y in range(-isqrt(rem), isqrt(rem) + 1):
            z2 = rem - y * y
            z = isqrt(z2)
            if z * z == z2:
                c += 1 if z == 0 else 2
    return c


# ------------------------------------------------------- class numbers
def h_class(D):
    """h(D) for D<0 by counting reduced primitive forms (O(|D|))."""
    assert D < 0
    h = 0
    for a in range(1, isqrt((-D) // 3) + 1):
        for b in range(-a, a + 1):
            num = b * b - D
            if num % (4 * a):
                continue
            c = num // (4 * a)
            if c < a or gcd(gcd(a, abs(b)), c) != 1:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            h += 1
    return h


# --------------------------------------------------------- squarefree test
def is_squarefree(n, primes):
    for p in primes:
        p = int(p)
        if p * p > n:
            break
        if n % (p * p) == 0:
            return False
    return True


# -------------------------------------------------------------- CRT n(y)
def build_P(y, primes):
    P = 1
    for p in primes:
        p = int(p)
        if p > y:
            break
        if p >= 3:
            P *= p
    return P


def extremal_n(y, primes, max_tries=2000):
    """Smallest squarefree n = 2*P*m - 1 (m odd) with n = 1 mod 4.

    Then n = -1 (mod p) for every odd p<=y, so (-4n/p) = 1 for all such p:
    the character chi_{-4n} is +1 on every odd prime <= y.
    """
    P = build_P(y, primes)
    m = 1
    tries = 0
    while tries < max_tries:
        n = 2 * P * m - 1
        if n % 4 == 1 and is_squarefree(n, primes):
            return n, P
        m += 2
        tries += 1
    return None, P


# --------------------------------------------------- geometry: unit distances
def sphere_points(n):
    """All (x,y,z) with x^2+y^2+z^2 = n (as int64 array)."""
    pts = []
    X = isqrt(n)
    for x in range(-X, X + 1):
        rem = n - x * x
        for y in range(-isqrt(rem), isqrt(rem) + 1):
            z2 = rem - y * y
            z = isqrt(z2)
            if z * z == z2:
                pts.append((x, y, z))
                if z:
                    pts.append((x, y, -z))
    return np.array(pts, dtype=np.int64)


def unit_edges_cube(n, L):
    """# ordered pairs (u,v) in [0,L]^3 with |u-v|^2 = n."""
    pts = sphere_points(n)
    w = L + 1 - np.abs(pts)
    return int(np.sum(w[:, 0] * w[:, 1] * w[:, 2])), pts
