"""Validate the arithmetic identities used for r3 (sum of three squares).

Checks:
  (1) brute force r3(n) = #{(x,y,z) in Z^3 : x^2+y^2+z^2 = n}
  (2) class number h(D) of discriminant D<0 by counting reduced primitive forms
  (3) r3(n) = 12 h(-4n)  for n = 1,2 mod 4
      r3(n) = 24 h(-n)   for n = 3 mod 8  (n > 3)
"""
from math import isqrt, gcd


def r3_brute(n):
    c = 0
    R = isqrt(n)
    for x in range(-R, R + 1):
        rem = n - x * x
        Ry = isqrt(rem)
        for y in range(-Ry, Ry + 1):
            rem2 = rem - y * y
            z = isqrt(rem2)
            if z * z == rem2:
                c += 1 if z == 0 else 2
    return c


def h_class(D):
    """Number of reduced primitive positive definite forms of discriminant D<0."""
    assert D < 0
    h = 0
    B = isqrt((-D) // 3)
    for a in range(1, B + 1):
        for b in range(-a, a + 1):
            num = b * b - D
            if num % (4 * a):
                continue
            c = num // (4 * a)
            if c < a:
                continue
            if gcd(gcd(a, abs(b)), c) != 1:
                continue
            if abs(b) == a or a == c:
                if b < 0:
                    continue
            h += 1
    return h


if __name__ == "__main__":
    print(" n   r3  h(-4n) 12h   h(-n) 24h  case")
    for n in range(1, 81):
        r3 = r3_brute(n)
        if n % 4 in (1, 2):
            h4 = h_class(-4 * n)
            print(f"{n:3d} {r3:4d} {h4:5d} {12*h4:4d}    --   --   1,2 mod 4  match={r3==12*h4}")
        elif n % 8 == 3:
            h1 = h_class(-n)
            print(f"{n:3d} {r3:4d}   --   --  {h1:4d} {24*h1:4d}  3 mod 8    match={r3==24*h1 if n>3 else 'n=3 special'}")
    # extra: check 4h for 3 mod 8 too
    print("\n3 mod 8: r3 vs 8*h(-4n):")
    for n in range(3, 200):
        if n % 8 == 3:
            print(n, r3_brute(n), 8 * h_class(-4 * n), 24 * h_class(-n))
