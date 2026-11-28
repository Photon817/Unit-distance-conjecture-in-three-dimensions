"""Verify N(k) = r3(k)/2 for k=1 mod 3 and r3(k)/4 for k=2 mod 3."""
from r3tools import r3_sieve
from test_conjB import shifted_count

bad = 0; n1 = n2 = 0
for k in range(1, 3001):
    if k % 3 == 0:
        continue
    r3 = r3_sieve(k)
    if r3 == 0:
        continue
    N = shifted_count(k, (1, 1, 1), 3)
    if k % 3 == 1:
        n1 += 1
        ok = (2 * N == r3)
    else:
        n2 += 1
        ok = (4 * N == r3)
    if not ok:
        bad += 1
        print("FAIL", k, r3, N)
print(f"checked {n1} k=1 mod 3, {n2} k=2 mod 3; failures: {bad}")
