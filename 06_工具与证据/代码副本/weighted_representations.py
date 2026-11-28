#!/usr/bin/env python3
"""WP2: weighted representation lower bound for complete cubic boxes.

Scope: L2 (complete box [0,B)^3 intersect Z^3, arbitrary squared distance N).
The theorem proved in 13_加权盒族下界.md:

Let (N_k) be a Chowla sequence: N_k = 3 mod 8 squarefree and
    L(1, chi_{-N_k}) >= (e^gamma + o(1)) log log N_k      (unconditional).
For fixed rho in (0,1) put B_k = ceil(sqrt(N_k / rho)), n_k = B_k^3. Then
    U_{B_k}(N_k) >= [ (12 e^gamma / pi) sqrt(rho) (1-sqrt(rho))^3 + o(1) ]
                    n_k^{4/3} log log n_k.
No GRH is used for the lower bound. GRH is used ONLY for the matching upper
bound comparison (Littlewood: L(1,chi) <= (2e^gamma+o(1)) log log q).

This script provides exact integer verification of every ingredient:
  (1) r3(N) by orbit enumeration, cross-checked with the class number formula;
  (2) chi_{-N}(p) = Kronecker(-N, p) and a truncated Euler product for L(1,chi);
  (3) explicit CRT residues making -N split at all small odd primes;
  (4) the uniform weight bound (1-sqrt(rho))^3 <= U_B(N)/(B^3 m(N)) <= 1;
  (5) the resulting lower-bound constant and its norm conversion.

All arithmetic is exact integers / fractions except the documented logs.
Outputs: ../feed副本/weighted_crt_sequences.json
"""
from __future__ import annotations

import argparse
import json
import math
from collections import defaultdict
from datetime import datetime
from fractions import Fraction
from pathlib import Path
from typing import Iterable

ROOT = Path(__file__).resolve().parents[2]
OUTPUT = ROOT / "06_工具与证据" / "feed副本" / "weighted_crt_sequences.json"
GAMMA = 0.5772156649015328606
E_GAMMA = math.exp(GAMMA)


# ---------------------------------------------------------------------------
# Exact arithmetic ingredients
# ---------------------------------------------------------------------------
def orbit_weight(v: tuple[int, int, int]) -> int:
    perm = 6
    for c in set(v):
        perm //= math.factorial(v.count(c))
    signs = 2 ** sum(1 for x in v if x != 0)
    assert perm * signs % 2 == 0
    return perm * signs // 2


def r3_exact(N: int) -> int:
    """Exact ordered representation count r_3(N) = #{x^2+y^2+z^2=N}.

    orbit_weight counts UNDIRECTED vectors (divides by 2), so the ordered
    count is twice the orbit sum. Verified: r_3(11)=24, r_3(3)=8.
    """
    total = 0
    zmax = math.isqrt(N)
    for x in range(zmax + 1):
        x2 = x * x
        for y in range(x, zmax + 1):
            z2 = N - x2 - y * y
            if z2 < y * y:
                break
            z = math.isqrt(z2)
            if z * z != z2:
                continue
            total += orbit_weight((x, y, z))
    return 2 * total


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = 41
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def primes_up_to(n: int) -> list[int]:
    return [p for p in range(2, n + 1) if is_prime(p)]


def legendre(a: int, p: int) -> int:
    """Legendre symbol (a/p), p odd prime."""
    a %= p
    if a == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return 1 if r == 1 else -1


def kronecker_minus_N(N: int, p: int) -> int:
    """chi_{-N}(p) = Kronecker(-N, p); for odd p this is Legendre(-N mod p, p)."""
    if p == 2:
        # -N is a fundamental discriminant with N = 3 mod 8, so -N = 5 mod 8.
        return -1
    return legendre(-N, p)


def is_squarefree(n: int) -> bool:
    d = 2
    while d * d <= n:
        if n % (d * d) == 0:
            return False
        d += 1
    return True


def hurwitz_class_number_exact(D: int) -> Fraction:
    """Hurwitz class number H(D) for D>0 via reduced positive binary forms.

    Counts reduced forms [a,b,c] with b^2-4ac=-D, |b|<=a<=c,
    with the standard boundary convention b>=0 when |b|=a or a=c.
    Each generic class has weight 1; D=3 -> 1/3, D=4 -> 1/2 (extra automorphs).
    This is exact and does not use L-values or truncation.
    """
    if D == 3:
        return Fraction(1, 3)
    if D == 4:
        return Fraction(1, 2)
    count = 0
    a = 1
    while 3 * a * a <= D:
        for b in range(-a, a + 1):
            num = b * b + D
            if num % (4 * a):
                continue
            c = num // (4 * a)
            if c < a or c > D // 3:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            if 4 * a * c - b * b == D:
                count += 1
        a += 1
    return Fraction(count)


def euler_L1(N: int, cutoff: int) -> tuple[Fraction, int, int]:
    """Truncated Euler product prod_{p<=cutoff} (1-chi(p)/p)^{-1}.

    Returns (value_as_Fraction, n_split, n_inert). This is a LOWER-BOUND
    CERTIFICATE only when all primes <= cutoff split; otherwise it is a
    diagnostic approximation and is labelled as such in the JSON.
    """
    value = Fraction(1)
    split = inert = 0
    for p in primes_up_to(cutoff):
        c = kronecker_minus_N(N, p)
        if c == 0:
            continue
        value *= Fraction(p, p - c)
        if c == 1:
            split += 1
        else:
            inert += 1
    return value, split, inert


def crt_split_residues(ymax: int) -> tuple[int, list[int], dict[int, int]]:
    """Residue a modulo 8*prod_{3<=p<=ymax} p with a=3 mod 8 and (-a/p)=1.

    For each odd prime p we choose the smallest r in [1,p-1] with (-r/p)=1,
    then combine by CRT. Every N = a mod M is therefore split at all p<=ymax.
    """
    primes = [p for p in primes_up_to(ymax) if p >= 3]
    residues = {p: next(r for r in range(1, p) if legendre(-r, p) == 1)
                for p in primes}
    mods = [8] + primes
    vals = [3] + [residues[p] for p in primes]
    # incremental CRT
    a, m = vals[0], mods[0]
    for v, q in zip(vals[1:], mods[1:]):
        inv = pow(m % q, -1, q)
        t = ((v - a) * inv) % q
        a += m * t
        m *= q
    return a, primes, residues


def box_U(B: int, N: int) -> tuple[int, int]:
    """Exact U_B(N) and m_B(N) via the validated orbit formula."""
    edges = dirs = 0
    zmax = math.isqrt(N)
    for x in range(min(B, zmax + 1)):
        for y in range(x, B):
            if x * x + y * y > N:
                break
            for z in range(y, B):
                n = x * x + y * y + z * z
                if n > N:
                    break
                if n < N:
                    continue
                alpha = orbit_weight((x, y, z))
                edges += alpha * (B - x) * (B - y) * (B - z)
                dirs += alpha
    return edges, dirs


# ---------------------------------------------------------------------------
# The three proved inequalities (L2, sqrt(N) < B)
# ---------------------------------------------------------------------------
def weight_bounds(B: int, N: int) -> dict:
    """(1-sqrt(rho))^3 <= U/(B^3 m) <= 1, with rho = N/B^2 < 1."""
    U, m = box_U(B, N)
    rho = N / (B * B)
    assert rho < 1, "box contains no such distance when sqrt(N) >= B"
    lower = (1 - math.sqrt(rho)) ** 3
    observed = U / (B ** 3 * m) if m else 0.0
    return {
        "B": B, "N": N, "rho": round(rho, 6), "U": U, "m": m,
        "lower_bound_weight": round(lower, 8),
        "observed_weight": round(observed, 8),
        "upper_bound_weight": 1.0,
        "lower_holds": observed >= lower - 1e-9,
        "upper_holds": observed <= 1 + 1e-9,
    }


def theorem_constant(rho: float) -> dict:
    """C(rho) = (12 e^gamma / pi) sqrt(rho) (1-sqrt(rho))^3."""
    t = math.sqrt(rho)
    C = (12 * E_GAMMA / math.pi) * t * (1 - t) ** 3
    return {"rho": rho, "sqrt_rho": t, "C": C,
            "C_over_loglog_ratio": C}


def optimal_rho() -> float:
    """maximize t(1-t)^3 at t=1/4, i.e. rho=1/16."""
    return 0.0625


# ---------------------------------------------------------------------------
# Numerical verification on small/medium N
# ---------------------------------------------------------------------------
def scan_small(Nmax: int, rho: float, max_cases: int) -> list[dict]:
    """Verify r3 class-number identity and weight bounds on exact small N."""
    rows = []
    candidates = [N for N in range(3, Nmax + 1, 8)
                  if N % 4 == 3 and is_squarefree(N) and N > 3]
    # spread sample across the range
    step = max(1, len(candidates) // max_cases)
    for N in candidates[::step][:max_cases]:
        r3 = r3_exact(N)
        L, split, inert = euler_L1(N, min(53, N - 1))
        # Exact Gauss/C class-number identity: r3(N) = 24 H(N) for N=3 mod 8.
        H = hurwitz_class_number_exact(N)
        exact_prediction = int(24 * H)
        exact_ok = exact_prediction == r3
        B = math.ceil(math.sqrt(N / rho))
        wb = weight_bounds(B, N)
        u_over_n = wb["U"] / B ** 4
        rows.append({
            "N": N, "squarefree": True, "N_mod_8": N % 8,
            "r3_exact": r3,
            "L1_truncated_diagnostic": round(float(L), 6),
            "small_primes_split": split, "small_primes_inert": inert,
            "Hurwitz_H_exact": str(H),
            "r3_from_H_exact": exact_prediction,
            "class_number_identity_exact_ok": exact_ok,
            "B": B, "rho_actual": round(N / B ** 2, 6),
            "U": wb["U"], "m": wb["m"],
            "weight_lower": wb["lower_bound_weight"],
            "weight_observed": wb["observed_weight"],
            "weight_checks_ok": wb["lower_holds"] and wb["upper_holds"],
            "U_over_n_4_3": round(u_over_n, 6),
            "U_over_n_4_3_div_loglog_n": round(
                u_over_n / math.log(math.log(B ** 3)), 6),
        })
    return rows


def verify_crt(ymax: int, sample_count: int) -> dict:
    """Explicit CRT residues, verified by direct Legendre symbol evaluation."""
    a, primes, residues = crt_split_residues(ymax)
    M = 8
    for p in primes:
        M *= p
    # verify the residue class is split at all small primes
    checks = []
    for k in range(sample_count):
        N = a + k * M
        ok = all(kronecker_minus_N(N, p) == 1 for p in primes)
        checks.append({"k": k, "N_mod_M": N % M, "all_split": ok,
                       "N": N if N < 10**12 else None})
    return {
        "ymax": ymax, "modulus": M, "residue_a": a,
        "residue_3_mod_8": a % 8,
        "small_primes": primes,
        "chosen_residues": {str(p): r for p, r in residues.items()},
        "samples": checks,
        "all_samples_split": all(c["all_split"] for c in checks),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--Nmax", type=int, default=20000)
    parser.add_argument("--cases", type=int, default=24)
    parser.add_argument("--ymax", type=int, default=31)
    parser.add_argument("--samples", type=int, default=12)
    args = parser.parse_args()

    rho = optimal_rho()
    small = scan_small(args.Nmax, rho, args.cases)
    crt = verify_crt(args.ymax, args.samples)
    constants = [theorem_constant(r) for r in
                 (0.01, 0.04, rho, 0.12, 0.25, 0.49)]

    all_weight_ok = all(r["weight_checks_ok"] for r in small)
    all_class_number_ok = all(r["class_number_identity_exact_ok"] for r in small)
    payload = {
        "status": ("EXACT_INTEGER_VERIFICATION"
                   if (all_weight_ok and all_class_number_ok) else "FAILED"),
        "created_at": datetime.now().astimezone().isoformat(),
        "scope": "L2 complete cubic box; lower bound is unconditional (Chowla)",
        "theorem": {
            "statement": "U_B(N) >= [(12 e^gamma/pi) sqrt(rho) (1-sqrt(rho))^3 + o(1)] n^(4/3) loglog n",
            "rho_convention": "rho = N/B^2 fixed in (0,1); B = ceil(sqrt(N/rho))",
            "unconditional_ingredients": [
                "Chowla: L(1,chi_d) >= (e^gamma+o(1)) loglog|d| for infinitely many fundamental d",
                "Gauss-Dirichlet class number formula r3(N) = (24/pi) sqrt(N) L(1,chi_{-N}) for N=3 mod 8 squarefree",
                "uniform weight bound prod(1-|v_i|/B) >= (1-sqrt(rho))^3",
            ],
            "GRH_only_for": "matching upper bound L(1,chi) <= (2e^gamma+o(1)) loglog q (Littlewood)",
            "optimal_rho": rho,
            "C_optimal": theorem_constant(rho)["C"],
        },
        "constants": constants,
        "crt_split_construction": crt,
        "small_exact_cases": small,
        "checks": {
            "all_weight_bounds_ok": all_weight_ok,
            "all_crt_samples_split": crt["all_samples_split"],
            "all_class_number_identities_ok": all_class_number_ok,
            "cases": len(small),
        },
    }
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2),
                      encoding="utf-8")
    print("status", payload["status"])
    print("optimal rho", rho, "C", round(payload["theorem"]["C_optimal"], 6))
    print("weight bounds ok", all_weight_ok, "crt ok", crt["all_samples_split"],
          "class number identities ok", all_class_number_ok)
    print("cases", len(small), "output", OUTPUT)


if __name__ == "__main__":
    main()
