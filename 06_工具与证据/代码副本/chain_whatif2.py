#!/usr/bin/env python3
"""WP5p(b) -- quantified what-if on Zahl's Sec.6.6 term list.

Question A: if every non-target inequality improved by a factor n^{-theta}
            (i.e. its exponent drops by theta), how large must theta be for the
            chain to reach 4/3 ?
Question B: same, but uniformly on all terms including (39) nD^2.
Question C: with beta pinned at 1/6 (which is what 1+2beta = 4/3 requires), how
            big is the residual, and therefore how much must the "other" block
            improve ?
"""
import json, os
import chain_optimizer as co

OUT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "feed副本"))
if not os.path.isdir(OUT):
    OUT = "."

TARGET = "nD^2"


def minmax(labels, theta, al, be):
    best = float("inf")
    for a in al:
        T = [(lab, cb, cd, c0 - (theta if lab in labels else 0.0))
             for (lab, cb, cd, c0) in co.terms(a)]
        for b in be:
            v, _ = co.best_delta(T, b, 0.0, 1.0 / 3.0 - b / 2.0)
            if v < best:
                best = v
    return best


def solve(labels, al, be, target=4.0 / 3.0):
    if minmax(labels, 1.0, al, be) > target:
        return None
    lo, hi = 0.0, 1.0
    for _ in range(22):
        mid = (lo + hi) / 2
        if minmax(labels, mid, al, be) > target:
            lo = mid
        else:
            hi = mid
    return hi


if __name__ == "__main__":
    al = [0.24 + i * 0.004 for i in range(66)]
    be = [0.08 + i * 0.004 for i in range(96)]
    all_labels = {lab for (lab, _, _, _) in co.terms(5 / 17)}
    others = all_labels - {'(39) nD^2'}

    print("=== A: improve every term EXCEPT the target term (39) nD^2")
    tA = solve(others, al, be)
    print("   theta_A =", tA)

    print("=== B: improve ALL terms uniformly (including (39) nD^2)")
    tB = solve(all_labels, al, be)
    print("   theta_B =", tB)

    print("=== C: beta pinned at 1/6 (needed for 1+2beta = 4/3)")
    T = co.terms(0.294)
    v, d = co.best_delta(T, 1 / 6)
    print("   best max at beta=1/6 : %.4f   residual = %.4f" % (v, v - 4 / 3))
    print("   -> the non-(39) block must improve by n^-%.4f to reach 4/3" % (v - 4 / 3))

    json.dump(dict(theta_others=tA, theta_all=tB,
                   beta_one_sixth_max=v, beta_one_sixth_residual=v - 4 / 3,
                   paper_optimum=295 / 197, target=4 / 3),
              open(os.path.join(OUT, "chain_whatif2_evidence.json"), "w"), indent=1)
    print("wrote", os.path.join(OUT, "chain_whatif2_evidence.json"))
