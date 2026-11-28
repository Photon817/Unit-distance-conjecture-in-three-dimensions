#!/usr/bin/env python3
"""WP5p -- re-derive Zahl's exponent optimization (Section 6.6) from the paper's own
term list, then ask the what-if question: can any choice of (alpha,beta,delta)
reach 4/3 ?

Terms are transcribed from arXiv:1706.05118v3, equations (39),(40),(42),(43),(44),
(45),(47),(48),(49) and the table on p.41.  With D = n^beta, E = n^delta each term is
  exponent = c_a*alpha + c_b*beta + c_d*delta + c_0      (for fixed alpha the map is
linear in (beta,delta)), plus the alpha*beta and alpha*delta cross terms which are
absorbed into the coefficients after alpha is fixed.
"""
import math, json, os
from fractions import Fraction as F

OUT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "feed副本"))
if not os.path.isdir(OUT):
    OUT = "."


def terms(alpha):
    """return list of (label, coef_beta, coef_delta, const) at the given alpha."""
    a = alpha
    T = []
    def add(lab, cb, cd, c0):
        T.append((lab, cb, cd, c0))
    # (39):  n D^2  and the O(D^4) term
    add("(39) nD^2", 2, 0, 1)
    add("(39) D^4", 4, 0, 0)
    # (40) / (42) etc.
    add("(40) n^2D^-3", -3, 0, 2)
    add("(42) n^{1+a}", 0, 0, 1 + a)
    # (43): Case (A.1), |Z2| <= n^{1/4} -- constants in all parameters
    add("(43) z^5/11 n^15/11", 0, 0, 65 / 44)
    add("(43) z^1/3 n^4/3", 0, 0, 17 / 12)
    add("(43) zn", 0, 0, 5 / 4)
    # (44): Case (A.2)
    add("(44) n^114/55 D^-27/11", -27 / 11, 0, 114 / 55 + 4 / 55 * a)
    add("(44) n^28/15 D^-2", -2, 0, 28 / 15 + a / 5)
    add("(44) n^4/5", 0, 0, 4 / 5 + 4 / 5 * a)
    add("(44) n^2D^-3", -3, 0, 2)
    # (45)
    add("(45) n^2D^-3", -3, 0, 2)
    add("(45) E^54/11 n^6/11 D^-27/11a", -27 / 11 * a, 54 / 11 * (1 - a), 6 / 11 + 18 / 11 * a)
    add("(45) E^14/3 n^2/3 D^-2a", -2 * a, 14 / 3 - 4 * a, 2 / 3 + 4 / 3 * a)
    add("(45) nE^4", 0, 4, 1)
    add("(45) E^6 n^2a D^-3a", -3 * a, 6 - 6 * a, 2 * a)
    # (47)
    add("(47) E^24a/11 n^24/11 D^-27/11", -27 / 11 + 12 / 11 * a, 24 / 11 * a, 24 / 11 - 8 / 11 * a)
    add("(47) E^2/3+2a n^2 D^-2", -2 + a, 2 / 3 + 2 * a, 2 - 2 / 3 * a)
    add("(47) nE^4", 0, 4, 1)
    add("(47) n^2D^-3", -3, 0, 2)
    # (48)
    add("(48) E^12/55 n^114/55 D^-27/11", -27 / 11 - 12 / 55 * a, 12 / 55 - 24 / 55 * a,
        114 / 55 + 8 / 55 * a)
    add("(48) E^14/15 n^28/15 D^-2", -2 - 3 / 5 * a, 14 / 15 - 6 / 5 * a, 28 / 15 + 2 / 5 * a)
    add("(48) E^22/5 n^4/5", -12 / 5 * a, 22 / 5 - 24 / 5 * a, 4 / 5 + 8 / 5 * a)
    add("(48) n^2D^-3", -3, 0, 2)
    # (49)
    add("(49) E^1/2 n^2 D^-9/4", -9 / 4, 1 / 2, 2)
    add("(49) E^2/3+2a n^2 D^-2", -2 + a, 2 / 3 + 2 * a, 2 - 2 / 3 * a)
    add("(49) nE^4", 0, 4, 1)
    add("(49) n^8/3 D^-4 E^-2", -4, -2, 8 / 3)
    add("(49) n^3 D^-9/2 E^-3", -9 / 2 + 3 / 2 * a, -3 + 3 * a, 3 - a)
    return T


def best_delta(T, beta, lo=0.0, hi=None):
    """min over delta in [lo,hi] of max_i (cb*beta + cd*delta + c0)."""
    if hi is None:
        hi = 1.0 / 3.0 - beta / 2.0
    if hi < lo:
        return float("inf"), None
    lines = [(cb * beta + c0, cd) for (_, cb, cd, c0) in T]
    cand = {lo, hi}
    for i in range(len(lines)):
        for j in range(i + 1, len(lines)):
            di, dj = lines[i][1], lines[j][1]
            if abs(di - dj) > 1e-12:
                x = (lines[j][0] - lines[i][0]) / (di - dj)
                if lo < x < hi:
                    cand.add(x)
    best, bd = float("inf"), None
    for x in cand:
        v = max(c + d * x for c, d in lines)
        if v < best:
            best, bd = v, x
    return best, bd


def minimise(alphas, betas, delta_hi6=False):
    best = (float("inf"), None)
    for a in alphas:
        T = terms(a)
        for b in betas:
            hi = 1.0 / 3.0 - b / 2.0
            if delta_hi6:
                hi = min(hi, 1.0 / 6.0)
            v, d = best_delta(T, b, 0.0, hi)
            if v < best[0]:
                best = (v, (a, b, d))
    return best


def at(alpha, beta, delta):
    T = terms(alpha)
    val, lab = max(((cb * beta + cd * delta + c0, lab) for (lab, cb, cd, c0) in T))
    return val, lab


if __name__ == "__main__":
    print("--- check the paper's point (alpha,beta,delta) = (5/17, 49/197, 37/394)")
    a, b, d = 5 / 17, 49 / 197, 37 / 394
    print("   max term = %.6f  (= 295/197 = %.6f)" % (at(a, b, d)[0], 295 / 197))
    T = terms(a)
    vals = sorted(((cb * b + cd * d + c0, lab) for (lab, cb, cd, c0) in T), reverse=True)
    for v, lab in vals[:9]:
        print("   %.6f   %s" % (v, lab))

    print("\n--- global min-max over (alpha,beta) with optimal delta, 0<=d<=1/3-b/2")
    al = [0.24 + i * 0.002 for i in range(131)]
    be = [0.15 + i * 0.001 for i in range(201)]
    v, p = minimise(al, be)
    print("   best = %.6f at alpha=%.4f beta=%.4f delta=%.4f" % (v, *p))
    print("   65/44 = %.6f ; 295/197 = %.6f ; 4/3 = %.6f" % (65 / 44, 295 / 197, 4 / 3))

    print("\n--- bound with beta forced so that 1+2beta = 4/3  (beta = 1/6)")
    v2, p2 = minimise([0.24 + i * 0.002 for i in range(131)], [1 / 6])
    print("   best at beta=1/6 : %.6f  (alpha=%.4f delta=%.4f)" % (v2, p2[0], p2[2]))

    print("\n--- with the extra constraint delta <= 1/6")
    v3, p3 = minimise(al, be, delta_hi6=True)
    print("   best = %.6f at alpha=%.4f beta=%.4f delta=%.4f" % (v3, *p3))

    json.dump(dict(paper_point=at(a, b, d)[0], global_best=v, global_arg=p,
                   beta_one_sixth=v2, beta_one_sixth_arg=p2,
                   with_delta_1_6=v3, with_delta_1_6_arg=p3,
                   floor_65_44=65 / 44, target=4 / 3),
              open(os.path.join(OUT, "chain_optimizer_evidence.json"), "w"), indent=1)
    print("\nwrote", os.path.join(OUT, "chain_optimizer_evidence.json"))


def minmax_with_shift(shift_label, theta, al=None, be=None):
    if al is None:
        al = [0.24 + i * 0.004 for i in range(66)]
    if be is None:
        be = [0.10 + i * 0.004 for i in range(76)]
    best = float("inf")
    for a in al:
        T = terms(a)
        T = [(lab, cb, cd, c0 - (theta if lab == shift_label else 0.0))
             for (lab, cb, cd, c0) in terms(a)]
        for b in be:
            v, _ = best_delta(T, b, 0.0, 1.0 / 3.0 - b / 2.0)
            if v < best:
                best = v
    return best


def required_shift(label, target=4.0 / 3.0):
    lo, hi = 0.0, 1.2
    if minmax_with_shift(label, hi) > target:
        return None
    for _ in range(28):
        mid = (lo + hi) / 2
        if minmax_with_shift(label, mid) > target:
            lo = mid
        else:
            hi = mid
    return hi


def report():
    print("\n=== which single inequality must improve, and by how much, to reach 4/3 ?")
    a, b, d = 5 / 17, 49 / 197, 37 / 394
    vals = sorted(((cb * b + cd * d + c0, lab) for (lab, cb, cd, c0) in terms(a)), reverse=True)
    seen = set()
    rows = []
    for v, lab in vals:
        if lab in seen:
            continue
        seen.add(lab)
        th = required_shift(lab)
        rows.append((lab, v, th))
        print("  %-34s at paper-opt %.4f   需要单点改善 theta = %s"
              % (lab, v, ("%.4f" % th) if th is not None else ">1.2 (单点无效)"))
    json.dump([dict(term=l, value_at_opt=v, theta=t) for l, v, t in rows],
              open(os.path.join(OUT, "chain_whatif_evidence.json"), "w"), indent=1)
    print("wrote", os.path.join(OUT, "chain_whatif_evidence.json"))


if __name__ == "__main__":
    print("\n--- binding terms when beta is forced to 1/6")
    T = terms(0.294)
    v, dd = best_delta(T, 1 / 6)
    print("   best %.4f at delta=%.4f" % (v, dd))
    for x, lab in sorted(((cb * (1 / 6) + cd * dd + c0, lab) for (lab, cb, cd, c0) in T),
                         reverse=True)[:6]:
        print("   %.4f  %s" % (x, lab))
    report()
