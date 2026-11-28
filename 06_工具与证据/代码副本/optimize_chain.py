#!/usr/bin/env python3
"""6-term model of Zahl 6.6 (Remark 6.1) and sensitivity of the nD^2 term.

Terms are the six distinct active expressions at (a,b,d)=(5/17,49/197,37/394);
all equal 295/197.  We re-solve  min max_i T_i  with one term multiplied by n^-c.
"""
import numpy as np
from scipy.optimize import minimize

def terms(x, mod=None):
    a, b, d = x
    T = [1 + 2*b,
         (24/11)*a*d + (24/11 - (8/11)*a) + (-27/11 + (12/11)*a)*b,
         (2/3 + 2*a)*d + (2 - (2/3)*a) + (-2 + a)*b,
         (12/55 - (24/55)*a)*d + (114/55 + (8/55)*a) + (-27/11 - (12/55)*a)*b,
         (14/15 - (6/5)*a)*d + (28/15 + (2/5)*a) + (-2 - (3/5)*a)*b,
         3 - a + (-9/2 + 3*a/2)*b + (-3 + 3*a)*d]
    if mod is not None:
        i, c = mod
        T[i] = T[i] - c
    return np.array(T)

def opt(mod=None, starts=60, seed=0):
    rng = np.random.default_rng(seed)
    best = (1e9, None)
    cons = [{'type': 'ineq', 'fun': lambda x: 1/3 - x[1]/2 - x[2]},
            {'type': 'ineq', 'fun': lambda x: x[2]},
            {'type': 'ineq', 'fun': lambda x: 0.5 - x[0]},
            {'type': 'ineq', 'fun': lambda x: x[0]}]
    for _ in range(starts):
        x0 = np.array([rng.uniform(0, 0.5), rng.uniform(0, 0.55), rng.uniform(0, 0.30)])
        x0[2] = min(x0[2], 1/3 - x0[1]/2)
        r = minimize(lambda x: np.max(terms(x, mod)), x0, method='SLSQP',
                     bounds=[(0, 0.5), (0, 0.6), (0, 0.34)], constraints=cons,
                     options={'maxiter': 500, 'ftol': 1e-12})
        if r.fun < best[0]:
            best = (r.fun, r.x)
    return best

if __name__ == "__main__":
    base, x = opt()
    print("base opt = %.6f at %s" % (base, np.round(x, 6)))
    print("per-term n^-0.1 sensitivity:")
    for i in range(6):
        v, _ = opt((i, 0.1))
        print("  term %d: opt=%.6f  drop=%.6f" % (i, v, base - v))
    print("nD^2 -> n^(1-c) D^2:")
    for c in (0.22, 0.26, 0.28, 0.29, 0.30, 0.32):
        v, _ = opt((0, c))
        print("  c=%.2f  opt=%.6f" % (c, v))
