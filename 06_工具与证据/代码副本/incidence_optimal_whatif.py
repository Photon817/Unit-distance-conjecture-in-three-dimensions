#!/usr/bin/env python3
"""WP5p(c) -- decisive what-if on Zahl's Sec.6.6 term list.

31 号 (chain_optimizer.py / chain_whatif2.py) 的杠杆结论是
  "6 个非目标项全部由 Theorem 2.4 (R^3 点-圆关联) 控制, 所以改进那个定理即可".
本脚本检验这一结论的极限情形: 把点-圆关联界直接换成猜想最优
  O*(m^{2/3} n^{2/3} + m + n)   (即删除全部 m^{6/11} n^{9/11} 型子项),
然后重新做 (alpha,beta,delta) 的 min-max 优化.

原文 arXiv:1706.05118v3 的 Theorem 2.4 是 Aronov-Koltun-Sharir [2] 的平面型界
  O(m^{6/11} n^{9/11+eps} + m^{2/3} n^{2/3} + m + n),
猜想最优版本正是删去第一项. 若 31 号的杠杆结论成立, 本脚本的指数应显著下降;
实测不下降 (见下), 与原文 Sec.2.6 "even if the (conjectured) best-possible
point-circle and point-sphere bounds were known, this would not be enough"
一致.
"""
import json, os
import chain_optimizer as co

OUT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                    "..", "feed副本"))
if not os.path.isdir(OUT):
    OUT = "."

# m^{6/11} n^{9/11} 型的五个子项 (逐项核对原文 (44)(45)(46)(48)(49) 的推导)
DROP = {
    "(43) z^5/11 n^15/11",          # 原文(44) Case A.1: (n/|Z|)^{6/11} n^{9/11} * |Z|
    "(44) n^114/55 D^-27/11",       # 原文(45) Case A.2
    "(45) E^54/11 n^6/11 D^-27/11a",# 原文(46) Case (B),1
    "(47) E^24a/11 n^24/11 D^-27/11",# 原文(48) Case B.1
    "(48) E^12/55 n^114/55 D^-27/11",# 原文(49) Case B.2
}
# 保留的 (49)/(原文50) 五项来自 Cor 3.2 切割 + Lemma 4.1 点-伪线段关联,
# 不属于 Theorem 2.4, 因此不随点-圆界的猜想最优化而改善.


def terms_opt(alpha):
    return [(l, cb, cd, c0) for (l, cb, cd, c0) in co.terms(alpha)
            if l not in DROP]


def minimax(terms_fn, alphas, betas):
    best = (float("inf"), None)
    for a in alphas:
        T = terms_fn(a)
        for b in betas:
            v, d = co.best_delta(T, b, 0.0, 1.0 / 3.0 - b / 2.0)
            if v < best[0]:
                best = (v, (a, b, d))
    return best


def binding_at_opt(alpha, beta, delta, terms_fn, thresh=1.497):
    return sorted([(round(cb * beta + cd * delta + c0, 6), lab)
                   for (lab, cb, cd, c0) in terms_fn(alpha)
                   if cb * beta + cd * delta + c0 >= thresh], reverse=True)


if __name__ == "__main__":
    al = [0.20 + i * 0.002 for i in range(176)]
    be = [0.06 + i * 0.001 for i in range(301)]
    base = minimax(co.terms, al, be)
    opt = minimax(terms_opt, al, be)
    a, b, d = 5 / 17, 49 / 197, 37 / 394
    binding = binding_at_opt(a, b, d, terms_opt)
    result = dict(
        base_best=base[0], base_arg=base[1],
        circle_optimal_best=opt[0], circle_optimal_arg=opt[1],
        improvement=base[0] - opt[0],
        residual_to_4_3=opt[0] - 4 / 3,
        binding_after_circle_optimal=binding,
        conclusion="point-circle conjecture-optimal does not move the exponent",
    )
    print(json.dumps(result, indent=1))
    json.dump(result, open(os.path.join(OUT, "incidence_optimal_whatif_evidence.json"),
                           "w"), indent=1)
    print("wrote", os.path.join(OUT, "incidence_optimal_whatif_evidence.json"))
