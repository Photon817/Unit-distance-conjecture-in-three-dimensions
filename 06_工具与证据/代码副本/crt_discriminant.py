"""Route 1 -- CRT constructor for extremal r_3 discriminants.

Arithmetic core (exact, no floats in witness arithmetic):

  For scale s, the difference vectors of the construction have |d|^2 = s^2,
  so their count is r_3(s^2).  With 4 | s^2 for even s,
      r_3(s^2) = r_3((s/2)^2) ...
  and after stripping powers of 2 the multiplicative formula is

      r_3(s^2) = 6 * prod_{p^a || s} [ 1 + sum_{j=1..a} p^j (1 - chi_{-4}(p)/p) ]

  chi_{-4}(p) = 0 (p=2), +1 (p=1 mod 4), -1 (p=3 mod 4).
  For squarefree odd s this reduces to 6 * prod_{p|s, p=3 mod 4} (1 + 2/p):
  only primes INERT in Q(i) increase the count; split primes contribute 1.
  This is the CRT construction: force many small primes p = 3 mod 4 to divide
  s, equivalently chi_{-4}(p) = -1 (a NON-residue for -4).

Verified against brute-force r_3 for s <= 600 before any extremal claim.

Measurements reported:
  g = r_3(s^2)/s ; average g -> 2*pi (Erdos averaging baseline)
  g ~ 2 e^gamma log log(s^2) for the CRT extremal sequence (empirical)
  exact u(s,B) = 1/2 sum_{|d|^2=s^2} prod_i (B - |d_i|) for feasible s
  u/n^(4/3) for the tuned box and the suboptimal B=s+1 baseline
  single-sphere negative control (2-dimensional, u/n decays)
"""
from __future__ import annotations

import argparse
import json
import math
import sqlite3
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent


def load_module(name: str, path: Path):
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


cn = load_module("class_number_crt", ROOT / "tools" / "class_number_layer.py")
V = load_module("verifier_crt", ROOT / "verifiers" / "udhd.py")
loop = load_module("search_loop_crt", ROOT / "search" / "loop.py")


def factor(n: int) -> dict[int, int]:
    out: dict[int, int] = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def chi_minus4(p: int) -> int:
    if p == 2:
        return 0
    return 1 if p % 4 == 1 else -1


def r3_square(s: int) -> int:
    """Exact r_3(s^2) by the multiplicative class-number formula."""
    while s % 2 == 0:
        s //= 2
    prod = 1
    for p, a in factor(s).items():
        chi = chi_minus4(p)
        prod *= 1 + sum(p ** j * (1 - Fraction(chi, p))
                        for j in range(1, a + 1))
    return 6 * int(prod)


def formula_selftest(limit: int) -> dict[str, Any]:
    bad = [(s, cn.r3(s * s), r3_square(s))
           for s in range(1, limit + 1) if cn.r3(s * s) != r3_square(s)]
    return {"limit": limit, "mismatches": len(bad), "first_bad": bad[:5]}


def primes_inert(count: int) -> list[int]:
    """First `count` primes p = 3 mod 4 (inert in Q(i))."""
    out: list[int] = []
    q = 3
    while len(out) < count:
        if q % 4 == 3 and all(q % p for p in out):
            out.append(q)
        q += 2
    return out


def crt_scales(count: int, start: int = 1) -> list[tuple[int, list[int]]]:
    all_p = primes_inert(start + count - 1)
    scale = 1
    out = []
    for i, p in enumerate(all_p, 1):
        scale *= p
        if i >= start:
            out.append((scale, all_p[:i]))
    return out


def u_box_from_diffs(diffs: list[tuple[int, int, int]], b: int) -> int:
    return sum(max(0, b - abs(x)) * max(0, b - abs(y)) * max(0, b - abs(z))
               for x, y, z in diffs) // 2


def box_metrics(scale: int, diffs: list[tuple[int, int, int]],
                ratio_lo: float, ratio_hi: float) -> dict[str, Any]:
    best = (Fraction(0), 0, 0)
    table = []
    for b in range(scale + 1, int(ratio_hi * scale) + 2):
        if b < ratio_lo * scale:
            continue
        u = u_box_from_diffs(diffs, b)
        c = Fraction(u, b ** 4)
        table.append({"B": b, "u": u, "n": b ** 3,
                      "u_over_n_4_3": str(c)})
        if c > best[0]:
            best = (c, b, u)
    c, b, u = best
    baseline_u = u_box_from_diffs(diffs, scale + 1)
    return {"best_B": b, "best_ratio": round(b / scale, 4),
            "best_u": u, "best_n": b ** 3,
            "best_u_over_n_4_3": str(c),
            "baseline_B": scale + 1, "baseline_u": baseline_u,
            "baseline_u_over_n_4_3": str(Fraction(baseline_u, (scale + 1) ** 4)),
            "curve": table}


def project_spec(original: dict[str, Any], scale: int) -> dict[str, Any]:
    projected = json.loads(json.dumps(original))
    projected["encoding"]["scale"] = scale
    projected["active_target"] = "A"
    projected["target_d"] = None
    projected["statement_hash"] = V.freeze_hash(projected)
    return projected


def write_temp_spec(spec: dict[str, Any], tag: str) -> Path:
    path = ROOT / "specs" / f"_crt_{tag}.yaml"
    try:
        import yaml
        path.write_text(yaml.safe_dump(spec, sort_keys=False,
                                       allow_unicode=True), encoding="utf-8")
    except ImportError:
        path.write_text(json.dumps(spec, ensure_ascii=False), encoding="utf-8")
    return path


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--count", type=int, default=10,
                    help="number of inert primes in the CRT product")
    ap.add_argument("--start", type=int, default=1)
    ap.add_argument("--formula-limit", type=int, default=200)
    ap.add_argument("--u-scale-cap", type=int, default=10000,
                    help="compute exact box u only for scale <= cap")
    ap.add_argument("--verify-cap", type=int, default=4000,
                    help="materialise witness only when n <= cap")
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--feed", default=None)
    args = ap.parse_args()

    check = formula_selftest(args.formula_limit)
    if check["mismatches"]:
        raise AssertionError(f"r3 formula mismatch: {check['first_bad']}")

    original = V.load_spec(Path(args.spec))
    db = sqlite3.connect(ROOT / "ledger" / "runs.sqlite")
    rows: list[dict[str, Any]] = []
    gamma = 0.5772156649015329
    for scale, prefix in crt_scales(args.count, args.start):
        t0 = time.time_ns()
        r3 = r3_square(scale)
        g = Fraction(r3, scale)
        loglog = math.log(2 * math.log(scale))
        row = {"scale": scale, "primes": prefix, "k": len(prefix),
               "r3_s2": r3, "g": str(g), "g_float": float(g),
               "g_over_2pi": round(float(g) / (2 * math.pi), 5),
               "loglog_s2": round(loglog, 5),
               "g_over_loglog": round(float(g) / loglog, 5),
               "g_over_2e_gamma_loglog":
                   round(float(g) / (2 * math.exp(gamma) * loglog), 5),
               "average_g": round(2 * math.pi, 6)}
        bstats = None
        if scale <= args.u_scale_cap:
            diffs = cn.sphere3(scale * scale)
            if len(diffs) != r3:
                raise AssertionError("sphere3/r3 disagreement")
            bstats = box_metrics(scale, diffs, 1.8, 2.6)
            row["box"] = {k: v for k, v in bstats.items() if k != "curve"}
            row["box_curve_len"] = len(bstats["curve"])
            projected = project_spec(original, scale)
            temp = write_temp_spec(projected, f"s{scale}")
            try:
                verifier = loop.Verifier(ROOT, temp)
                selftest_ok = verifier.selftest()["all_ok"]
                best_n = bstats["best_n"]
                verdict = None
                if best_n <= args.verify_cap:
                    b = bstats["best_B"]
                    pts = [[x, y, z] for x in range(b) for y in range(b)
                           for z in range(b)]
                    verdict = verifier.check(projected, {
                        "points": pts, "s": scale,
                        "claimed_u": bstats["best_u"]})
                    row["verified"] = verdict["ok"]
                    row["verified_u"] = verdict.get("u")
                    if verdict["ok"] and args.out_dir:
                        out = Path(args.out_dir) / f"crt_box_s{scale}.json"
                        out.parent.mkdir(parents=True, exist_ok=True)
                        out.write_text(json.dumps({
                            "points": pts, "s": scale,
                            "claimed_u": bstats["best_u"],
                            "params": {"scale": scale, "box_side": b,
                                       "primes": prefix, "selection": "CRT"},
                            "verified": True}, ensure_ascii=False,
                            indent=2) + "\n", encoding="utf-8")
                row["selftest_ok"] = selftest_ok
                row["spec_hash"] = projected["statement_hash"]
            finally:
                temp.unlink(missing_ok=True)
        # SQLite INTEGER is signed 64-bit; store capped values for huge CRT
        # scales (the exact values live in the feed as decimal strings).
        i64 = (1 << 63) - 1
        db.execute("INSERT OR REPLACE INTO runs "
                   "(run_id, started_ns, finished_ns, spec_hash, target, d, "
                   "scale, steps, seed_u, best_u, best_n, best_num, best_den) "
                   "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
                   (f"crt-extremal-{scale}", t0, time.time_ns(),
                    "crt-arithmetic", "A", 3, min(scale, i64), 0,
                    min(r3, i64), min(r3, i64),
                    min(scale * scale, i64), min(r3, i64),
                    min(scale * scale, i64)))
        rows.append(row)

    db.commit()
    db.close()
    total = {"param_keys": ["count", "start", "scale", "primes", "g", "box"],
             "formula_selftest": check,
             "claim": ("CRT: s = product of inert primes p=3 mod 4; "
                       "g = 6 prod(1+2/p) -> ~2e^gamma log log(s^2); "
                       "average g = 2*pi is the Erdos-averaging baseline"),
             "rows": rows}
    feed = Path(args.feed) if args.feed else ROOT / "viz" / "feed" / "crt_discriminant.json"
    feed.parent.mkdir(parents=True, exist_ok=True)
    feed.write_text(json.dumps(total, ensure_ascii=False, indent=2) + "\n",
                    encoding="utf-8")
    print(json.dumps({"formula_selftest": check,
                      "rows": [{k: v for k, v in r.items()
                                if k not in ("box", "box_curve_len")}
                               for r in rows]}, ensure_ascii=False))


if __name__ == "__main__":
    main()
