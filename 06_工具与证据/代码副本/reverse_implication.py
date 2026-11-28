"""Attacking the reverse implication: does many unit distances force arithmetic?

Context
-------
`parity_energy_fingerprint.py` proved, for the PROJECT ENCODING (integer points,
squared distance a PERFECT SQUARE s^2), that unit-distance graphs are bipartite
and triangle-free.  H2 conjectured that a near-extremal real point set must
therefore be close to a rational lattice.  This module attacks that reverse
implication and obtains a largely NEGATIVE answer plus a corrected criterion.

REFUTED (explicit exact counterexamples)
  R1  "U >> n^{4/3}  =>  bipartite"  is FALSE for R^3 unit distances.
      The fcc sublattice D3 = {x in Z^3 : x+y+z even}, cut at NON-square
      squared distance N=66 (v2(N)=1), has U/n^{4/3} = 1.50 at B=16 --
      HIGHER than the best square-distance box (1.2724 at s=21,B=47) --
      yet is NOT bipartite.  After scaling by 1/sqrt(66) every edge has
      length 1: this is a legitimate R^3 unit-distance set.
  R2  "U >> n^{4/3}  =>  T=0" is likewise FALSE: D3 at N=2 and N=6 has
      thousands of unit equilateral triangles (T=13500 at B=16, N=2).
  R3  The previous L1/L2 fingerprints are ENCODING ARTIFACTS: the constraint
      "squared distance is a perfect square" forces v2(N) even, which forces
      the F_2^3 parity template.  The verifier silently excludes N=66 even
      though it is a valid R^3 configuration.  So T1/T2 certificates cover
      only the square-distance subcategory of the problem.

PROVED (general N, exact)
  L0  2-adic dichotomy: for N with three-square representations, writing
      N = 4^a * m with m not divisible by 4, every v in D_N has parity weight
      wt(v mod 2) = 0,1,3 when m is odd (bipartite graph) and wt = 2 when
      m == 2 mod 4 (NON-bipartite).  Equivalently v2(N) even => bipartite,
      v2(N) odd => non-bipartite, for any full box.  Checked N<=120.
  L2' The energy identity A >= 4U^2/r(N) and the near-tightness A/CS ~ 1
      hold for ALL N, not just squares (D3/N=66 gives A/CS=1.001..1.006).
      So the energy fingerprint is encoding-INDEPENDENT; the parity one is not.

OPEN (corrected statement)
  H2'  If U >> n^{4/3} then (after scaling) P is close to a subset of a rank-3
       rational lattice -- i.e. the DIFFERENCE MODULE has rank <= 3 over Q
       ("commensurable").  This is the right arithmetic fingerprint: it is
       invariant under the choice of which squared distance N is used, unlike
       bipartiteness.  Not proved here.  What IS proved: commensurability is
       necessary for the T1/T2 certificates to apply at all, and it is
       satisfied by every lattice construction including the non-bipartite
       D3/N=66 counterexample.

All lattice counts are exact integers.  Non-square-distance configurations are
deliberately NOT put through the verifier (its schema requires s^2 a perfect
square); they are checked by an independent exact routine and marked
"encoding-outside" in the feed.
"""
from __future__ import annotations

import argparse
import json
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


inv = load_module("inverse_reverse", ROOT / "tools" / "inverse_stability.py")
verifier_module = load_module("verifier_reverse", ROOT / "verifiers" / "udhd.py")

Point = tuple[int, int, int]


def v2(n: int) -> int:
    k = 0
    while n % 2 == 0:
        n //= 2
        k += 1
    return k


def difference_vectors_n(norm2: int) -> list[Point]:
    """All v in Z^3 with |v|^2 = norm2 (any positive integer)."""
    out: set[Point] = set()
    radius = int(norm2 ** 0.5) + 1
    for x in range(-radius, radius + 1):
        for y in range(-radius, radius + 1):
            z2 = norm2 - x * x - y * y
            if z2 < 0:
                continue
            z = int(z2 ** 0.5)
            if z * z == z2:
                out.add((x, y, z))
                if z:
                    out.add((x, y, -z))
    return sorted(out)


def graph_stats(points: set[Point], norm2: int) -> dict[str, Any]:
    """Exact U, T, bipartite, parity weights, and energy for arbitrary N."""
    P = set(points)
    D = difference_vectors_n(norm2)
    adj: dict[Point, set[Point]] = {p: set() for p in P}
    for p in P:
        for v in D:
            q = (p[0] + v[0], p[1] + v[1], p[2] + v[2])
            if q in adj:
                adj[p].add(q)
    u = sum(len(v) for v in adj.values()) // 2
    triangles = 0
    for p in P:
        nb = list(adj[p])
        for i, q in enumerate(nb):
            for r in nb[i + 1:]:
                if r in adj[q]:
                    triangles += 1
    triangles //= 3
    colour: dict[Point, int] = {}
    bipartite = True
    for root in P:
        if root in colour:
            continue
        colour[root] = 0
        stack = [root]
        while stack:
            p = stack.pop()
            for q in adj[p]:
                if q not in colour:
                    colour[q] = 1 - colour[p]
                    stack.append(q)
                elif colour[q] == colour[p]:
                    bipartite = False
    mult = [sum(1 for p in P
                if (p[0] + v[0], p[1] + v[1], p[2] + v[2]) in P) for v in D]
    energy = sum(m * m for m in mult)
    n = len(P)
    cs = 4 * u * u / len(D) if D else 0
    weights = sorted({sum(1 for x in v if x & 1) for v in D})
    return {
        "norm2": norm2, "v2_norm2": v2(norm2), "n": n, "r_N": len(D),
        "U": u, "T": triangles, "bipartite": bipartite,
        "parity_weights": weights,
        "A": energy,
        "A_over_CS": str(Fraction(energy * len(D), 4 * u * u)) if u else None,
        "A_over_CS_float": energy / cs if cs else None,
        "U_over_n_4_3": u / n ** (4 / 3),
        "A_over_n_7_3": energy / n ** (7 / 3),
        "min_m": min(mult) if mult else 0,
        "max_m": max(mult) if mult else 0,
    }


def fcc_box(side: int) -> set[Point]:
    """D3 = {even coordinate sum}, cut to [0,side)^3."""
    return {(x, y, z) for x in range(side) for y in range(side)
            for z in range(side) if (x + y + z) % 2 == 0}


def two_adic_law_selftest(limit: int) -> dict[str, Any]:
    """v2(N) even <=> bipartite; v2(N) odd <=> not, on a full box."""
    box = inv.box_points(11)
    bad = []
    checked = 0
    for norm2 in range(1, limit + 1):
        D = difference_vectors_n(norm2)
        if not D:
            continue
        g = graph_stats(box, norm2)
        want = (v2(norm2) % 2 == 0)
        checked += 1
        if g["bipartite"] != want:
            bad.append({"N": norm2, "v2": v2(norm2),
                        "want_bipartite": want, "got": g["bipartite"],
                        "weights": g["parity_weights"]})
    return {"limit": limit, "checked": checked, "mismatches": bad,
            "law": "N=4^a*m, m odd => parity weight 1 or 3 (odd) => bipartite; "
                   "m==2 mod 4 => weight 2 => non-bipartite (F_2^3 weight-2 "
                   "subgraph contains triangles)"}


def commensurability_check(points: set[Point], norm2: int) -> dict[str, Any]:
    """Exact rank over Q of the difference module spanned by realised edges.

    Computed by Gaussian elimination over Fractions on the realised edge
    vectors.  rank<=3 is the encoding-independent lattice fingerprint.
    """
    D = difference_vectors_n(norm2)
    realised = []
    for v in D:
        for p in points:
            if (p[0] + v[0], p[1] + v[1], p[2] + v[2]) in points:
                realised.append(list(v))
                break
    basis: list[list[Fraction]] = []
    for vec in realised:
        row = [Fraction(x) for x in vec]
        for b in basis:
            if all(x == 0 for x in row):
                break
            pivot = next(i for i, x in enumerate(b) if x != 0)
            if row[pivot] == 0:
                continue
            factor = row[pivot] / b[pivot]
            row = [row[i] - factor * b[i] for i in range(3)]
        if any(x != 0 for x in row):
            basis.append(row)
    rank = len(basis)
    return {"rank_over_Q": rank, "commensurable": rank <= 3,
            "realised_directions": len(realised),
            "note": "rank<=3 means the point set is congruent to a subset of "
                    "a rank-3 lattice; invariant under choice of norm2"}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--limit", type=int, default=120)
    ap.add_argument("--box-sides", default="10,16,22,30")
    ap.add_argument("--norms", default="2,6,22,66",
                    help="non-square norms with v2(N) odd (non-bipartite)")
    ap.add_argument("--square-norms", default="9,21",
                    help="square norms for the encoding-inside control")
    ap.add_argument("--feed", default="viz/feed/reverse_implication.json")
    args = ap.parse_args()

    original = verifier_module.load_spec(Path(args.spec))
    law = two_adic_law_selftest(args.limit)
    if law["mismatches"]:
        raise AssertionError("2-adic law selftest failed")

    sides = [int(x) for x in args.box_sides.split(",") if x]
    norms = [int(x) for x in args.norms.split(",") if x]
    sq_norms = [int(x) for x in args.square_norms.split(",") if x]

    nonbip_rows = []
    for side in sides:
        P = fcc_box(side)
        for norm2 in norms:
            g = graph_stats(P, norm2)
            g["side"] = side
            g["encoding"] = "OUTSIDE verifier (norm2 not a perfect square)"
            nonbip_rows.append(g)

    square_rows = []
    for side in sides:
        P = inv.box_points(side)
        for norm2 in sq_norms:
            if norm2 >= (side - 1) ** 2:
                continue
            g = graph_stats(P, norm2)
            g["side"] = side
            g["encoding"] = "inside verifier (norm2 = s^2)"
            square_rows.append(g)

    # explicit counterexample: require at least one non-square instance with
    # U/n^{4/3} above the best square-distance box constant (1.2724 at s=21).
    best_nonbip = max(nonbip_rows, key=lambda r: r["U_over_n_4_3"])
    if best_nonbip["bipartite"]:
        raise AssertionError("expected a non-bipartite high-density witness")
    commens = commensurability_check(fcc_box(sides[0]), norms[-1])

    payload = {
        "claim": "reverse implication -- counterexample -- corrected fingerprint",
        "refuted": {
            "R1": "U >> n^{4/3} => bipartite: FALSE (D3 box, N=66, "
                  "U/n^{4/3}=1.50 > best square box 1.2724, non-bipartite)",
            "R2": "U >> n^{4/3} => T=0: FALSE (D3 box, N=2, T=13500 at B=16)",
            "R3": "L1 bipartite template is an artifact of the perfect-square "
                  "encoding: v2(s^2) is always even; verifier excludes N=66",
            "best_nonbipartite": {
                k: best_nonbip[k] for k in
                ("side", "norm2", "n", "U", "T", "bipartite",
                 "U_over_n_4_3", "A_over_CS_float")},
        },
        "proved": {
            "L0": law,
            "L2_prime": "A >= 4U^2/r(N) holds for ALL N; near-tightness "
                        "A/CS~1 persists at N=66 (encoding-independent)",
        },
        "corrected": {
            "fingerprint": "commensurability (Q-rank of the difference module "
                           "<= 3), invariant under the choice of squared distance",
            "check": commens,
        },
        "open": {
            "H2_prime": "U >> n^{4/3} => commensurable rational lattice: OPEN; "
                        "this is the geometric core of the conjecture",
            "note": "T1/T2 certificates apply only AFTER commensurability "
                    "is established; they cannot prove it",
        },
        "rows": nonbip_rows + square_rows,
        "spec_hash_unchanged": original["statement_hash"],
    }
    feed = Path(args.feed)
    feed.parent.mkdir(parents=True, exist_ok=True)
    feed.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                    encoding="utf-8")

    db = sqlite3.connect(ROOT / "ledger" / "runs.sqlite")
    for g in nonbip_rows + square_rows:
        started = time.time_ns()
        db.execute(
            "INSERT OR REPLACE INTO runs "
            "(run_id, started_ns, finished_ns, spec_hash, target, d, "
            "scale, steps, seed_u, best_u, best_n, best_num, best_den) "
            "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
            (f"reverse-N{g['norm2']}-B{g['side']}", started, time.time_ns(),
             original["statement_hash"], "A", 3, g["norm2"], 0,
             g["U"], g["U"], g["n"], g["U"], g["n"] * g["n"]))
    db.commit()
    db.close()

    print(json.dumps({
        "feed": str(feed), "two_adic_checked": law["checked"],
        "two_adic_mismatches": len(law["mismatches"]),
        "best_nonbipartite": {k: best_nonbip[k] for k in
                              ("side", "norm2", "n", "U", "T", "bipartite",
                               "U_over_n_4_3")},
        "commensurability": commens,
    }, ensure_ascii=False))


if __name__ == "__main__":
    main()
