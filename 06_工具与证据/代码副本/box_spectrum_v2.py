"""Unbiased exact distance spectrum for cubic lattice boxes.

The box is P=[0,B)^3 ∩ Z^3, n=B^3.  For N>0 define

    U_B(N) = #{{p,q} subset P : |p-q|^2 = N}
    m_B(N) = # undirected integer direction vectors v with |v|^2=N and |v_i|<B.

Three independent exact algorithms are implemented:

  1. pair       : enumerate all unordered point pairs;
  2. translation: enumerate every undirected direction vector and its valid base points;
  3. orbit      : enumerate 0<=x<=y<=z<B once and multiply by the signed-permutation orbit weight.

For the orbit representative (x,y,z), let perm be the number of coordinate permutations and
signs=2^(number of nonzero coordinates).  The number of undirected vectors in the orbit is

    alpha = perm * signs / 2.

All three algorithms are compared for every N in 1..3(B-1)^2 for B=2..8.  Only after the
validation passes does the command line tool produce the large-scale spectrum.

Outputs (under ../evidence relative to this file):
    wp0_validation.json
    box_spectrum_v2.csv
    box_spectrum_summary.json

The CSV contains only nonzero spectra; missing N means U=m=0.  There is no N window.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable

import distance_spectrum_probe as legacy

ROOT = Path(__file__).resolve().parents[2]
EVIDENCE = ROOT / "evidence"
VALIDATION_PATH = EVIDENCE / "wp0_validation.json"
SPECTRUM_PATH = EVIDENCE / "box_spectrum_v2.csv"
SUMMARY_PATH = EVIDENCE / "box_spectrum_summary.json"

VALIDATION_B = tuple(range(2, 9))
DEFAULT_TREND_B = tuple(range(10, 101, 10))
DEFAULT_EXTENDED_B = tuple(range(110, 201, 10))
OLD_WINDOW = (0.12, 0.32)


def orbit_weight(v: tuple[int, int, int]) -> int:
    """Number of undirected integer vectors in the signed-permutation orbit of v."""
    counts = Counter(v)
    perm = math.factorial(3)
    for multiplicity in counts.values():
        perm //= math.factorial(multiplicity)
    signs = 2 ** sum(1 for coordinate in v if coordinate != 0)
    value = perm * signs
    assert value % 2 == 0
    return value // 2


# ---------------------------------------------------------------------------
# Algorithm 1: direct unordered point-pair enumeration
# ---------------------------------------------------------------------------
def pair_spectrum(B: int) -> dict[int, tuple[int, int]]:
    points = [(x, y, z) for x in range(B) for y in range(B) for z in range(B)]
    edges: dict[int, int] = defaultdict(int)
    orbit_sets: dict[int, set[tuple[int, int, int]]] = defaultdict(set)
    for index, (x1, y1, z1) in enumerate(points):
        for x2, y2, z2 in points[index + 1:]:
            dx, dy, dz = abs(x2 - x1), abs(y2 - y1), abs(z2 - z1)
            N = dx * dx + dy * dy + dz * dz
            edges[N] += 1
            orbit_sets[N].add(tuple(sorted((dx, dy, dz))))
    result = {}
    for N in set(edges) | set(orbit_sets):
        m = sum(orbit_weight(v) for v in orbit_sets.get(N, set()))
        result[N] = (edges.get(N, 0), m)
    return result


# ---------------------------------------------------------------------------
# Algorithm 2: enumerate undirected direction vectors and valid base points
# ---------------------------------------------------------------------------
def all_undirected_vectors(B: int) -> Iterable[tuple[int, int, int]]:
    """Each nonzero v with |v_i|<B appears once: first nonzero coordinate positive."""
    for x in range(-(B - 1), B):
        for y in range(-(B - 1), B):
            for z in range(-(B - 1), B):
                if x == 0 and y == 0 and z == 0:
                    continue
                first = x if x else (y if y else z)
                if first > 0:
                    yield (x, y, z)


def translation_spectrum(B: int) -> dict[int, tuple[int, int]]:
    edges: dict[int, int] = defaultdict(int)
    directions: dict[int, int] = defaultdict(int)
    for dx, dy, dz in all_undirected_vectors(B):
        N = dx * dx + dy * dy + dz * dz
        if max(abs(dx), abs(dy), abs(dz)) >= B:
            continue
        count = 1
        for delta in (dx, dy, dz):
            low = max(0, -delta)
            high = B - 1 - max(0, delta)
            count *= high - low + 1
            if count == 0:
                break
        if count:
            edges[N] += count
            directions[N] += 1
    result = {}
    for N in set(edges) | set(directions):
        result[N] = (edges.get(N, 0), directions.get(N, 0))
    return result


# ---------------------------------------------------------------------------
# Algorithm 3: one enumeration over sorted nonnegative orbit representatives
# ---------------------------------------------------------------------------
def orbit_spectrum(B: int) -> dict[int, tuple[int, int]]:
    edges: dict[int, int] = defaultdict(int)
    directions: dict[int, int] = defaultdict(int)
    for x in range(B):
        for y in range(x, B):
            for z in range(y, B):
                if x == 0 and y == 0 and z == 0:
                    continue
                N = x * x + y * y + z * z
                alpha = orbit_weight((x, y, z))
                placements = (B - x) * (B - y) * (B - z)
                edges[N] += alpha * placements
                directions[N] += alpha
    return {
        N: (edges.get(N, 0), directions.get(N, 0))
        for N in set(edges) | set(directions)
    }


# ---------------------------------------------------------------------------
# WP0 validation
# ---------------------------------------------------------------------------
def compare_spectra(B: int, algorithms: dict[str, dict[int, tuple[int, int]]]) -> dict:
    Nmax = 3 * (B - 1) ** 2
    n = B ** 3
    total_pairs = n * (n - 1) // 2
    reference = algorithms["pair"]
    mismatches = []
    totals = {}
    for name, spectrum in algorithms.items():
        local = []
        for N in range(1, Nmax + 1):
            expected = reference.get(N, (0, 0))
            actual = spectrum.get(N, (0, 0))
            if expected != actual:
                local.append({"N": N, "expected": list(expected), "actual": list(actual)})
        sum_u = sum(value[0] for value in spectrum.values())
        totals[name] = {
            "nonzero_N": len(spectrum),
            "sum_U": sum_u,
            "matches_pair_total": sum_u == total_pairs,
        }
        mismatches.append({"algorithm": name, "count": len(local), "examples": local[:10]})
    all_match = all(item["count"] == 0 for item in mismatches)
    conservation = all(item["matches_pair_total"] for item in totals.values())
    return {
        "B": B,
        "n": n,
        "Nmax": Nmax,
        "total_unordered_pairs": total_pairs,
        "all_algorithms_agree": all_match,
        "distance_spectrum_conservation": conservation,
        "mismatches": mismatches,
        "totals": totals,
    }


def validate_old_sources(orbit_cache: dict[int, dict[int, tuple[int, int]]]) -> dict:
    checks = []
    old_path = ROOT / "06_工具与证据" / "feed副本" / "distance_spectrum_probe.json"
    fill_path = ROOT / "06_工具与证据" / "feed副本" / "fill_factor_probe.json"
    if old_path.exists():
        payload = json.loads(old_path.read_text())
        for row in payload.get("rows", []):
            B, N = row["B"], row["N"]
            spectrum = orbit_cache.setdefault(B, orbit_spectrum(B))
            old_u, old_m = spectrum.get(N, (0, 0))
            checks.append({
                "source": "distance_spectrum_probe.json",
                "B": B,
                "N": N,
                "expected_U": row["U"],
                "expected_m": row["m"],
                "orbit_U": old_u,
                "orbit_m": old_m,
                "match": old_u == row["U"] and old_m == row["m"],
            })
    if fill_path.exists():
        payload = json.loads(fill_path.read_text())
        for case in payload.get("cases", []):
            B = case["box_side"]
            N = case["distance"] ** 2
            spectrum = orbit_cache.setdefault(B, orbit_spectrum(B))
            new_u, new_m = spectrum.get(N, (0, 0))
            checks.append({
                "source": "fill_factor_probe.json",
                "B": B,
                "N": N,
                "expected_U": case["U"],
                "expected_m": case["m_realised_undirected"],
                "orbit_U": new_u,
                "orbit_m": new_m,
                "match": new_u == case["U"] and new_m == case["m_realised_undirected"],
            })
    return {"checks": checks, "all_match": all(item["match"] for item in checks)}


def run_validation(include_old_sources: bool = True) -> dict:
    results = []
    for B in VALIDATION_B:
        algorithms = {
            "pair": pair_spectrum(B),
            "translation": translation_spectrum(B),
            "orbit": orbit_spectrum(B),
        }
        results.append(compare_spectra(B, algorithms))
    cache = {B: orbit_spectrum(B) for B in VALIDATION_B}
    old = validate_old_sources(cache) if include_old_sources else {"checks": [], "all_match": True}
    payload = {
        "status": "WP0_THREE_ALGORITHM_EXACT_VALIDATION",
        "algorithms": [
            "unordered point-pair enumeration",
            "undirected direction plus base-point translation enumeration",
            "sorted signed-permutation orbit closed form",
        ],
        "comparison_domain": f"B={VALIDATION_B[0]}..{VALIDATION_B[-1]}, N=1..3(B-1)^2",
        "all_local_checks_pass": all(
            item["all_algorithms_agree"] and item["distance_spectrum_conservation"]
            for item in results
        ),
        "old_source_checks": old,
        "all_checks_pass": all(
            item["all_algorithms_agree"] and item["distance_spectrum_conservation"]
            for item in results
        ) and old["all_match"],
        "cases": results,
    }
    return payload


# ---------------------------------------------------------------------------
# Full-spectrum scan
# ---------------------------------------------------------------------------
def best_entries(spectrum: dict[int, tuple[int, int]], B: int):
    n = B ** 3
    n43 = float(n) ** (4.0 / 3.0)
    rows = []
    for N, (U, m) in spectrum.items():
        if not U:
            continue
        rows.append({
            "N": N,
            "U": U,
            "m": m,
            "f": U / (n * m),
            "U_over_n_4_3": U / n43,
            "sqrtN_over_B": math.sqrt(N) / B,
            "N_over_B2": N / B ** 2,
            "is_perfect_square": math.isqrt(N) ** 2 == N,
        })
    global_best = max(rows, key=lambda row: row["U_over_n_4_3"])
    square_rows = [row for row in rows if row["is_perfect_square"]]
    best_square = max(square_rows, key=lambda row: row["U_over_n_4_3"]) if square_rows else None
    low, high = OLD_WINDOW
    window_rows = [row for row in rows if low <= row["N_over_B2"] < high]
    best_window = max(window_rows, key=lambda row: row["U_over_n_4_3"]) if window_rows else None
    return rows, global_best, best_square, best_window


def write_spectrum_rows(B_values: Iterable[int]) -> dict:
    EVIDENCE.mkdir(parents=True, exist_ok=True)
    summaries = []
    started = time.monotonic()
    with SPECTRUM_PATH.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "B", "n", "N", "U", "m", "f", "U_over_n_4_3",
            "sqrtN_over_B", "N_over_B2", "is_perfect_square",
            "inside_old_window",
        ])
        for B in B_values:
            t0 = time.monotonic()
            spectrum = orbit_spectrum(B)
            n = B ** 3
            rows, best, best_square, best_window = best_entries(spectrum, B)
            total_u = sum(U for U, _ in spectrum.values())
            expected_total = n * (n - 1) // 2
            for row in rows:
                writer.writerow([
                    B, n, row["N"], row["U"], row["m"],
                    f"{row['f']:.12g}", f"{row['U_over_n_4_3']:.12g}",
                    f"{row['sqrtN_over_B']:.12g}", f"{row['N_over_B2']:.12g}",
                    int(row["is_perfect_square"]),
                    int(OLD_WINDOW[0] <= row["N_over_B2"] < OLD_WINDOW[1]),
                ])
            loglog_n = math.log(math.log(n))
            legacy_u, legacy_m = legacy.u_of(B, best["N"])
            cross_check = {
                "global_best": {
                    "legacy_U": legacy_u,
                    "legacy_m": legacy_m,
                    "orbit_U": best["U"],
                    "orbit_m": best["m"],
                    "match": legacy_u == best["U"] and legacy_m == best["m"],
                }
            }
            if best_square is not None:
                lu, lm = legacy.u_of(B, best_square["N"])
                cross_check["best_perfect_square"] = {
                    "legacy_U": lu,
                    "legacy_m": lm,
                    "orbit_U": best_square["U"],
                    "orbit_m": best_square["m"],
                    "match": lu == best_square["U"] and lm == best_square["m"],
                }
            if best_window is not None:
                lu, lm = legacy.u_of(B, best_window["N"])
                cross_check["best_old_window"] = {
                    "legacy_U": lu,
                    "legacy_m": lm,
                    "orbit_U": best_window["U"],
                    "orbit_m": best_window["m"],
                    "match": lu == best_window["U"] and lm == best_window["m"],
                }
            cross_ok = all(item["match"] for item in cross_check.values())
            summaries.append({
                "B": B,
                "n": n,
                "Nmax": 3 * (B - 1) ** 2,
                "nonzero_N": len(rows),
                "sum_U": total_u,
                "conservation_ok": total_u == expected_total,
                "global_best": best,
                "best_perfect_square": best_square,
                "best_old_window": best_window,
                "old_window_finds_global": (
                    best_window is not None and best_window["N"] == best["N"]
                ),
                "legacy_cross_check": cross_check,
                "legacy_cross_check_ok": cross_ok,
                "global_ratio_over_loglog_n": best["U_over_n_4_3"] / loglog_n,
                "loglog_n": loglog_n,
                "elapsed_seconds": round(time.monotonic() - t0, 3),
            })
            print(
                f"B={B:3d} n={n:9d} global N={best['N']:6d} "
                f"ratio={best['U_over_n_4_3']:.4f} loglog={loglog_n:.4f} "
                f"ratio/loglog={summaries[-1]['global_ratio_over_loglog_n']:.4f} "
                f"window_global={summaries[-1]['old_window_finds_global']} "
                f"legacy_ok={cross_ok} "
                f"time={summaries[-1]['elapsed_seconds']}s"
            )
    payload = {
        "status": "EXACT_UNWINDOWED_FULL_SPECTRUM",
        "definition": "U_B(N)=#unordered pairs in [0,B)^3 with squared distance N; m_B(N)=#undirected representations with all |v_i|<B",
        "csv_note": "only nonzero spectra are listed; absent N means U=m=0; no N range filter was applied",
        "old_window": list(OLD_WINDOW),
        "total_elapsed_seconds": round(time.monotonic() - started, 3),
        "all_conservation_ok": all(row["conservation_ok"] for row in summaries),
        "all_legacy_cross_checks_ok": all(row["legacy_cross_check_ok"] for row in summaries),
        "old_window_found_global_for_all_B": all(row["old_window_finds_global"] for row in summaries),
        "rows": summaries,
    }
    SUMMARY_PATH.write_text(json.dumps(payload, ensure_ascii=False, indent=2))
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--validate-only", action="store_true")
    parser.add_argument("--no-default-scan", action="store_true")
    parser.add_argument("--scan", nargs="*", type=int, default=None)
    args = parser.parse_args()

    validation = run_validation()
    VALIDATION_PATH.write_text(json.dumps(validation, ensure_ascii=False, indent=2))
    print(
        "WP0 validation:",
        "PASS" if validation["all_checks_pass"] else "FAIL",
        f"({len(validation['cases'])} boxes,"
        f" {len(validation['old_source_checks']['checks'])} old-source checks)",
    )
    if not validation["all_checks_pass"]:
        raise SystemExit("WP0 validation failed; full scan not run")

    if args.validate_only:
        print("wrote", VALIDATION_PATH)
        return

    if args.scan is not None:
        scan_B = tuple(args.scan)
    elif args.no_default_scan:
        scan_B = ()
    else:
        scan_B = DEFAULT_TREND_B + DEFAULT_EXTENDED_B
    if scan_B:
        summary = write_spectrum_rows(scan_B)
        print("conservation:", summary["all_conservation_ok"])
        print("old window contained global optimum for all B:", summary["old_window_found_global_for_all_B"])
        print("wrote", SPECTRUM_PATH)
        print("wrote", SUMMARY_PATH)


if __name__ == "__main__":
    main()
