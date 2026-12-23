"""Benchmark tables for coinrace-lab (standard library only).

Run: python3 -m benchmarks.bench
"""

import math
import time
from fractions import Fraction
from itertools import product

from coinrace.core import (
    expected_wait, find_cycles, margin_matrix, moments, profile,
    profiles_of_length, race_exact, race_float, race_margin_integral,
)


def table1_profile_census():
    print("== 1. Profile census by word length ==")
    print(f"{'n':>3} {'words':>7} {'profiles':>9} {'max class':>10} "
          f"{'profiles ones=n/2':>18}")
    for n in range(2, 15):
        profs = profiles_of_length(n)
        half = len(profiles_of_length(n, ones=n // 2)) if n % 2 == 0 else 0
        print(f"{n:>3} {2 ** n:>7} {len(profs):>9} "
              f"{max(c for _, c in profs.values()):>10} {half:>18}")


def table2_moments():
    print("\n== 2. Mean / variance extremes, n=8 ==")
    profs = profiles_of_length(8)
    for p in (Fraction(1, 2), Fraction(1, 3)):
        rows = []
        for prof, (rep, _) in profs.items():
            mean, second = moments(rep, p)
            var = second - mean * mean
            rows.append((mean, var / (mean * mean), rep))
        rows.sort()
        print(f"p={p}: mean {float(rows[0][0]):.1f}..{float(rows[-1][0]):.1f}, "
              f"var/mean^2 {float(min(r[1] for r in rows)):.3f}.."
              f"{float(max(r[1] for r in rows)):.3f}")
        print(f"   smallest mean {''.join(map(str, rows[0][2]))} "
              f"{float(rows[0][0]):.1f}; largest {''.join(map(str, rows[-1][2]))} "
              f"{float(rows[-1][0]):.1f}")


def census(n, p, nlog=2500):
    profs = profiles_of_length(n)
    keys = list(profs.keys())
    reps = [profs[k][0] for k in keys]
    D = margin_matrix(keys, p, nlog=nlog)
    m = len(keys)
    beat = [[D[i][j] > 1e-11 for j in range(m)] for i in range(m)]
    cycles = find_cycles(beat, 3)
    means = [float(expected_wait(w, Fraction(p).limit_denominator(1000)))
             for w in reps]
    dev = sum(1 for i in range(m) for j in range(i + 1, m)
              if (means[i] - means[j]) * D[i][j] > 1e-11)
    return m, len(cycles), dev


def table3_equal_length_census():
    print("\n== 3. Equal-length census: 3-cycles and mean-order deviations ==")
    print(f"{'n':>3} {'profiles':>9} {'p':>5} {'3-cycles':>9} {'mean-dev pairs':>15}")
    for n in range(6, 13):
        for p in (0.5, 0.3, 0.2):
            if n == 12 and p != 0.2:
                continue
            m, cyc, dev = census(n, p)
            print(f"{n:>3} {m:>9} {p:>5} {cyc:>9} {dev:>15}")


def table4_mixed_lengths():
    print("\n== 4. Mixed lengths 2..8 census ==")
    profs = {}
    for n in range(2, 9):
        for w in product((0, 1), repeat=n):
            profs.setdefault(profile(w), w)
    keys = list(profs.keys())
    reps = [profs[k] for k in keys]
    print(f"profiles: {len(keys)}")
    for p in (0.5, 0.4, 0.3, 0.2, 0.1):
        D = margin_matrix(keys, p, nlog=2500)
        m = len(keys)
        beat = [[D[i][j] > 1e-11 for j in range(m)] for i in range(m)]
        cycles = find_cycles(beat, 3)
        means = [float(expected_wait(w, Fraction(p).limit_denominator(1000)))
                 for w in reps]
        dev = sum(1 for i in range(m) for j in range(i + 1, m)
                  if (means[i] - means[j]) * D[i][j] > 1e-11)
        print(f"p={p}: 3-cycles={len(cycles)} mean-dev pairs={dev}")


def table5_bias_flips():
    print("\n== 5. Same-ones bias flips, n=6 (margin D vs p) ==")
    profs = profiles_of_length(6)
    keys = list(profs.keys())
    reps = [profs[k][0] for k in keys]
    grid = [0.05 + 0.05 * t for t in range(19)]
    matrices = [margin_matrix(keys, p, nlog=3000) for p in grid]
    flips = []
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            if sum(reps[i]) != sum(reps[j]):
                continue
            signs = [1 if matrices[t][i][j] > 1e-9 else
                     -1 if matrices[t][i][j] < -1e-9 else 0
                     for t in range(len(grid))]
            if 1 in signs and -1 in signs:
                flips.append((i, j))
    print(f"same-ones flip pairs: {len(flips)}")
    for i, j in flips:
        ds = [race_margin_integral(reps[i], reps[j], p, nlog=8000)
              for p in (0.1, 0.3, 0.5, 0.7, 0.9)]
        print(f"  {''.join(map(str, reps[i]))} vs {''.join(map(str, reps[j]))}: "
              + " ".join(f"{d:+.5f}" for d in ds))


def table6_mean_deviation_example():
    print("\n== 6. Larger mean can still win (n=10, p=0.2) ==")
    for u, v in [("0000000000", "0000000010"),
                 ("0000000000", "0000000100")]:
        mu = float(expected_wait(u, Fraction(1, 5)))
        mv = float(expected_wait(v, Fraction(1, 5)))
        d = race_margin_integral(u, v, 0.2, nlog=20000)
        print(f"  {u} mean={mu:.3f} vs {v} mean={mv:.3f}: D={d:+.6f}")


def table7_numerical_trap():
    print("\n== 7. Numerical trap: huge means break the float linear solve ==")
    tri = ["0000001111111111", "0110000111111011", "0001111111110001"]
    p = 0.1
    for i in range(3):
        u, v = tri[i], tri[(i + 1) % 3]
        (win, lose, tie), residual = race_float(u, v, p)
        d_int = race_margin_integral(u, v, p, nlog=40000)
        mean = float(expected_wait(u, Fraction(1, 10)))
        print(f"  edge {i}: mean={mean:.4g} solve D={win - lose:+.4g} "
              f"(residual {residual:.2g}) integral D={d_int:+.4g}")
    print("  (residuals look perfect, yet solve D is off by more than the")
    print("   true margin on edge 2: the condition number grows with mean,")
    print("   and an earlier numpy solve of this triple flipped two signs")


def table8_closest_to_cycle():
    print("\n== 8. Closest to a 3-cycle at n=16, ones=8, bias scan ==")
    profs = profiles_of_length(16, ones=8)
    keys = list(profs.keys())
    reps = [profs[k][0] for k in keys]
    m = len(keys)
    best = (-1e9, None, None)
    for step in range(13):
        p = math.exp(math.log(0.15) + (math.log(0.45) - math.log(0.15))
                     * step / 12)
        D = margin_matrix(keys, p, nlog=2500)
        means = [float(expected_wait(w, Fraction(p).limit_denominator(10 ** 6)))
                 for w in reps]
        Dn = [[D[i][j] * means[i] for j in range(m)] for i in range(m)]
        for i in range(m):
            for j in range(m):
                if i == j:
                    continue
                for k in range(m):
                    if k in (i, j):
                        continue
                    val = min(Dn[i][j], Dn[j][k], Dn[k][i])
                    if val > best[0]:
                        best = (val, p, (i, j, k))
    val, p, (i, j, k) = best
    print(f"profiles={m}; best normalized min margin D*mean = {val:.4f} "
          f"at p={p:.4f} (negative: no cycle on this grid)")
    for x in (i, j, k):
        print(f"  {keys[x]} {''.join(map(str, reps[x]))}")


def main():
    start = time.time()
    table1_profile_census()
    table2_moments()
    table3_equal_length_census()
    table4_mixed_lengths()
    table5_bias_flips()
    table6_mean_deviation_example()
    table7_numerical_trap()
    table8_closest_to_cycle()
    print(f"\ntotal {time.time() - start:.1f}s")


if __name__ == "__main__":
    main()
