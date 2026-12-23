"""Benchmark tables for irrprime-lab (deterministic, stdlib only).

Run: python3 -m benchmarks.bench
"""

from collections import Counter
from math import exp, factorial, log, pi

from irrprime.core import (
    bernoulli_exact, bound_shape, chebyshev_psi, chebyshev_theta,
    counting_I, euler_product_zeta2, heuristic_I, index_histogram,
    irregular_pairs_exact, irregular_pairs_mod, is_prime_mr,
    primes_upto, small_prime_factors, solve_bound_shape_log10,
)

LIMIT = 1000
B = bernoulli_exact(LIMIT)
PAIRS = irregular_pairs_exact(B, LIMIT)
PRIMES = primes_upto(LIMIT)


def table1_census():
    print("== 1. Census I(x) vs pi(x), heuristic, bound shape ==")
    print(f"{'x':>6} {'I(x)':>5} {'pi(x)':>6} {'I/pi':>6} "
          f"{'heur I':>8} {'shape':>7} {'I/shape':>8}")
    for x in (100, 200, 300, 400, 500, 700, 1000):
        i, pix = counting_I(PAIRS, x), len(primes_upto(x))
        print(f"{x:>6} {i:>5} {pix:>6} {i/pix:>6.3f} "
              f"{heuristic_I(x):>8.1f} {bound_shape(x):>7.3f} "
              f"{i/bound_shape(x):>8.1f}")
    print(f"heuristic proportion 1-exp(-1/2) = {1-exp(-0.5):.4f}")


def table2_index():
    print("\n== 2. Index of irregularity vs Poisson(1/2) ==")
    hist = index_histogram(PAIRS, LIMIT)
    n = len(PRIMES)
    print(f"{'i':>3} {'count':>6} {'share':>7} {'Poisson':>8} {'expect':>8}")
    for i in range(0, max(hist) + 1):
        pois = exp(-0.5) * 0.5 ** i / factorial(i)
        print(f"{i:>3} {hist.get(i,0):>6} {hist.get(i,0)/n:>7.3f} "
              f"{pois:>8.3f} {pois*n:>8.1f}")
    total_pairs = sum(len(v) for v in PAIRS.values())
    print(f"total pairs {total_pairs}, mean index "
          f"{total_pairs/n:.3f} (Poisson mean 0.5)")
    top = sorted(PAIRS.items(), key=lambda kv: -len(kv[1]))[:5]
    print("highest index:", [(p, v) for p, v in top if len(v) >= 3])


def table3_pairs_by_k():
    print("\n== 3. Double counting: pairs grouped by k ==")
    by_k = Counter()
    for p, ks in PAIRS.items():
        for k in ks:
            by_k[k] += 1
    multi = {k: c for k, c in sorted(by_k.items()) if c >= 2}
    print(f"distinct k used: {len(by_k)} of {LIMIT//2 - 1} even slots")
    print("k shared by >=2 primes:", multi)
    ks_used = sorted(by_k)
    print(f"smallest k in any pair: {ks_used[0]} "
          f"(p={[p for p,v in PAIRS.items() if ks_used[0] in v]}), "
          f"largest k: {ks_used[-1]}")
    by_p = sum(len(v) for v in PAIRS.values())
    recount = sum(1 for k in range(2, LIMIT - 2, 2)
                  for p in PRIMES
                  if p >= k + 3 and B[k].numerator % p == 0)
    print(f"sum_p i(p) = {by_p}, sum_k #{{p|num B_k}} = {recount}, "
          f"equal: {by_p == recount}")


def table4_numerators():
    print("\n== 4. Prime divisors of numerator(B_k), even k<=60 ==")
    print("p <= k+2 cannot form an irregular pair (needs k <= p-3);")
    print("cofactor status: 1 / prime (MR) / composite-unfactored")
    for k in range(2, 62, 2):
        num = abs(B[k].numerator)
        facs, cof = small_prime_factors(num)
        if cof == 1:
            status, shown = "1", facs
        elif is_prime_mr(cof):
            status, shown = "prime", facs + [cof]
        else:
            status, shown = f"composite {len(str(cof))} digits", facs
        pair_primes = [p for p in shown if p >= k + 3]
        print(f"k={k:>2} digits={len(str(num)):>2} factors={shown} "
              f"cofactor={status} pair-primes={pair_primes}")


def table5_crosscheck():
    print("\n== 5. Exact-Fraction vs mod-p series oracle ==")
    bad = [p for p in PRIMES if irregular_pairs_mod(p) != PAIRS.get(p, [])]
    print(f"primes <= {LIMIT} checked: {len(PRIMES)}, disagreements: {bad}")
    print(f"numerator(B_{LIMIT}) has "
          f"{len(str(abs(B[LIMIT].numerator)))} digits; "
          f"denominator(B_{LIMIT}) = {B[LIMIT].denominator}")


def table6_ingredients():
    print("\n== 6. Finite shadows of the proof ingredients ==")
    print(f"{'x':>7} {'theta(x)/x':>11} {'psi(x)/x':>9} "
          f"{'Euler prod s=2':>15} {'rel.err vs pi^2/6':>18}")
    for x in (10, 100, 1000, 10000):
        ep = float(euler_product_zeta2(x))
        print(f"{x:>7} {chebyshev_theta(x)/x:>11.4f} "
              f"{chebyshev_psi(x)/x:>9.4f} {ep:>15.6f} "
              f"{abs(ep - pi**2/6)/(pi**2/6):>18.2e}")


def table7_bound_reach():
    print("\n== 7. How large must x be for the bound shape alone? ==")
    print(f"{'shape=m':>8} {'log10(x) needed':>16} "
          f"{'heuristic I(x) there':>22}")
    for m in (1, 2, 3, 5, 10, 20, 50):
        l10 = solve_bound_shape_log10(m)
        # heuristic I at x=10^l10, in log10 to avoid overflow
        lnx = l10 * log(10)
        log10_heur = (log(1 - exp(-0.5)) + lnx - log(lnx)) / log(10)
        print(f"{m:>8} {l10:>16.1f} {'10^%.1f' % log10_heur:>22}")


def table8_gaps():
    print("\n== 8. Gaps and runs among primes <= 1000 ==")
    irr = sorted(PAIRS)
    gaps = [(irr[i + 1] - irr[i], irr[i], irr[i + 1])
            for i in range(len(irr) - 1)]
    print("largest gap between irregular primes:", max(gaps))
    print("first irregular prime:", irr[0],
          "| regular primes before it:",
          sum(1 for p in PRIMES if p < irr[0]))
    # longest run of consecutive regular primes (in prime order)
    best = cur = 0
    for p in PRIMES:
        cur = cur + 1 if p not in PAIRS else 0
        best = max(best, cur)
    print("longest run of regular primes (prime order):", best)
    # k/p ratio inside pairs: where in the slot range do hits land?
    ratios = [k / (p - 1) for p, ks in PAIRS.items() for k in ks]
    buckets = Counter(min(int(r * 5), 4) for r in ratios)
    print("pair k/(p-1) quintile buckets:",
          [buckets.get(i, 0) for i in range(5)],
          f"mean ratio {sum(ratios)/len(ratios):.3f}")


if __name__ == "__main__":
    table1_census()
    table2_index()
    table3_pairs_by_k()
    table4_numerators()
    table5_crosscheck()
    table6_ingredients()
    table7_bound_reach()
    table8_gaps()
