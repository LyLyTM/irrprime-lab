"""Exact irregular-prime laboratory.

Motivated by Li Lai, "An elementary lower bound for the counting
function of irregular primes" (arXiv:2612.34807, submitted
2026-12-21), whose abstract states I(x) >= (1-o(1)) log x *
logloglog x / (loglog x)^2 via Kummer's criterion, the Euler product
for zeta, Euler's formula for even zeta values, von Staudt-Clausen,
Chebyshev estimates and double counting.  Only the abstract was read,
so this is an explicit finite reconstruction of those ingredients,
not a reproduction of the proof:

* Bernoulli numbers as exact Fractions (binomial recurrence);
* irregular pairs (p, k), 2 <= k <= p-3 even, p | numerator(B_k)
  (Kummer), cross-checked by an independent mod-p power-series
  inversion of x/(e^x - 1);
* von Staudt-Clausen denominators, Kummer congruences;
* the double-counting identity sum_p i(p) = sum_k #{p : p | num B_k};
* finite shadows of the proof ingredients: Chebyshev theta/psi,
  the Euler product at s=2, exact rational zeta(2n)/pi^(2n);
* the numerical shape of the lower bound vs the Poisson(1/2)
  heuristic 1 - exp(-1/2) for the irregular proportion.

Standard library only.  Floats appear only where the quantity is
inherently transcendental (logs, pi, the bound shape); every
irregularity verdict is exact integer arithmetic.
"""

from fractions import Fraction
from math import comb, exp, factorial, log, pi

# ---------------------------------------------------------------- primes

def primes_upto(n):
    """Sieve of Eratosthenes: all primes <= n."""
    if n < 2:
        return []
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:n + 1:step] = b"\x00" * ((n - start) // step + 1)
    return [i for i in range(2, n + 1) if sieve[i]]


def is_prime_mr(n):
    """Miller-Rabin with the first 12 prime bases.

    Deterministic for n < 318,665,857,834,031,151,167,461 (known
    bound); above that it is a strong probable-prime test, and the
    lab labels it as such wherever it matters.
    """
    if n < 2:
        return False
    small = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    for q in small:
        if n % q == 0:
            return n == q
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in small:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

# ------------------------------------------------------------- Bernoulli

def bernoulli_exact(n):
    """[B_0, ..., B_n] as exact Fractions via sum_j C(m+1, j) B_j = 0."""
    B = [Fraction(0)] * (n + 1)
    B[0] = Fraction(1)
    for m in range(1, n + 1):
        s = sum(comb(m + 1, j) * B[j] for j in range(m))
        B[m] = -s / (m + 1)
    return B


def bernoulli_mod_p(p):
    """[B_0, ..., B_{p-2}] modulo prime p, by inverting the series
    (e^x - 1)/x = sum_j x^j/(j+1)! over F_p.  Independent of the
    exact-Fraction path; used as a cross-check oracle.  Note B_1
    comes out as -1/2 mod p, matching the exact convention."""
    fact = [1] * p
    for i in range(1, p):
        fact[i] = fact[i - 1] * i % p
    a = [pow(fact[j + 1], p - 2, p) for j in range(p - 1)]
    b = [0] * (p - 1)
    b[0] = 1
    for m in range(1, p - 1):
        b[m] = -sum(a[j] * b[m - j] for j in range(1, m + 1)) % p
    return b


def von_staudt_clausen_denominator(k):
    """Denominator of B_k for even k >= 2: product of primes q with
    (q-1) | k (von Staudt-Clausen)."""
    if k < 2 or k % 2:
        raise ValueError("even k >= 2 required")
    den = 1
    for q in primes_upto(k + 1):
        if k % (q - 1) == 0:
            den *= q
    return den

# ------------------------------------------------------- irregular pairs

def irregular_pairs_exact(B, limit):
    """{p: [k, ...]} for primes p <= limit, from exact Bernoulli
    numbers B (needs len(B) > limit).  Kummer: p irregular iff
    p | numerator(B_k) for some even 2 <= k <= p-3."""
    out = {}
    for p in primes_upto(limit):
        ks = [k for k in range(2, p - 2, 2) if B[k].numerator % p == 0]
        if ks:
            out[p] = ks
    return out


def irregular_pairs_mod(p):
    """Irregular indices k for a single prime p via B_k mod p == 0.
    Valid because p does not divide the denominator of B_k when
    k <= p-3 (von Staudt-Clausen: p in denominator iff (p-1) | k)."""
    b = bernoulli_mod_p(p)
    return [k for k in range(2, p - 2, 2) if b[k] == 0]


def counting_I(pairs, x):
    """I(x): irregular primes <= x, from a pairs dict."""
    return sum(1 for p in pairs if p <= x)


def index_histogram(pairs, limit):
    """{index_of_irregularity: count} over ALL primes <= limit,
    regular primes included under index 0."""
    hist = {}
    for p in primes_upto(limit):
        i = len(pairs.get(p, ()))
        hist[i] = hist.get(i, 0) + 1
    return dict(sorted(hist.items()))

# ------------------------------------------------- numerator factorising

def small_prime_factors(n, bound=100000):
    """(factors_with_multiplicity, cofactor) by trial division with
    primes <= bound.  The cofactor is 1, prime (Miller-Rabin), or a
    composite whose factors all exceed bound; callers must check."""
    n = abs(n)
    facs = []
    for p in primes_upto(bound):
        if p * p > n:
            break
        while n % p == 0:
            facs.append(p)
            n //= p
    return facs, n

# ------------------------------------------- finite proof-ingredient toys

def chebyshev_theta(x):
    return sum(log(p) for p in primes_upto(x))


def chebyshev_psi(x):
    total = 0.0
    for p in primes_upto(x):
        q = p
        while q <= x:
            total += log(p)
            if q > x // p:
                break
            q *= p
    return total


def euler_product_zeta2(x):
    """prod_{p<=x} (1 - p^-2)^-1 as an exact Fraction; tends to
    zeta(2) = pi^2/6."""
    prod = Fraction(1)
    for p in primes_upto(x):
        prod *= Fraction(p * p, p * p - 1)
    return prod


def zeta_even_coefficient(n):
    """Exact Fraction c with zeta(2n) = c * pi^(2n), from Euler's
    formula zeta(2n) = (-1)^(n+1) (2pi)^(2n) B_{2n} / (2 (2n)!)."""
    B = bernoulli_exact(2 * n)
    return ((-1) ** (n + 1)) * Fraction(2 ** (2 * n - 1), factorial(2 * n)) * B[2 * n]

# ------------------------------------------------------------ bound shape

def bound_shape(x):
    """log x * logloglog x / (loglog x)^2 (natural logs), the shape
    in the abstract's lower bound, without the (1-o(1)) factor."""
    lx = log(x)
    return lx * log(log(lx)) / (log(lx) ** 2)


def solve_bound_shape(m, lo=20.0, hi=1e300):
    """Smallest x (float, may overflow to inf for large m) with
    bound_shape(x) >= m, by bisection on log x.  Returns log10(x)
    instead when x would overflow: see solve_bound_shape_log10."""
    a, b = log(lo), log(hi)
    for _ in range(200):
        mid = (a + b) / 2
        # bound_shape(exp(t)) written in t to avoid overflow
        val = mid * log(log(mid)) / (log(mid) ** 2)
        if val < m:
            a = mid
        else:
            b = mid
    return exp(b)


def solve_bound_shape_log10(m):
    """log10 of the x where bound_shape(x) = m (bisection on t=ln x,
    so arbitrarily large m are representable)."""
    a, b = log(20.0), 1e7
    for _ in range(300):
        mid = (a + b) / 2
        val = mid * log(log(mid)) / (log(mid) ** 2)
        if val < m:
            a = mid
        else:
            b = mid
    return b / log(10)


def heuristic_I(x):
    """Poisson heuristic: each of the (p-3)/2 even slots hits with
    probability ~1/p, so i(p) ~ Poisson(1/2) and a prime is
    irregular with probability ~1 - exp(-1/2).  Returns that times
    x / log x (prime number theorem density)."""
    return (1 - exp(-0.5)) * x / log(x)
