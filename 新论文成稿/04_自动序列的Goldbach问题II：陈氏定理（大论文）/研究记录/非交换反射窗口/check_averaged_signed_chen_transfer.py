"""Replay the four Rosser convolutions and the exceptional-divisor correction."""

from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt


def prime_list(limit):
    sieve = [True] * (limit + 1)
    sieve[0:2] = [False, False]
    for n in range(2, isqrt(limit) + 1):
        if sieve[n]:
            for m in range(n * n, limit + 1, n):
                sieve[m] = False
    return [n for n in range(2, limit + 1) if sieve[n]]


def rosser_polynomial(level, cutoff, excluded, primes, upper):
    allowed = [p for p in reversed(primes) if p < cutoff and gcd(p, excluded) == 1]
    weights = {1: 1}
    for count in range(1, len(allowed) + 1):
        for ps in combinations(allowed, count):
            if ps[0] ** 2 >= level:
                continue
            prefix = 1
            for i, p in enumerate(ps, 1):
                if i % 2 == upper and prefix * p**3 > level:
                    break
                prefix *= p
            else:
                if prefix <= level:
                    weights[prefix] = (-1) ** count
    return weights


def divisor_polynomial(weights, limit):
    result = [0] * (limit + 1)
    for d, coefficient in weights.items():
        for m in range(d, limit + 1, d):
            result[m] += coefficient
    return result


def weights_for_target(target, modulus, primes, limit):
    # Fixed parameters across the entire toy block. The proof uses the
    # same identities with growing dyadic parameters.
    z, y, w, da, db = 11, 23, 19, 1700, 1100
    excluded = 2 * modulus * target
    lower = rosser_polynomial(da, z, excluded, primes, False)
    upper = rosser_polynomial(db, w, excluded, primes, True)
    half = {}
    for r in primes:
        if z <= r < y and gcd(r, excluded) == 1:
            for d, value in rosser_polynomial(da // r, z, excluded, primes, True).items():
                half[r * d] = half.get(r * d, 0) + value
    for u, vector in ((z, lower), (w, upper)):
        assert all(d <= max(da, db) and gcd(d, excluded) == 1 for d in vector)
        assert u == z or u == w
    return [divisor_polynomial(v, limit) for v in (lower, half, upper)]


def ordered_products(primes, limit):
    z, y = 11, 23
    first, second = set(), set()
    for pot, p in enumerate(primes):
        if p < z:
            continue
        if p**3 >= limit:
            break
        for qix in range(pot, len(primes)):
            q = primes[qix]
            if p * q * q >= limit:
                break
            if q < y:
                continue
            for r in primes[qix:]:
                product = p * q * r
                if product >= limit:
                    break
                (first if p < y else second).add(product)
    return first, second


def ternary_sum(n):
    total = 0
    while n:
        n, digit = divmod(n, 3)
        total += digit
    return total


def convolution(f, g, target):
    return sum(f[n] * g[target - n] for n in range(1, target))


def main():
    limit = 22000
    modulus = 30
    primes = prime_list(limit)
    prime_set = set(primes)
    sets = ordered_products(primes, limit)
    frozen = weights_for_target(1, modulus, primes, limit)
    a = [gcd(n, modulus) == 1 and n.bit_count() % 2 == 0 for n in range(limit + 1)]
    b = [gcd(n, modulus) == 1 and ternary_sum(n) % 5 == 2 for n in range(limit + 1)]

    f1 = [a[n] and n in prime_set for n in range(limit + 1)]
    g1 = [b[n] * frozen[0][n] for n in range(limit + 1)]
    g2 = [b[n] * frozen[1][n] for n in range(limit + 1)]
    f2 = [a[n] * frozen[2][n] for n in range(limit + 1)]
    products = [[b[n] and n in prod for n in range(limit + 1)] for prod in sets]

    # Deliberately vary the small and large primes of N. Cut each genuine
    # product at m<N; zero padding of the other leg gives that same cut.
    targets = [2 * n for n in range(8601, 10890, 37)] + [19448, 20712, 21996]
    tests = 0
    genuine_exceptions = [0, 0, 0]
    for N in targets:
        actual = weights_for_target(N, modulus, primes, limit)
        full = [0, 0, 0, 0]
        base = [0, 0, 0, 0]
        correction = [0, 0, 0, 0]
        for p in primes:
            if p >= N:
                break
            n = N - p
            if a[p] and b[n]:
                for j in (0, 1):
                    full[j] += actual[j][n]
                    base[j] += frozen[j][n]
                    if gcd(n, N) == 1:
                        assert actual[j][n] == frozen[j][n]
                        tests += 1
                    else:
                        correction[j] += actual[j][n] - frozen[j][n]
                        genuine_exceptions[0] += 1
        for j, rset in enumerate(sets, 2):
            for m in rset:
                if m >= N or not (b[m] and a[N - m]):
                    continue
                n = N - m
                full[j] += actual[2][n]
                base[j] += frozen[2][n]
                if gcd(m, N) == 1:
                    assert actual[2][n] == frozen[2][n]
                    tests += 1
                else:
                    correction[j] += actual[2][n] - frozen[2][n]
                    genuine_exceptions[j - 1] += 1
        assert base == [convolution(f1, g1, N), convolution(f1, g2, N),
                        convolution(f2, products[0], N), convolution(f2, products[1], N)]
        weights = (Fraction(1), Fraction(-1, 2), Fraction(-1, 2), Fraction(-1))
        assert sum(w * (h - k) for w, h, k in zip(weights, full, base)) == sum(
            w * d for w, d in zip(weights, correction)
        )
    print(f"{len(targets)} targets; {tests} unit terms; exceptional hits {genuine_exceptions}")
    print(f"Genuine switch sets: {len(sets[0])}, {len(sets[1])}")
    print("All four physical convolutions and their signed corrections agree exactly.")


if __name__ == "__main__":
    main()
