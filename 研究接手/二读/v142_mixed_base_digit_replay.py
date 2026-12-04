"""Exact arithmetic checks for the mixed-base digit-statistics module."""

from fractions import Fraction
from math import gcd, isqrt


def factors(n):
    divisors = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            divisors[p] = divisors.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        divisors[n] = 1
    return divisors


def totient(n):
    result = n
    for p in factors(n):
        result -= result // p
    return result


def check_reciprocal_totient_lifts():
    cases = 0
    for q in (2, 3, 4, 6):
        for length in range(1, 4):
            period = q**length
            period_factors = factors(period)
            for r in range(1, 25):
                denominator_factors = factors(r)
                prime_to_period = 1
                for p, depth in denominator_factors.items():
                    if p not in period_factors:
                        prime_to_period *= p**depth
                predicted = Fraction(1, totient(prime_to_period))
                for p, word_depth in period_factors.items():
                    depth = denominator_factors.get(p, 0)
                    if depth > word_depth:
                        predicted *= Fraction(p**word_depth, totient(p**depth))
                    else:
                        predicted *= word_depth + 1
                for numerator in range(r):
                    if gcd(r, numerator) != 1:
                        continue
                    center = Fraction(numerator, r)
                    observed = Fraction(0)
                    for j in range(period):
                        shifted = center + Fraction(j, period)
                        observed += Fraction(1, totient(shifted.denominator))
                    assert observed == predicted
                    cases += 1
    return cases


def check_independence_and_close_frequencies():
    for first, second in ((2**5, 3**4), (4**2, 9**2)):
        for target in (0, 1, 102):
            pairs = {(u % first, (target - u) % second)
                     for u in range(first * second)}
            assert len(pairs) == first * second

    first, second = 2**40, 3**24
    h = pow(second, -1, first)
    j = (second * h - 1) // first
    left, right = Fraction(h, first), Fraction(j, second)
    assert left.denominator == first and right.denominator == second
    assert left - right == Fraction(1, first * second)
    assert 0 < left - right < Fraction(8, 2**50)


def digit_sum(n, q):
    result = 0
    while n:
        n, d = divmod(n, q)
        result += d
    return result


def check_prime_triple():
    scale = 2**16
    primes = (33469, 42577, 52981)
    assert sum(primes) == 129027
    for p, position, modulus in zip(primes, (8, 10, 12), (4, 12, 20)):
        assert all(p % d for d in range(2, isqrt(p) + 1))
        assert position * scale // 16 <= p < (position + 1) * scale // 16
        assert p % modulus == 1
    assert digit_sum(primes[0], 2) == 8
    assert digit_sum(primes[1], 3) == 11


if __name__ == "__main__":
    print(f"Reciprocal-totient lift sums: {check_reciprocal_totient_lifts()} cases.")
    check_independence_and_close_frequencies()
    print("Independent low-word pairs and full-word overlapping shifts verified.")
    check_prime_triple()
    print("129027 = 33469 + 42577 + 52981, with binary 8 and ternary 11.")
