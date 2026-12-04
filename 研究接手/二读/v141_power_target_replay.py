"""Replay the low-word split, the finite CRT condition, and the covariance in paper 13."""

from fractions import Fraction
from itertools import product
from math import gcd


def digit_sum(n, q):
    total = 0
    while n:
        n, digit = divmod(n, q)
        total += digit
    return total


def covariance(pairs):
    size = len(pairs)
    assert size
    a = Fraction(sum(a for a, _ in pairs), size)
    b = Fraction(sum(b for _, b in pairs), size)
    ab = Fraction(sum(a * b for a, b in pairs), size)
    return ab - a * b


def check_carrier(q, h, j):
    d, e = q**h, q**j
    whole = d * e
    checks = 0
    for r, k in product(range(d), range(e)):
        low, high, combined = [], [], []
        for a in range(d):
            b = (r - a) % d
            if gcd(a, d) != 1 or gcd(b, d) != 1:
                continue
            carry = (a + b - r) // d
            low.append((digit_sum(a, q), digit_sum(b, q)))
            high.append([
                (digit_sum(u, q), digit_sum((k - carry - u) % e, q))
                for u in range(e)
            ])
            combined.extend((low[-1][0] + x, low[-1][1] + y) for x, y in high[-1])
        actual = [
            (digit_sum(n, q), digit_sum((r + d * k - n) % whole, q))
            for n in range(whole)
            if gcd(n, d) == gcd((r + d * k - n) % whole, d) == 1
        ]
        assert sorted(combined) == sorted(actual), (q, h, j, r, k)
        if actual:
            assert covariance(actual) == covariance(low) + sum(map(covariance, high)) / len(high)
        checks += 1
    return checks


def check_crt(q, h):
    d, m = q**h, q - 1
    checks = 0
    for r, b1, b2 in product(range(d), range(m), range(m)):
        if gcd(b1, m) != 1 or gcd(b2, m) != 1:
            continue
        target = next(r + d * t for t in range(m) if (r + d * t - b1 - b2) % m == 0)
        actual = {
            (a % d, ((target - a) % (d * m)) % d)
            for a in range(d * m)
            if a % m == b1 and gcd(a, d * m) == gcd(target - a, d * m) == 1
        }
        expected = {
            (a, (r - a) % d)
            for a in range(d)
            if gcd(a, d) == gcd(r - a, d) == 1
        }
        assert actual == expected, (q, h, r, b1, b2)
        checks += 1
    return checks


def check_binary_covariance():
    for h in range(2, 14):
        d = 2**h
        low = [(a.bit_count(), ((d - 2 - a) % d).bit_count()) for a in range(1, d, 2)]
        joint = covariance(low)
        assert joint == 1 - Fraction(1, 2**(h - 1)) - Fraction(h - 1, 4)
        sums = [(x + y, x + y) for x, y in low]
        assert covariance(sums) == 2 - Fraction(1, 2**(h - 2))
    print("Binary r=D-2: covariance and variance verified for h=2,...,13")


if __name__ == "__main__":
    parameters = ((2, 0, 3), (2, 3, 4), (3, 2, 2), (4, 2, 2), (5, 1, 2))
    print("Carrier identities:", sum(check_carrier(*p) for p in parameters))
    print("CRT split identities:", sum(check_crt(q, h) for q, h, _ in parameters))
    check_binary_covariance()

