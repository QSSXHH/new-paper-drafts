"""Replay exact row identities and shifted-grid digit factorization."""

from collections import Counter
from cmath import exp, pi
from fractions import Fraction
from itertools import product
from math import gcd, isclose, log

from v131_prime_fold_replay import mobius
from v135_triple_near_square import root_sum_remainder


def check_principal_rows():
    count = 0
    for modulus, s in product((8, 9, 16, 25, 30, 49, 81), range(1, 21)):
        for a in range(modulus):
            if gcd(a, modulus) != 1:
                continue
            valid = [k for k in range(s) if gcd(a + modulus * k, s) == 1]
            for u in range(s):
                if gcd(u, s) != 1:
                    continue
                original = Counter(u * k % s for k in valid)
                predicted = Counter()
                if gcd(s, modulus) == 1:
                    predicted[-a * u * pow(modulus, -1, s) % s] = mobius(s)
                assert root_sum_remainder(original, s) == root_sum_remainder(predicted, s), (
                    modulus, a, s, u
                )
                count += 1
    return count


def check_reduced_grid():
    count = 0
    p = 42
    for d in (2**15, 3**10, 5**7, 6**6, 10**5):
        centers = []
        for s in range(1, p + 1):
            if gcd(s, d) != 1:
                continue
            images = {u * pow(d, -1, s) % s for u in range(s) if gcd(u, s) == 1}
            assert images == {u for u in range(s) if gcd(u, s) == 1}
            centers.extend(Fraction(u, s) for u in images)
        centers.sort()
        assert len(centers) == len(set(centers))
        for left, right in zip(centers, centers[1:] + [centers[0] + 1]):
            assert right - left >= Fraction(1, p**2)
            count += 1
    return count


def digit_sum(n, q):
    total = 0
    while n:
        n, digit = divmod(n, q)
        total += digit
    return total


def normalized_transform(q, length, theta, t):
    size = q**length
    return sum(
        exp(2j * pi * float(theta * digit_sum(n, q) - t * n))
        for n in range(size)
    ) / size


def check_digit_grid():
    count = 0
    for q, r, s, theta, u in product(
        (2, 3, 5, 8), (1, 2), (1,), (Fraction(1, 11), Fraction(7, 23)),
        (Fraction(0), Fraction(1, 3), Fraction(7, 11))
    ):
        group = q**r
        tail = q**s
        for a, b in product(range(tail), range(group)):
            h = a + tail * b
            t = (h + u) / (group * tail)
            direct = normalized_transform(q, r + s, theta, t)
            separated = normalized_transform(q, r, theta, t) * normalized_transform(
                q, s, theta, (a + u) / tail
            )
            assert isclose(abs(direct - separated), 0, abs_tol=3e-12), (q, r, s, t)
            count += 1
        base_bound = 4 + 2 * log(q)
        one_digit = sum(
            abs(normalized_transform(q, 1, theta, (h + u) / q)) for h in range(q)
        )
        assert one_digit <= base_bound
    return count


def check_large_base_complement():
    count = 0
    for q in (3, 4, 5, 6, 10, 12):
        for h in range(2, 5):
            d = q**h
            r = d - 2
            values = []
            for a in range(d):
                b = (r - a) % d
                if gcd(a, d) == gcd(b, d) == 1:
                    assert b == d - 1 - ((a + 1) % d)
                    x, y = digit_sum(a, q), digit_sum(b, q)
                    assert x + y == (q - 1) * h - (digit_sum((a + 1) % d, q) - x)
                    values.append((x, y))
                    count += 1
            n = len(values)
            center = Fraction(sum(x for x, _ in values), n)
            assert center == Fraction(sum(y for _, y in values), n)
            variance = sum((x - center)**2 for x, _ in values) / n
            covariance = sum((x - center) * (y - center) for x, y in values) / n
            sum_variance = sum((x + y - 2 * center)**2 for x, y in values) / n
            assert covariance == sum_variance / 2 - variance
            assert sum_variance <= 8 * q**2
    return count


if __name__ == "__main__":
    assert Fraction(2, 3) < Fraction(18, 25) < Fraction(253, 347)
    print("Exact principal row identities:", check_principal_rows())
    print("Exact rational neighbor gaps:", check_reduced_grid())
    print("Shifted-grid factorizations (floating point):", check_digit_grid())
    print("Exact complement identities:", check_large_base_complement())
