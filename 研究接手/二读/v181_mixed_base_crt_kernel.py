"""Exact CRT/reciprocity replay and coherent blocks on physical intervals."""

from cmath import exp, pi
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt
from random import Random


def ephase(value):
    return exp(2j * pi * float(value % 1))


def is_prime(value):
    return value > 1 and all(value % d for d in range(2, isqrt(value) + 1))


def true_row(a, ap, r, e, ep, target, beta, guard, start, width):
    D = r * ep
    v = ((target * pow(ap, -1, D) - beta) * pow(guard, -1, D)) % D
    A0 = a * guard * ep
    numerator = target - a * (beta + guard * v)
    assert numerator % r == 0
    kappa = numerator // r
    je = kappa * pow(A0, -1, e) % e
    expected = -Fraction(kappa * pow(e, -1, A0), A0) + Fraction(kappa, A0 * e)
    assert (Fraction(je, e) - expected).denominator == 1
    L = D * e
    offset = v + D * je
    lo = (start - offset + L - 1) // L
    hi = (start + width - 1 - offset) // L
    points = [offset + L * n for n in range(lo, hi + 1)]
    for y in points:
        b = beta + guard * y
        assert start <= y < start + width and gcd(b, guard) == 1
        assert 0 < ap * b < target
        assert (a * b - target) % (r * e) == (ap * b - target) % D == 0
    return v, D, points


def rotated_row(freqs, center, points, norm):
    return [sum(ephase(freq * (y - center)) for y in points) / norm for freq in freqs]


def coherent_blocks():
    a, ap, r, beta, guard = 1063, 1097, 17, 1, 6
    assert is_prime(a) and is_prime(ap) and ap - a == 2 * r
    target = 6 * (2**49)
    start, B = 20_000_000_000, 6_000_000_000
    size = 2**39 * 3**5
    omega = Fraction(5, 137)
    center = start + B // 2
    central = round(-size * omega)
    stride = size // (40 * B)
    common_indices = [central + k * stride for k in range(-3, 4)]
    common_freqs = [omega + Fraction(k, size) for k in common_indices]
    common_gram_min = 10.0
    alias_gram_min = 10.0
    rows = points_checked = 0
    for ep in (41 * 43, 47 * 53):
        primes = [p for p in range(37, 66) if is_prime(p) and gcd(p, ep) == 1]
        for e, e2 in combinations(primes, 2):
            e *= e2
            if not (1800 <= e < 4100 and gcd(e, target * r * ep * a * ap) == 1):
                continue
            v, D, points = true_row(a, ap, r, e, ep, target, beta, guard, start, B)
            norm = Fraction(B, e * D)
            common_values = rotated_row(common_freqs, center, points, norm)
            common_gram_min = min(common_gram_min, *[
                (z * w.conjugate()).real
                for i, z in enumerate(common_values)
                for j, w in enumerate(common_values) if i != j
            ])
            alias_center = round(-D * size * omega)
            alias_stride = size * D // (40 * B)
            alias_indices = [(alias_center + j * alias_stride) * pow(D, -1, size) % size
                             for j in range(-3, 4)]
            alias_freqs = [D * (omega + Fraction(k, size)) for k in alias_indices]
            assert len(set(alias_indices)) == len(alias_indices)
            j_points = [(y - v) // D for y in points]
            alias_values = rotated_row(alias_freqs, (center - v) // D, j_points, norm)
            alias_gram_min = min(alias_gram_min, *[
                (z * w.conjugate()).real
                for i, z in enumerate(alias_values)
                for j, w in enumerate(alias_values) if i != j
            ])
            rows += 1
            points_checked += len(points)
    assert rows >= 10 and min(common_gram_min, alias_gram_min) > 0.85
    return target, rows, points_checked, common_gram_min, alias_gram_min


def upper_linearization():
    rng = Random(181)
    count = 0
    for q, other in ((2, 3), (3, 2), (6, 5)):
        P0 = P1 = q**2
        C = q * other
        for _ in range(100):
            a0 = rng.randrange(q * P0)
            d = rng.randrange(-500, 500)
            c = rng.randrange(-5000, 5000)
            y0 = rng.randrange(P0)
            u, v = [rng.randrange(P1) for _ in range(2)]
            h = rng.randrange(1, 900)
            eps = rng.choice((-1, 1))
            a = a0 + q * P0 * u
            y = y0 + P0 * v
            for dm, dh in product((0, d), (0, h)):
                raw = (c + eps * (a + dm) * (1 + C * (y + dh))) // q
                low = (c + eps * (a0 + dm) * (1 + C * (y0 + dh))) // q
                lifted = low // P0 + eps * (a0 + dm) * (C // q) * v + eps * (1 + C * (y0 + dh)) * u
                assert (raw // P0 - lifted) % P1 == 0
                count += 1
    return count


if __name__ == "__main__":
    print("Target, true rows, physical points, Gram minima:", *coherent_blocks())
    print("Exact high-half vertices:", upper_linearization())
