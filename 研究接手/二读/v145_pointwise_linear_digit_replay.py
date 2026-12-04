"""Exact finite checks for dilation, convolution, and local factors."""

from itertools import product
from math import isqrt

from v144_full_word_mixed_base_replay import add, conjugate, multiply

ZERO = (0, 0)
ONE = (1, 0)


def convolve(left, right):
    out = {}
    for n, left_value in left.items():
        for k, right_value in right.items():
            out[n + k] = add(out.get(n + k, ZERO), multiply(left_value, right_value))
    return out


def dilate(values, coefficient):
    return {coefficient * index: value for index, value in values.items()}


def correlation(values, shifts):
    result = ZERO
    for first in values:
        term = ONE
        for track, offset in enumerate(shifts):
            value = values.get(first + offset, ZERO)
            term = multiply(term, conjugate(value) if track % 2 else value)
        result = add(result, term)
    return result


def check_dilated_correlations():
    left = {1: (2, -1), 2: (-1, 1), 3: (0, 2), 4: (1, 0)}
    right = {3: (1, -1), 5: (1, 0), 7: (-2, -1), 8: (0, 1)}
    results = []
    for a, b in ((1, 1), (2, -3), (-2, 4), (6, -3)):
        f, g = dilate(left, a), dilate(right, b)
        f_offsets = {n - k for n in f for k in f}
        g_offsets = {n - k for n in g for k in g}
        for moment in (2, 4, 6):
            direct = sum(
                (real**2 + imaginary**2) ** (moment // 2)
                for real, imaginary in convolve(f, g).values()
            )
            total = ZERO
            for shifts in product(sorted(f_offsets & g_offsets), repeat=moment - 1):
                h = (0,) + shifts
                opposite = tuple(-value for value in h)
                f_corr, g_corr = correlation(f, h), correlation(g, opposite)
                assert f_corr == correlation(left, tuple(value // a for value in h))
                assert g_corr == correlation(right, tuple(value // b for value in opposite))
                total = add(total, multiply(f_corr, g_corr))
            assert total == (direct, 0)
            results.append((a, b, moment, direct))
        for a_offset in range(-5, 6):
            if a_offset % a:
                assert correlation(f, (0, a_offset)) == ZERO
        for b_offset in range(-5, 6):
            if b_offset % b:
                assert correlation(g, (0, b_offset)) == ZERO
    return results


def check_telescope():
    weights = [
        {2: (1, -1), 5: (2, 3), 7: (3, 0)},
        {3: (1, 2), 8: (1, 0), 9: (3, 4)},
        {5: (2, 0), 6: (-1, 5), 8: (1, -2)},
    ]
    base = [
        {2: (2, 0), 5: (5, 0), 7: (3, 0)},
        {3: (3, 0), 8: (1, 0), 9: (5, 0)},
        {5: (2, 0), 6: (6, 0), 8: (3, 0)},
    ]
    signs = [1, 1, -2]
    legs = [dilate(v, a) for v, a in zip(weights, signs)]
    plain = [dilate(v, a) for v, a in zip(base, signs)]
    total = convolve(convolve(*legs[:2]), legs[2])
    baseline = convolve(convolve(*plain[:2]), plain[2])
    errors = []
    for i in range(3):
        active = plain[:i] + legs[i:]
        active[i] = {
            index: add(value, multiply(plain[i][index], (-1, 0)))
            for index, value in legs[i].items()
        }
        errors.append(convolve(convolve(*active[:2]), active[2]))
    for n, value in total.items():
        rebuilt = baseline[n]
        for error in errors:
            rebuilt = add(rebuilt, error[n])
        assert rebuilt == value
    return len(total)


def check_local_counts():
    checks = 0
    for ell in (3, 5, 7, 11, 13, 17, 19):
        for a, b, c in ((1, 1, 1), (1, 1, -2)):
            for target in range(ell):
                actual = sum(
                    (a * p1 + b * p2 + c * p3 - target) % ell == 0
                    for p1, p2, p3 in product(range(1, ell), repeat=3)
                )
                numerator = (ell - 1) ** 3 + (1 if target else -(ell - 1))
                assert actual * ell == numerator
                checks += 1
    for coeffs, target in (((1, 1, 1), 1), ((1, 1, 1), 3), ((1, 1, -2), 0)):
        for residue in (1, 3):
            compatible = [
                (p1, p2, residue)
                for p1, p2 in product((1, 3), repeat=2)
                if (sum(a * p for a, p in zip(coeffs, (p1, p2, residue))) - target) % 4 == 0
            ]
            assert len(compatible) == 2
            checks += 1
    return checks


def prime(n):
    return n >= 2 and all(n % divisor for divisor in range(2, isqrt(n) + 1))


def digits(n, base):
    total = 0
    while n:
        n, low = divmod(n, base)
        total += low
    return total


def tuple_example(primes, a, target):
    assert sum(coefficient * p for coefficient, p in zip(a, primes)) == target
    assert all(prime(p) for p in primes)
    total = tuple(digits(p, base) for p, base in zip(primes, (2, 3, 5)))
    assert total[1] % 2 == 1
    assert total[2] % 2 == 1
    return primes, total


def find_examples():
    x = 12001
    available = {p for p in range(2, x) if prime(p)}
    triple = next(
        (p, q, x - p - q)
        for p in sorted(available)
        for q in sorted(available)
        if x <= 4 * p <= 2 * x and x <= 4 * q <= 2 * x
        and x <= 4 * (x - p - q) <= 2 * x and x - p - q in available
        and all(value >= 7 for value in (digits(p, 2), digits(q, 3), digits(x - p - q, 5)))
    )
    ap = next(
        (p, q, (p + q) // 2)
        for p in sorted(available)
        for q in sorted(available)
        if x <= 8 * p <= 3 * x and 5 * x <= 8 * q <= 7 * x
        and (p + q) % 2 == 0 and (p + q) // 2 in available
        and all(value >= 7 for value in (digits(p, 2), digits(q, 3), digits((p + q) // 2, 5)))
    )
    assert 3 * x <= 8 * ap[2] <= 5 * x
    return tuple_example(triple, (1, 1, 1), x), tuple_example(ap, (1, 1, -2), 0)


if __name__ == "__main__":
    print("independently dilated moments", check_dilated_correlations())
    print("pointwise telescoping targets", check_telescope())
    print("exact local-factor checks", check_local_counts())
    print("prime triple and prime progression", find_examples())
