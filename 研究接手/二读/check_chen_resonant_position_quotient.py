"""Exact checks of periodic Zeckendorf quotients and their carrier intervals."""

from fractions import Fraction
from itertools import product
from math import isqrt

from check_sparse_cap_integer_resonance import continuants, legal_digits


def subgroup(generators, modulus):
    group = {tuple(0 for _ in generators[0])}
    for generator in generators:
        group = {
            tuple((value + multiplier * direction) % modulus
                  for value, direction in zip(point, generator))
            for point in group
            for multiplier in range(modulus)
        }
    return group


def position_defects(period):
    return [
        tuple(int(i == (j + 1) % period) - int(i == j) - int(i == (j - 1) % period)
              for i in range(period))
        for j in range(period)
    ]


def zeckendorf_quotient(period, modulus, denominators, numerators):
    # Periodicity identifies v_{h-1} with v_{-1} and v_h with v_0.
    return subgroup([
        (denominators[period - 1], numerators[period - 1] - 1),
        (denominators[period] - 1, numerators[period]),
    ], modulus)


def check_quotient_sizes():
    cases = 0
    for period, modulus in product(range(1, 7), range(2, 6)):
        q, p = continuants([1] * (period + 1))
        all_defects = position_defects(period)
        lattice = zeckendorf_quotient(period, modulus, q, p)
        image = subgroup(list(zip(q[:period], p[:period])) + list(lattice), modulus)
        assert len(image) == modulus**2
        for defect in all_defects:
            assert (
                sum(a * b for a, b in zip(defect, q)) % modulus,
                sum(a * b for a, b in zip(defect, p)) % modulus,
            ) in lattice
        mixing = subgroup(all_defects, modulus)
        assert len(mixing) * modulus**2 == modulus**period * len(lattice)
        cases += 1
    return cases


def check_real_words():
    caps = [1] * 23
    q, p = continuants(caps)
    words = [legal_digits(n, q, caps) for n in range(2048)]
    tests = 0
    for period, modulus in product((1, 2, 3, 4, 6, 9, 12), (2, 3, 5, 7, 8)):
        lattice = zeckendorf_quotient(period, modulus, q, p)
        for n, digits in enumerate(words):
            t = n + 1
            numeral = (isqrt(5 * t * t) - t) // 2
            assert sum(value * place for value, place in zip(digits, p)) == numeral
            accumulated_q = sum(digit * q[j % period] for j, digit in enumerate(digits))
            accumulated_p = sum(digit * p[j % period] for j, digit in enumerate(digits))
            assert ((accumulated_q - n) % modulus, (accumulated_p - numeral) % modulus) in lattice
            tests += 1
    return tests


def check_half_circle_carriers():
    half = Fraction(1, 2)
    cases = 0
    for index, first, second in product(range(138), range(2), range(2)):
        y = Fraction(index, 137) % 1
        shifted = (y - (first + second) * half) % 1
        endpoints = sorted({Fraction(0), half, Fraction(1), shifted, (shifted - half) % 1})
        overlap = sum(
            right - left
            for left, right in zip(endpoints, endpoints[1:])
            if (midpoint := (left + right) / 2) < half and (shifted - midpoint) % 1 < half
        )
        assert overlap == min(shifted, 1 - shifted)
        cases += 1
    return cases


if __name__ == "__main__":
    print(f"{check_quotient_sizes()} exact quotient-size comparisons.")
    print(f"{check_real_words()} real Zeckendorf digit vectors in the exact quotient.")
    print(f"{check_half_circle_carriers()} exact carrier-overlap checks.")
