"""Finite checks for the coprime displacement Gram's primitive reduction."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd

from v135_triple_near_square import root_sum_remainder
from v143_triple_physical_shared import product_histogram, signed_table


def clip_histogram(histogram, centre, radius):
    return {index: mass for index, mass in histogram.items() if abs(index - centre) > radius}


def check_unit_projection():
    checked_tables = checked_frequencies = 0
    for p, primes in product([2, 3], [(5, 7), (7, 11), (5, 13)]):
        s, u = primes
        modulus = s * u
        histogram = product_histogram(signed_table(p))
        for d, short in product([-2, -1, 1, 2], [0, 2, 11]):
            clipped = clip_histogram(histogram, p**5 * d, modulus * short)
            raw = Counter()
            for index, mass in clipped.items():
                if gcd(index, modulus) == 1:
                    raw[index % modulus] += mass
            mean = Fraction(sum(raw.values()), (s - 1) * (u - 1))
            prime_s = {
                residue: Fraction(sum(raw[r] for r in range(residue, modulus, s)
                                      if gcd(r, modulus) == 1), u - 1) - mean
                for residue in range(1, s)
            }
            prime_u = {
                residue: Fraction(sum(raw[r] for r in range(residue, modulus, u)
                                      if gcd(r, modulus) == 1), s - 1) - mean
                for residue in range(1, u)
            }
            primitive = {
                r: raw[r] - mean - prime_s[r % s] - prime_u[r % u]
                for r in range(modulus) if gcd(r, modulus) == 1
            }
            for ell in [s, u]:
                for residue in range(1, ell):
                    assert sum(value for r, value in primitive.items() if r % ell == residue) == 0
                checked_tables += 1
            for frequency in range(modulus):
                if gcd(frequency, modulus) == 1:
                    continue
                transform = Counter()
                for r, value in primitive.items():
                    transform[-r * frequency % modulus] += value
                assert not any(root_sum_remainder(transform, modulus))
                checked_frequencies += 1
    return checked_tables, checked_frequencies


def check_local_centring():
    degenerate = nonzero = 0
    for prime in [5, 7, 11, 13]:
        units = range(1, prime)
        for image in units:
            base_histogram = Counter((x + y + image * pow(x * y, -1, prime)) % prime
                                     for x, y in product(units, repeat=2))
            for a, b, c in product([0, 1, 2, prime - 1], repeat=3):
                histogram = Counter((a * x + b * y + c * image * pow(x * y, -1, prime)) % prime
                                    for x, y in product(units, repeat=2))
                if not a * b * c:
                    centre = Fraction((prime - 1 if a == 0 else -1)
                                      * (prime - 1 if b == 0 else -1)
                                      * (prime - 1 if c == 0 else -1), prime - 1)
                    histogram[0] -= centre
                    assert not any(root_sum_remainder(histogram, prime))
                    degenerate += 1
                else:
                    argument = image * a * b * c % prime
                    transformed = Counter((x + y + argument * pow(x * y, -1, prime)) % prime
                                          for x, y in product(units, repeat=2))
                    assert histogram == transformed
                    if a * b * c % prime == 1:
                        assert histogram == base_histogram
                    nonzero += 1
    return degenerate, nonzero


def check_coherent_model():
    checks = 0
    for p, (s, u) in product([2, 3], [(11, 13), (13, 17), (17, 19)]):
        modulus = s * u
        coefficient = p**7
        inv_coefficient = pow(coefficient, -1, modulus)
        selected = [m for m in range(1, modulus // 30) if gcd(m, modulus) == 1]
        for frequency in (0, s, u, 1, 2, selected[0] * inv_coefficient % modulus):
            literal = Counter()
            for m, r in product(selected, range(1, modulus)):
                if gcd(r, modulus) != 1:
                    continue
                shift_s = m * pow(coefficient * u, -1, s) * r * u
                shift_u = m * pow(coefficient * s, -1, u) * r * s
                added = -frequency * r
                literal[(shift_s + shift_u + added) % modulus] += 1
                literal[(shift_s + added) % modulus] += Fraction(1, u - 1)
                literal[(shift_u + added) % modulus] += Fraction(1, s - 1)
                literal[added % modulus] += Fraction(1, (s - 1) * (u - 1))
            prediction = Fraction(0)
            if gcd(frequency, modulus) == 1:
                for m in selected:
                    residue = m * inv_coefficient % modulus
                    left = int(frequency % s == residue % s) - Fraction(1, s - 1)
                    right = int(frequency % u == residue % u) - Fraction(1, u - 1)
                    prediction += modulus * left * right
            assert root_sum_remainder(literal, modulus) == root_sum_remainder({0: prediction}, modulus)
            checks += 1
    return checks


def check_reciprocity():
    checks = 0
    for q, p, t, m, d in product([35, 77, 143], [2, 3], [6, 23, -51], [-3, 1, 13], [-2, 1, 3]):
        L = p**5
        inverse_L = pow(L, -1, q)
        inverse_q = pow(q, -1, L)
        before = Fraction(-m * inverse_L * t + m * d, q)
        after = Fraction(m * inverse_q * t, L) + Fraction(-m * t + m * d * L, q * L)
        assert (before - after).denominator == 1
        checks += 1
    return checks


def check_exponents():
    h = Fraction(1, 50)
    smoothing = Fraction(1, 7)
    cutoff_bound = max(1 - smoothing, 6 * smoothing)
    primitive_removal = 2 * h + cutoff_bound - 1
    assert cutoff_bound == Fraction(6, 7)
    assert primitive_removal == -Fraction(18, 175)
    assert primitive_removal / 2 == -Fraction(9, 175)
    assert 2 * h - 1 == -Fraction(24, 25)
    return cutoff_bound, primitive_removal / 2


if __name__ == "__main__":
    print("true short-strip CRT averages and vanished nonprimitive frequencies:", check_unit_projection())
    print("local zero-coordinate cancellations and rank-three transforms:", check_local_centring())
    print("exact Fourier coefficients of the coherent CRT model:", check_coherent_model())
    print("exact physical low-band reciprocity cases:", check_reciprocity())
    print("smoothed cutoff pointwise N-exponent and relative Gram K-exponent:", check_exponents())
