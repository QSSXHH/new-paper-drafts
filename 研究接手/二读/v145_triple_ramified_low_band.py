"""Exact finite replay for the ramified physical frequency band."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd

from v135_triple_near_square import root_sum_remainder


def root_sums_agree(first, second, modulus):
    return root_sum_remainder(first, modulus) == root_sum_remainder(second, modulus)


def completed_product(modulus, coefficient, h_b, h_z, h_k):
    units = [z for z in range(1, modulus) if gcd(z, modulus) == 1]
    return Counter(
        (coefficient * b * z * k + h_b * b + h_z * z + h_k * k) % modulus
        for b, z, k in product(range(modulus), units, range(modulus))
    )


def reduced_kloosterman(modulus, coefficient, h_b, h_z, h_k):
    argument = -pow(coefficient, -1, modulus) * h_b * h_k
    histogram = Counter(
        (h_z * z + argument * pow(z, -1, modulus)) % modulus
        for z in range(1, modulus)
        if gcd(z, modulus) == 1
    )
    return Counter({exponent: modulus * count for exponent, count in histogram.items()})


def check_complete_kernel_and_axes():
    completed = axes = 0
    for modulus in [8, 9, 16, 27, 32]:
        for coefficient in [1, modulus - 1]:
            frequencies = [(1, 1, 1), (0, 1, 2), (-2, -2, 3), (2, 4, 2),
                           (0, 0, 1), (3, 0, 0), (0, 0, 0), (1, 0, 1)]
            for h_b, h_z, h_k in frequencies:
                literal = completed_product(modulus, coefficient, h_b, h_z, h_k)
                reduced = reduced_kloosterman(modulus, coefficient, h_b, h_z, h_k)
                assert root_sums_agree(literal, reduced, modulus)
                completed += 1
                if h_z == 0:
                    if h_b * h_k == 0:
                        mass = modulus * sum(gcd(z, modulus) == 1 for z in range(1, modulus))
                    else:
                        mass = 0
                    assert root_sums_agree(literal, {0: mass}, modulus)
                    axes += 1
    return completed, axes


def kernel_histogram(modulus, n_values, inverse_conductor, displacement):
    return Counter((-n * inverse_conductor * displacement) % modulus for n in n_values)


def check_boundary_kernel():
    phases = period_energies = interval_counts = 0
    for q, p, order in [(35, 2, 4), (77, 3, 3), (143, 2, 5), (187, 3, 4)]:
        conductor = p**order
        depth = 2
        full_modulus = p**depth * conductor
        inverse_full = pow(full_modulus, -1, q)
        inverse_conductor = pow(conductor, -1, q)
        length = max(2, q // 20)
        values = [n for n in range(-length, length + 1) if n % p]
        for d, displacement, n in product([-2, 1, 3], range(-3, 4), values):
            integer = full_modulus * d + displacement
            mode = p**depth * n
            old_phase = mode * (d - inverse_full * integer)
            new_phase = -n * inverse_conductor * displacement
            assert (old_phase - new_phase) % q == 0
            phases += 1

        energy = Counter()
        for residue in range(q):
            hist = kernel_histogram(q, values, inverse_conductor, residue)
            for left, right in product(hist, repeat=2):
                energy[(left - right) % q] += hist[left] * hist[right]
        assert root_sums_agree(energy, {0: q * len(values)}, q)
        period_energies += 1

        for start, length in product([-q - 3, -3, q // 3, q + 5], [1, q - 1, q, 2 * q + 13]):
            residues = Counter(integer % q for integer in range(start, start + length))
            assert max(residues.values()) <= 1 + length // q
            for residue, multiplicity in residues.items():
                representatives = [n for n in range(start, start + length) if n % q == residue]
                expected = kernel_histogram(q, values, inverse_conductor, residue)
                assert len(representatives) == multiplicity
                assert all(kernel_histogram(q, values, inverse_conductor, n) == expected
                           for n in representatives)
            interval_counts += 1
    return phases, period_energies, interval_counts


def check_exponents():
    max_h = Fraction(1, 50)
    cases = []
    for exponent, smoothing, expected in [
        (Fraction(3, 2), Fraction(1, 10), Fraction(9, 10)),
        (Fraction(31, 20), Fraction(1, 20), Fraction(19, 20)),
    ]:
        boundary = 1 - smoothing
        zero_axis = exponent - 1 + smoothing / 2
        generic = Fraction(5, 2) * exponent - 3 + Fraction(3, 2) * smoothing
        assert max(boundary, zero_axis, generic) == expected
        gram_relative = (2 * max_h + expected - 1) / 2
        cases.append((exponent, expected, gram_relative))
    assert cases[0][2] == -Fraction(3, 100)
    assert cases[1][2] == -Fraction(1, 200)
    return cases


if __name__ == "__main__":
    print("exact complete kernels and zero axes:", check_complete_kernel_and_axes())
    print("exact boundary phases, full-period energies and integer intervals:", check_boundary_kernel())
    print("two cutoff exponents and relative K-Gram exponents:", check_exponents())
