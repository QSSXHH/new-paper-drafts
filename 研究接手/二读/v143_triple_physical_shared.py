"""Exact checks for the physical displacement Gram and weighted product centre."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd

from v135_triple_near_square import root_sum_remainder
from v139_triple_signed_moduli import check_p_projection


def signed_table(p):
    first = [(b, b % 5 - 2) for b in range(1, 22)]
    second = [(z, (z * z + z) % 7 - 3) for z in range(-22, 23) if z % p]
    third = [(k, (k**2 - 2 * k) % 5 - 2) for k in range(-18, 19) if k]
    return first, second, third


def product_histogram(legs):
    histogram = Counter()
    for (b, x), (z, y), (k, v) in product(*legs):
        histogram[b * z * k] += x * y * v
    return histogram


def modulus_tables(histogram, modulus):
    by_residue = Counter()
    for value, mass in histogram.items():
        by_residue[value % modulus] += mass
    units = [residue for residue in range(1, modulus) if gcd(residue, modulus) == 1]
    mean = Fraction(sum(by_residue[residue] for residue in units), len(units))
    assert sum(by_residue[residue] - mean for residue in units) == 0
    return by_residue, mean, len(units)


def check_integer_transfer():
    moduli = [s * u for s, u in combinations([5, 7, 11, 13, 17], 2)]
    shifts = [-3, -2, -1, 1, 2, 3]
    centred = quotient = 0
    residues = {}
    for p in [2, 3]:
        coefficient = p**4
        legs = signed_table(p)
        histogram = product_histogram(legs)
        for q in moduli:
            by_residue, mean, phi = modulus_tables(histogram, q)
            for displacement in shifts:
                target = p * coefficient * displacement
                residue = target % q
                assert gcd(target, q) == 1
                literal_mass = 0
                literal_unit_mass = 0
                for (b, x), (z, y), (k, v) in product(*legs):
                    value = b * z * k
                    if value % q == residue:
                        literal_mass += x * y * v
                    if gcd(value, q) == 1:
                        literal_unit_mass += x * y * v
                literal_centre = literal_mass - Fraction(literal_unit_mass, phi)
                assert literal_centre == by_residue[residue] - mean
                residues[p, q, displacement] = literal_centre
                centred += 1
                for cutoff in [0, 1, 3, 10]:
                    limited = sum(histogram[target + q * j] for j in range(-cutoff, cutoff + 1))
                    constant = Fraction(sum(
                        mass for value, mass in histogram.items()
                        if gcd(value, q) == 1 and abs(value - target) <= q * cutoff
                    ), phi)
                    direct = sum(mass for value, mass in histogram.items()
                                 if value % q == residue and abs(value - target) <= q * cutoff)
                    assert limited - constant == direct - constant
                    quotient += 1
    return moduli, shifts, residues, centred, quotient


def check_physical_gram(moduli, shifts, residues):
    counts = Counter()
    for q, other in product(moduli, repeat=2):
        common = gcd(q, other)
        if q == other:
            counts["diagonal"] += 1
        elif common > 1:
            counts["shared prime"] += 1
        else:
            counts["coprime"] += 1
    assert counts == {"diagonal": 10, "shared prime": 60, "coprime": 30}
    checks = 0
    for p in [2, 3]:
        weights = {q: (q % 9) - 4 for q in moduli}
        per_shift = {
            d: sum(weights[q] * residues[p, q, d] for q in moduli) for d in shifts
        }
        gram = Counter()
        for q, other in product(moduli, repeat=2):
            shared = gcd(q, other)
            group = "diagonal" if q == other else ("shared prime" if shared > 1 else "coprime")
            gram[group] += sum(
                (abs(d) + 1) * weights[q] * weights[other]
                * residues[p, q, d] * residues[p, other, d]
                for d in shifts
            )
        diagonal_norm = sum((abs(d) + 1) * per_shift[d] ** 2 for d in shifts)
        assert sum(gram.values()) == diagonal_norm
        total_mass = sum(abs(d) + 1 for d in shifts)
        for numerator in range(11):
            difference = Counter({0: total_mass * diagonal_norm})
            expansion = Counter()
            for d, e in product(shifts, repeat=2):
                phase = numerator * (d - e) % 11
                coefficient = (abs(d) + 1) * (abs(e) + 1)
                first, second = per_shift[d], per_shift[e]
                difference[phase] -= coefficient * first * second
                expansion[0] += Fraction(coefficient, 2) * (first**2 + second**2)
                expansion[phase] -= Fraction(coefficient, 2) * first * second
                expansion[(-phase) % 11] -= Fraction(coefficient, 2) * first * second
            assert root_sum_remainder(difference, 11) == root_sum_remainder(expansion, 11)
            checks += 1
    return counts, checks


def check_exponents():
    h = Fraction(1, 100)
    target = 3 - h
    shared = Fraction(5, 2) + h
    scalar_target = 2
    scalar_shared = (1 + h + shared) / 2
    scalar_remainder = Fraction(7, 4) + h
    assert shared - target == -Fraction(12, 25)
    assert scalar_shared == scalar_remainder
    assert scalar_shared - scalar_target == -Fraction(6, 25)

    high_common_factor = Fraction(7, 100)
    relative_high_common_factor = 2 * h - high_common_factor
    delta = Fraction(1, 40)
    small_quotient = Fraction(1, 2) - h - delta
    short_quotient_scalar = Fraction(3, 2) + h + small_quotient
    assert relative_high_common_factor == -Fraction(1, 20)
    assert short_quotient_scalar - scalar_target == -delta
    return shared - target, scalar_shared - scalar_target, relative_high_common_factor


if __name__ == "__main__":
    print("p-sign projections, unit inversions, and zero counterterms:", check_p_projection())
    q_values, d_values, exact_residues, centred, quotient = check_integer_transfer()
    print("exact centred product sums:", centred)
    print("exact short-quotient sums:", quotient)
    print("modulus-pair partitions and rational phase Cauchy checks:",
          check_physical_gram(q_values, d_values, exact_residues))
    print("relative Gram, scalar, and high-common-factor K-exponents:", check_exponents())
