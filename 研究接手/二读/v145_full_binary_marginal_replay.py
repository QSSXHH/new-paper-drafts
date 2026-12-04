"""Exact finite checks for the one-sided large-class transfer."""

from collections import Counter
from itertools import product
from math import comb, gcd, isqrt


FIELD = 257
GENERATOR = 3


def transform(values):
    size = len(values)
    assert (FIELD - 1) % size == 0
    root = pow(GENERATOR, (FIELD - 1) // size, FIELD)
    assert pow(root, size, FIELD) == 1
    if size > 1:
        assert pow(root, size // 2, FIELD) != 1
    normalization = pow(size, -1, FIELD)
    return [
        normalization * sum(value * pow(root, (-h * n) % size, FIELD) for n, value in enumerate(values)) % FIELD
        for h in range(size)
    ]


def check_physical_observation_lift():
    count = 0
    for modulus, quotient in ((4, 8), (8, 8), (16, 4), (16, 8)):
        size = modulus * quotient
        root = pow(GENERATOR, (FIELD - 1) // size, FIELD)
        observation = [(k.bit_count() + 2 * (k & 1)) % 5 for k in range(quotient)]
        physical = transform([observation[n // modulus] for n in range(size)])
        local = transform(observation)
        normalization = pow(modulus, -1, FIELD)
        for b, j in product(range(quotient), range(modulus)):
            index = b + quotient * j
            dirichlet = normalization * sum(pow(root, (-index * a) % size, FIELD) for a in range(modulus))
            assert physical[index] == local[b] * dirichlet % FIELD
            count += 1
    return count


def check_target_projection():
    count = 0
    size = 128
    root = pow(GENERATOR, (FIELD - 1) // size, FIELD)
    values = [((3 * n**3 - n + 17) % 11) for n in range(size)]
    for modulus in (2, 4, 8, 16):
        folder_root = pow(root, size // modulus, FIELD)
        normalization = pow(modulus, -1, FIELD)
        for target_residue in range(modulus):
            for angle in (0, 1, 5, size - 3):
                shifted = 0
                for j in range(modulus):
                    offset = angle + j * size // modulus
                    value = sum(v * pow(root, (offset * n) % size, FIELD) for n, v in enumerate(values))
                    shifted += value * pow(folder_root, (-target_residue * j) % modulus, FIELD)
                restricted = sum(
                    values[n] * pow(root, (angle * n) % size, FIELD)
                    for n in range(target_residue, size, modulus)
                )
                assert normalization * shifted % FIELD == restricted % FIELD
                count += 1
    return count


def squarefree(value):
    return all(value % (prime * prime) for prime in range(2, isqrt(value) + 1))


def check_principal_denominators():
    count = 0
    for h, denominator in product(range(1, 7), range(1, 30)):
        modulus = 2**h
        for numerator in range(denominator):
            if gcd(numerator, denominator) != 1:
                continue
            lift_denominators = [
                modulus * denominator // gcd(modulus * denominator, numerator + j * denominator)
                for j in range(modulus)
            ]
            surviving = [d for d in lift_denominators if squarefree(d)]
            if denominator % 2 == 0 or not squarefree(denominator):
                assert not surviving
            else:
                assert sorted(surviving) == [denominator, 2 * denominator]
            count += 1
    return count


def check_integer_marginal():
    count = 0
    for h, width in product(range(1, 7), range(1, 6)):
        modulus = 2**h
        for target_residue in range(0, modulus, 2):
            words = [a for a in range(modulus) if a % 2 and (target_residue - a) % modulus % 2]
            histogram = Counter(a.bit_count() + k.bit_count() for a in words for k in range(2**width))
            expected = {value + 1: comb(h + width - 1, value) for value in range(h + width)}
            assert dict(histogram) == expected
            count += 1
    return count


def check_short_shift_reduction():
    count = 0
    for quotient_period in (32, 64, 128):
        for shift in range(1, quotient_period // 8 + 1):
            for k in range(5 * quotient_period):
                lower = k % quotient_period
                left_full = (-1) ** (k.bit_count() + (k + shift).bit_count())
                left_lower = (-1) ** (lower.bit_count() + ((lower + shift) % quotient_period).bit_count())
                if lower + shift < quotient_period:
                    assert left_full == left_lower
                count += 1
    return count


def check_prime_cell():
    first, second = 423644304739, 508373165803
    assert all(all(prime % divisor for divisor in range(2, isqrt(prime) + 1)) for prime in (first, second))
    modulus = 2**28
    target = first + second
    target_residue = target % modulus
    low_a, low_b = first % modulus, second % modulus
    assert (target_residue - low_a) % modulus == low_b
    quotient_second = second // modulus
    positions = (2, 5, 8)
    configuration = tuple((quotient_second >> place) & 1 for place in positions)
    assert target_residue % 2 == 0
    return target, modulus, target_residue, first.bit_count(), configuration


if __name__ == '__main__':
    print('Exact finite-field observation lifts:', check_physical_observation_lift())
    print('Exact finite-field target projections:', check_target_projection())
    print('Squarefree principal denominator checks:', check_principal_denominators())
    print('Exact uniform-odd binary marginals:', check_integer_marginal())
    print('Exact short-shift carry checks:', check_short_shift_reduction())
    print('Prime pair in a large class and a second upper pattern:', check_prime_cell())
