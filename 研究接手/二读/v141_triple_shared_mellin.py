"""Finite checks for the shared-prime Mellin projection and subgroup bounds."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isclose

from v135_triple_near_square import root_sum_remainder


def primitive_log(prime):
    order = prime - 1
    for generator in range(2, prime):
        powers = [pow(generator, index, prime) for index in range(order)]
        if len(set(powers)) == order:
            return powers, {value: index for index, value in enumerate(powers)}
    raise AssertionError("no primitive root")


def local_phase(prime, left, right, x, y):
    return (left * pow(x, -1, prime) - right * pow(y, -1, prime)) % prime


def check_translation_and_principal():
    translation_cases = principal_cases = 0
    for prime in [5, 7, 11, 13, 19]:
        for left, right in product(range(1, prime), repeat=2):
            mean = Counter({0: prime - 1})
            for mode in range(1, prime):
                original = Counter(
                    local_phase(prime, left, right, mode * t, mode * (t - 1))
                    for t in range(2, prime)
                )
                translation = Counter(
                    local_phase(prime, left, right, x, y)
                    for x, y in product(range(1, prime), repeat=2)
                    if (x - y) % prime == mode
                )
                assert translation == original
                mean.update(translation)
                translation_cases += 1
            expected = Counter({0: prime + 1 - prime * (left == right)})
            assert root_sum_remainder(mean, prime) == root_sum_remainder(expected, prime)
            principal_cases += 1
    return translation_cases, principal_cases


def check_gauss_cosets():
    cases = 0
    for prime in [5, 7, 11, 13, 19]:
        order = prime - 1
        powers, logs = primitive_log(prime)
        modulus = prime * order
        for size in range(1, prime):
            if order % size:
                continue
            index = order // size
            subgroup = powers[::index]
            for representative in range(size):
                characters = range(representative, order, size)
                for frequency in range(1, prime):
                    direct = Counter(
                        (order * argument + prime * character * (logs[frequency] - logs[argument]))
                        % modulus
                        for character in characters
                        if character != 0
                        for argument in range(1, prime)
                    )
                    completed = Counter(
                        (order * frequency * argument - prime * representative * logs[argument])
                        % modulus
                        for argument in subgroup
                    )
                    expected = Counter({phase: index * count for phase, count in completed.items()})
                    if representative == 0:
                        expected[0] += 1
                    assert root_sum_remainder(direct, modulus) == root_sum_remainder(expected, modulus)
                    cases += 1
    return cases


def check_weighted_subgroup_identity():
    cases = 0
    for prime in [7, 11, 13, 19]:
        order = prime - 1
        powers, logs = primitive_log(prime)
        modulus = prime * order
        for size in range(1, prime):
            if order % size:
                continue
            subgroup = powers[::order // size]
            for character, frequency in product(range(size), [1, 2, prime - 1]):
                direct = Counter()
                averaged = Counter()
                for x, y in product(subgroup, repeat=2):
                    character_phase = prime * character * (logs[y] - logs[x])
                    additive_phase = order * frequency * (x - y)
                    direct[(character_phase + additive_phase) % modulus] += size
                    for argument in subgroup:
                        averaged[(character_phase + additive_phase * argument) % modulus] += 1
                assert root_sum_remainder(direct, modulus) == root_sum_remainder(averaged, modulus)
                cases += 1
    return cases


def inner_square(rows):
    return sum(abs(value) ** 2 for row in rows for value in row)


def check_unit_compression():
    from cmath import exp, pi

    cases = 0
    for prime in [5, 7, 11, 13, 19]:
        order = prime - 1
        _, logs = primitive_log(prime)
        for ranks in [1, 2, order // 2, order - 1]:
            characters = range(1, ranks + 1)
            mode = 2
            values = [0j] + [
                sum(exp(2j * pi * character * (logs[mode] - logs[x]) / order)
                    for character in characters)
                for x in range(1, prime)
            ]
            circulant = [[values[(x - y) % prime] for y in range(prime)] for x in range(prime)]
            assert isclose(inner_square(circulant), prime * order * ranks)
            truncated = [
                [value if x and y else 0j for y, value in enumerate(row)]
                for x, row in enumerate(circulant)
            ]
            assert isclose(inner_square(truncated), (prime - 2) * order * ranks)
            row_means = [sum(row) / prime for row in truncated]
            column_means = [sum(column) / prime for column in zip(*truncated)]
            grand_mean = sum(row_means) / prime
            compressed = [
                [value - row_means[x] - column_means[y] + grand_mean for y, value in enumerate(row)]
                for x, row in enumerate(truncated)
            ]
            expected = (prime - 2 - Fraction(2, prime)) * order * ranks
            assert isclose(inner_square(compressed), float(expected))
            cases += 1
    return cases


def check_exponents():
    subgroup_size = Fraction(2, 5)
    block_size = 1 - subgroup_size
    operator_saving = Fraction(3, 8) * subgroup_size - Fraction(1, 8)
    gram_saving = operator_saving / 2
    relative_saving = gram_saving - Fraction(1, 100)
    assert (block_size, operator_saving, gram_saving, relative_saving) == (
        Fraction(3, 5), Fraction(1, 40), Fraction(1, 80), Fraction(1, 400)
    )
    return block_size, gram_saving, relative_saving


if __name__ == "__main__":
    print("exact translation and principal cases:", check_translation_and_principal())
    print("exact Gauss coset cases:", check_gauss_cosets())
    print("exact weighted subgroup cases:", check_weighted_subgroup_identity())
    print("unit compression matrix checks (floating point):", check_unit_compression())
    print("block N-exponent, Gram K-saving and relative K-saving:", check_exponents())
