"""Exact phase and exponent checks for the shared-prime Gram expansion."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd

from v136_triple_dense_crt import root_sum_remainder, unit_inverses


def crt_pair(first, first_modulus, second, second_modulus):
    inverse = pow(first_modulus, -1, second_modulus)
    return first + first_modulus * ((second - first) * inverse % second_modulus)


def compute_direct(shared, left, right, m, coefficient, first, second):
    first_modulus, second_modulus = shared * left, shared * right
    total_modulus = shared * left * right
    first_exclusive = m * pow(right, -1, left) % left
    second_exclusive = -m * pow(left, -1, right) % right
    raw = Counter()
    for first_local in range(shared):
        second_local = (right * first_local - m) * pow(left, -1, shared) % shared
        first_frequency = crt_pair(first_local, shared, first_exclusive, left)
        second_frequency = crt_pair(second_local, shared, second_exclusive, right)
        assert (right * first_frequency - left * second_frequency - m) % total_modulus == 0
        if gcd(first_frequency, first_modulus) != 1 or gcd(second_frequency, second_modulus) != 1:
            continue
        phase = right * coefficient * pow(first_frequency * first, -1, first_modulus)
        phase -= left * coefficient * pow(second_frequency * second, -1, second_modulus)
        raw[phase % total_modulus] += 1
    return raw


def compute_completion(shared, left, right, m, coefficient, first, second):
    total_modulus = shared * left * right
    if gcd(m, left * right) != 1:
        return Counter()
    first_axis = shared * right * coefficient * right * pow(shared * m * first, -1, left)
    second_axis = shared * left * coefficient * left * pow(shared * m * second, -1, right)
    axis = (first_axis + second_axis) % total_modulus
    if m % shared == 0:
        local_coefficient = coefficient * (
            pow(left * first, -1, shared)
            - left * pow(right * right * second, -1, shared)
        )
        ramanujan = shared - 1 if local_coefficient % shared == 0 else -1
        return Counter({axis: ramanujan})

    first_shift = right * coefficient * right * pow(m * first, -1, shared * left)
    second_shift = left * coefficient * left * pow(m * second, -1, shared * right)
    argument = coefficient * coefficient * pow(m * m * first * second, -1, shared)
    completed = Counter()
    for unit, inverse in unit_inverses(shared):
        phase = first_shift + second_shift + left * right * (unit + argument * inverse)
        completed[phase % total_modulus] += 1
    completed[axis] -= 1
    return completed


def check_phases():
    counts = Counter()
    for shared, left, right in [(5, 7, 11), (7, 11, 5), (11, 5, 7), (5, 11, 13)]:
        modulus = shared * left * right
        boundary = [0, 1, -1, 2, -3, shared, -shared, left, -right, shared * left]
        first_indices = [b for b in range(1, 2 * shared) if gcd(b, shared * left) == 1]
        second_indices = [b for b in range(1, 2 * shared) if gcd(b, shared * right) == 1]
        for m, coefficient, first, second in product(boundary, [16, 27], first_indices, second_indices):
            direct = compute_direct(shared, left, right, m, coefficient, first, second)
            completed = compute_completion(shared, left, right, m, coefficient, first, second)
            assert root_sum_remainder(direct, modulus) == root_sum_remainder(completed, modulus)
            if gcd(m, left * right) != 1:
                assert not direct
                counts["vanishing"] += 1
            elif m % shared == 0:
                counts["Ramanujan"] += 1
            else:
                counts["Kloosterman"] += 1
                if first % right == 0 or second % left == 0:
                    counts["cross divisibility"] += 1
    return counts


def check_partial_permutation():
    for shared, left, right in [(5, 7, 11), (7, 11, 5), (11, 5, 7), (31, 17, 19)]:
        for m in range(1, shared):
            first_frequencies, second_frequencies = set(), set()
            for first in range(1, shared):
                second_numerator = right * first - m
                if second_numerator % shared == 0:
                    continue
                first_frequencies.add(16 * pow(left * first, -1, shared) % shared)
                second_frequencies.add(16 * left * pow(right * second_numerator, -1, shared) % shared)
            assert len(first_frequencies) == len(second_frequencies) == shared - 2


def check_exponents():
    maximal_h = Fraction(1, 100)
    bridge = maximal_h - Fraction(1, 2)
    cross = maximal_h - Fraction(1, 4)
    assert bridge == Fraction(-49, 100)
    assert cross == Fraction(-6, 25)
    return bridge, cross


if __name__ == "__main__":
    print("exact shared-prime cases:", dict(check_phases()))
    check_partial_permutation()
    print("partial permutations: all", 4 + 6 + 10 + 30, "unit dual modes checked")
    print("relative K-exponents at maximal H for bridge and cross:", check_exponents())
