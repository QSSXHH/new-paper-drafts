"""Replay the exact label and interval identities in the weighted Chen proof."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, lcm


def check_joined_congruences():
    target = 101
    pairs_checked = 0
    nonzero_slopes = 0
    for outer, inner, other_inner in product(range(1, 7), range(1, 9), range(1, 9)):
        if gcd(outer, inner * other_inner) != 1:
            continue
        modulus = outer * inner
        other_modulus = outer * other_inner
        common = gcd(inner, other_inner)
        joined_step = lcm(modulus, other_modulus)
        assert joined_step == outer * common * (inner // common) * (other_inner // common)
        for short in range(1, 25):
            if gcd(short, modulus) != 1:
                continue
            residue = target * pow(short, -1, modulus) % modulus
            for other_short in range(short, 25):
                if gcd(other_short, other_modulus) != 1:
                    continue
                other_residue = target * pow(other_short, -1, other_modulus) % other_modulus
                step = outer * common
                compatible = (residue - other_residue) % step == 0
                assert compatible == ((other_short - short) % step == 0)
                pairs_checked += 1
                if compatible and short < other_short:
                    shift = (other_short - short) // step
                    label = (inner // common) * (other_inner // common) * shift
                    assert joined_step * (other_short - short) == step**2 * label
                    nonzero_slopes += 1
    print(f"CRT: {pairs_checked} unit pairs checked, including {nonzero_slopes} nonzero slopes")


def check_square_differences():
    differences_checked = 0
    for size in (2, 3, 4, 5, 8, 16, 32, 64, 128):
        block = range(size, 2 * size)
        counts = Counter(a**2 - b**2 for a in block for b in block if a > b)
        for difference, count in counts.items():
            small_divisors = sum(difference % div == 0 for div in range(1, isqrt(difference) + 1))
            assert count <= 2 * small_divisors
        differences_checked += sum(counts.values())
    print(f"Square labels: {differences_checked} positive differences satisfy the divisor bound")


def check_joined_normalization():
    boxes_checked = 0
    for outer, inner, common in product(range(1, 10), range(1, 12), range(1, 12)):
        if common > inner:
            continue
        long, short = 10_003, 1_013
        grouped_outer = outer * common
        grouped_inner = Fraction(inner, common)
        shifts = Fraction(short, grouped_outer)
        inner_label = grouped_inner**2 * shifts
        progression_length = Fraction(long * common, outer * inner**2)
        assert grouped_outer**2 * inner_label * progression_length == long * short
        opened_count = outer * long * grouped_outer * inner_label * short * progression_length
        assert opened_count == Fraction((long * short) ** 2, common)
        boxes_checked += 1
    print(f"Normalization: full product and 1/G identity checked in {boxes_checked} boxes")


def check_switch_interval():
    endpoints = (Fraction(83, 250), Fraction(1, 3), Fraction(2, 5), Fraction(1, 2), Fraction(293, 500))
    inequalities = 0
    for paired_factor, largest, endpoint in product(range(6, 61), range(2, 42), endpoints):
        numerator, denominator = endpoint.numerator, endpoint.denominator
        left = largest**denominator >= (paired_factor * largest) ** numerator
        right = largest ** (denominator - numerator) >= paired_factor**numerator
        assert left == right
        assert (largest**denominator == (paired_factor * largest) ** numerator) == (
            largest ** (denominator - numerator) == paired_factor**numerator
        )
        inequalities += 1
    print(f"Switch intervals: {inequalities} comparisons checked including equality")


if __name__ == "__main__":
    check_joined_congruences()
    check_square_differences()
    check_joined_normalization()
    check_switch_interval()
