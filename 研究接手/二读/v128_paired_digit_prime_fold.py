"""Finite arithmetic checks for v128. All comparisons use integers."""

from itertools import product
from math import gcd
from random import Random


def tm(number):
    return (-1) ** (number.bit_count() % 2)


def digit_sum(number, base):
    result = 0
    while number:
        number, digit = divmod(number, base)
        result += digit
    return result


def check_multiplier_phases():
    checks = 0
    for base, digits in product((2, 4, 8), (1, 2, 3)):
        period = base**digits
        for index in range(period):
            for value in range(period):
                tail, digit = divmod(value, base)
                # Numerators of phases with the common denominator 3 * period.
                full = digit_sum(value, base) * period - 3 * index * value
                lower = digit * period - 3 * index * digit
                upper = digit_sum(tail, base) * period - 3 * index * tail * base
                assert (full - lower - upper) % (3 * period) == 0
                checks += 1
    return checks


def masked_tm(number, size, low_mask):
    return tm(number % size) * low_mask[number % len(low_mask)]


def check_unequal_products():
    random = Random(155)
    checks = 0
    for exponent in range(2, 8):
        size = 2**exponent
        for lower_bits in range((exponent + 1) // 2, exponent):
            lower_size = 2**lower_bits
            upper_size = size // lower_size
            for fixed_bits in range(lower_bits + 1):
                modulus = 2**fixed_bits
                mask = [random.randrange(-3, 4) for _ in range(modulus)]
                for left in range(size):
                    left_high, left_low = divmod(left, lower_size)
                    for right in range(size):
                        right_high, right_low = divmod(right, lower_size)
                        lower_product = left_low * right_low
                        upper_product = (
                            left_low * right_high
                            + left_high * right_low
                            + lower_product // lower_size
                        )
                        split = masked_tm(lower_product, lower_size, mask) * tm(
                            upper_product % upper_size
                        )
                        assert split == masked_tm(left * right, size, mask)
                        checks += 1
    return checks


def u2_numerator(values):
    size = len(values)
    return sum(
        sum(value * values[(index + shift) % size] for index, value in enumerate(values)) ** 2
        for shift in range(size)
    )


def check_cube_disintegration():
    random = Random(281)
    checks = 0
    for lower_bits in range(1, 7):
        lower_size = 2**lower_bits
        for upper_bits in range(1, min(lower_bits, 9 - lower_bits) + 1):
            upper_size = 2**upper_bits
            size = lower_size * upper_size
            for _ in range(8):
                values = [random.randrange(-2, 3) for _ in range(size)]
                full = u2_numerator(values)
                rows = sum(u2_numerator(values[row::lower_size]) for row in range(lower_size))
                assert full * lower_size * upper_size**3 <= rows * size**3
                checks += 1
    return checks


def check_unit_orbit():
    checks = 0
    for exponent in range(2, 10):
        size = 2**exponent
        for shift in range(1, size):
            common = gcd(shift, size)
            orbit = {shift * unit % size for unit in range(1, size, 2)}
            assert len(orbit) * 2 * common == size
            assert all(gcd(value, size) == common for value in orbit)
            checks += 1
    return checks


def check_hb_partition():
    random = Random(173)
    checks = 0
    for order in (1, 2, 3):
        for total in (9, 17, 37, 120, 251):
            for numerator, denominator in ((1, 10), (1, 5), (3, 10), (8, 25)):
                for _ in range(300):
                    cuts = sorted(random.randrange(total + 1) for _ in range(2 * order - 1))
                    edges = [0, *cuts, total]
                    factors = [upper - lower for lower, upper in zip(edges, edges[1:])]
                    random.shuffle(factors)
                    if any(3 * part > total for part in factors[:order]):
                        continue
                    type_i = [
                        big for big in factors[order:]
                        if (total - big) * denominator <= numerator * total
                    ]
                    assert len(type_i) <= 1
                    if not type_i:
                        group = next(
                            (part for part in factors if part * denominator >= numerator * total),
                            None,
                        )
                        if group is None:
                            group = 0
                            for part in factors:
                                group += part
                                if group * denominator >= numerator * total:
                                    break
                        assert min(group, total - group) * denominator >= numerator * total
                    checks += 1
    return checks


if __name__ == "__main__":
    print(f"Digit-multiplier phase cases: {check_multiplier_phases():,}")
    print(f"Unequal-cut products with arbitrary masks: {check_unequal_products():,}")
    print(f"Finite Gowers row inequalities: {check_cube_disintegration():,}")
    print(f"Multiplicative unit-orbit cases: {check_unit_orbit():,}")
    print(f"Heath-Brown grouping cases: {check_hb_partition():,}")

