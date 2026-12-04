"""Exact floor, finite correlation, and digit-state checks for v129.

The final transfer check uses floating point to confirm the analytic maxima.
"""

from collections import Counter
from itertools import product
from math import cos, gcd, pi, sqrt
from random import Random


def digit_phase(number, base, marks, order):
    out = 0
    while number:
        number, digit = divmod(number, base)
        out += marks[digit]
    return out % order


def cube3_witness(start, base, marks, order):
    return sum(
        sign * digit_phase(start + offset, base, marks, order)
        for offset, sign in enumerate((1, -3, 3, -1))
    ) % order


def check_witness_characterization():
    vectors = 0
    for base in range(2, 7):
        for order in (2, 3, 4, 6):
            for tail in product(range(order), repeat=base - 1):
                marks = (0, *tail)
                has_witness = any(
                    cube3_witness(start, base, marks, order)
                    for start in range(2 * base - 2)
                )
                character = (base - 1) * marks[1] % order == 0 and all(
                    marks[digit] == digit * marks[1] % order
                    for digit in range(base)
                )
                assert has_witness == (not character)
                vectors += 1
    return vectors


VERTICES = tuple(product((0, 1), repeat=3))
PARITIES = tuple(sum(vertex) for vertex in VERTICES)


def carry_path(initial, base, marks, order, inputs, length):
    carry = list(initial)
    phase = 0
    x, h1, h2, h3 = inputs
    for _ in range(length):
        x, dx = divmod(x, base)
        h1, d1 = divmod(h1, base)
        h2, d2 = divmod(h2, base)
        h3, d3 = divmod(h3, base)
        for index, vertex in enumerate(VERTICES):
            value = dx + vertex[0] * d1 + vertex[1] * d2 + vertex[2] * d3 + carry[index]
            carry[index], digit = divmod(value, base)
            phase += (-1) ** PARITIES[index] * marks[digit]
    assert (x, h1, h2, h3) == (0, 0, 0, 0)
    return tuple(carry), phase % order


def check_synchronizing_witnesses():
    random = Random(129)
    checks = 0
    for base in range(2, 8):
        order = 12
        vectors = [(0, *(random.randrange(order) for _ in range(base - 1))) for _ in range(8)]
        for marks in vectors:
            start = next(
                (
                    value
                    for value in range(2 * base - 2)
                    if cube3_witness(value, base, marks, order)
                ),
                None,
            )
            if start is None:
                continue
            for initial in product(*(range(parity + 1) for parity in PARITIES)):
                zero, phase_zero = carry_path(initial, base, marks, order, (0, 0, 0, 0), 5)
                step = base**2
                witness, phase_witness = carry_path(
                    initial, base, marks, order, (start * step, step, step, step), 5
                )
                assert zero == witness == (0,) * 8
                assert (phase_witness - phase_zero) % order == cube3_witness(
                    start, base, marks, order
                )
                checks += 1
    return checks


def check_short_leg_occupancy():
    checks = 0
    for base in range(2, 7):
        for high_digits in range(1, 4):
            upper_modulus = base**high_digits
            lower_modulus = base * upper_modulus
            for n in range(upper_modulus, min(lower_modulus, upper_modulus + 29) + 1):
                if gcd(n, base) > 1:
                    continue
                for shift in range(1, 12):
                    if gcd(n + shift, base) > 1:
                        continue
                    slope = (n + shift) * pow(n, -1, upper_modulus) % upper_modulus
                    common = gcd(1 - slope, upper_modulus)
                    assert common == gcd(shift, upper_modulus)
                    occupancy = Counter()
                    for low_long in range(lower_modulus):
                        v = n * low_long // lower_modulus
                        moved = (n + shift) * low_long // lower_modulus
                        assert 0 <= v < n
                        assert 0 <= moved - v <= shift
                        offset = (moved - slope * v) % upper_modulus
                        occupancy[offset] += 1
                    bound = 4 * (shift + 1) * common * lower_modulus
                    assert max(occupancy.values()) * upper_modulus <= bound
                    checks += 1
    return checks


def u2_numerator(values):
    size = len(values)
    return sum(
        sum(value * values[(index + shift) % size] for index, value in enumerate(values)) ** 2
        for shift in range(size)
    )


def cube2_numerator(values, first, second):
    size = len(values)
    return sum(
        values[x]
        * values[(x + first) % size]
        * values[(x + second) % size]
        * values[(x + first + second) % size]
        for x in range(size)
    )


def check_offset_cubes():
    random = Random(7529)
    checks = 0
    for size in (4, 8, 9, 16, 25, 27):
        for _ in range(6):
            values = [random.randrange(-2, 3) for _ in range(size)]
            square = {
                (first, second): cube2_numerator(values, first, second)
                for first, second in product(range(size), repeat=2)
            }
            rhs = sum(value**2 for value in square.values())
            for slope in range(size):
                if gcd(slope, size) > 1:
                    continue
                lhs = sum(
                    u2_numerator([values[x] * values[(slope * x + c) % size] for x in range(size)])
                    for c in range(size)
                )
                direct = sum(
                    value * square[(slope * first % size, slope * second % size)]
                    for (first, second), value in square.items()
                )
                assert lhs == direct <= rhs
                checks += 1
    return checks


def check_heath_brown_groups():
    random = Random(77129)
    checks = 0
    endpoints = 0
    for order in (1, 2, 3):
        for total in (12, 35, 80, 213, 375):
            for delta_numerator, delta_denominator in ((1, 60), (1, 40), (1, 20), (1, 7)):
                for _ in range(500):
                    cuts = sorted(random.randrange(total + 1) for _ in range(2 * order - 1))
                    endpoints_of_bins = [0, *cuts, total]
                    factors = [
                        stop - start
                        for start, stop in zip(endpoints_of_bins, endpoints_of_bins[1:])
                    ]
                    random.shuffle(factors)
                    if any(3 * size > total for size in factors[:order]):
                        continue
                    numerator = (delta_denominator - 2 * delta_numerator) * total
                    if any(2 * delta_denominator * size >= numerator for size in factors[order:]):
                        checks += 1
                        continue
                    u_denominator = 5 * delta_denominator
                    candidates = [
                        part for part in factors if part * u_denominator >= delta_numerator * total
                    ]
                    assert len(candidates) >= 3
                    short = min(candidates)
                    assert 3 * short <= total
                    assert 3 * (total - short) >= 2 * total
                    if 3 * short == total:
                        endpoints += 1
                    checks += 1
    return checks, endpoints


def check_transfer_constants():
    tm_maximum = three_maximum = 0.0
    for index in range(4097):
        u = index / 4096
        t = pi * u / 4
        tm = sqrt(2) * (
            (cos(pi / 2 - 2 * t) * cos(pi / 4 - t)) + cos(2 * t) * cos(t)
        )
        three = sum(abs(1 + 2 * cos(2 * pi * (u + j) / 3)) for j in range(3)) / 3
        tm_maximum = max(tm_maximum, tm)
        three_maximum = max(three_maximum, three)
    assert abs(tm_maximum - sqrt(2 + sqrt(2))) < 1e-12
    assert abs(three_maximum - 5 / 3) < 1e-12
    return tm_maximum, three_maximum


if __name__ == "__main__":
    print(f"Finite digit vectors: {check_witness_characterization():,}")
    print(f"Five-step synchronized carry paths: {check_synchronizing_witnesses():,}")
    print(f"Short-leg occupancy configurations: {check_short_leg_occupancy():,}")
    print(f"Exact averaged cube identities: {check_offset_cubes():,}")
    group_checks, equal_edges = check_heath_brown_groups()
    print(f"Heath-Brown grouped configurations: {group_checks:,}, of which {equal_edges:,} edge")
    two, three = check_transfer_constants()
    print(f"Transfer maxima, grid check: binary two-step {two:.12f}, ternary one-step {three:.12f}")

