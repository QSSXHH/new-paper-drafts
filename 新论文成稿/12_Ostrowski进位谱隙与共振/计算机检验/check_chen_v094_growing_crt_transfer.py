"""Exact finite replay of the growing-CRT factor and scale calculations."""

from fractions import Fraction as F
from math import gcd


def prime_divisors(number):
    factors = set()
    divisor = 2
    while divisor * divisor <= number:
        while number % divisor == 0:
            factors.add(divisor)
            number //= divisor
        divisor += 1
    if number > 1:
        factors.add(number)
    return factors


def check_euler_and_crt():
    checks = 0
    allowed = 0
    for g in (1, 2, 4, 6, 8, 9, 10, 12, 16, 25, 27, 32, 49, 60, 64, 105):
        for target in (60, 64, 126, 220, 360, 970, 1000):
            for ell in (101, 103, 109):
                joined = g * ell
                factors = prime_divisors(joined)
                # Extra primes ensure that the calculation includes the factors
                # left unchanged in the unrestricted and restricted products.
                primes = factors | {2, 3, 5, 7, 11, 13, 17, 19}
                joint_phi = 0
                joint_unit_pairs = 0
                physical = {
                    r for r in range(g) if gcd(r * (target - r), g) == 1
                }
                exterior = {
                    b for b in range(ell) if gcd(b * (target - b), ell) == 1
                }
                for b_joined in range(joined):
                    if gcd(b_joined, joined) != 1:
                        continue
                    joint_phi += 1
                    if gcd(target - b_joined, joined) != 1:
                        continue
                    joint_unit_pairs += 1
                    r, b = b_joined % g, b_joined % ell
                    assert r in physical and b in exterior
                    # The switch puts the external class on the other leg.
                    reflected = (target - b_joined) % joined
                    assert reflected % g == (target - r) % g
                    assert reflected % ell == (target - b) % ell
                    allowed += 1

                v_all = F(1)
                v_restricted = F(1)
                expected_units = joined
                for p in primes:
                    omega = int(target % p != 0)
                    factor = F(p - 1 - omega, p - 1)
                    v_all *= factor
                    if p in factors:
                        expected_units = expected_units * (p - 1 - omega) // p
                    else:
                        v_restricted *= factor
                assert expected_units == joint_unit_pairs
                assert joint_unit_pairs == len(physical) * len(exterior)
                assert v_restricted / joint_phi == v_all / joint_unit_pairs
                # Sum over the original admissible auxiliary-prime classes.
                assert len(exterior) * v_all / joint_unit_pairs == v_all / len(
                    physical
                )
                checks += 1
    return checks, allowed


def cycle_distance(value):
    remainder = value % 1
    return min(remainder, 1 - remainder)


def check_quotient_drivers():
    configurations = 0
    checked_positions = 0
    for h in (1, 2, 3, 5, 8, 13, 29, 64):
        for size in (9, 17, 33, 72):
            start = 2 * size + 1
            frequencies = {F(1, 200 * size), F(1, 3 * size), F(1, 2)}
            for q in (13, 37, 83):
                frequencies.update(F(a, q) for a in range(1, q // 2 + 1))
            for beta in sorted(frequencies):
                lag = min(size // 2, max(1, int(F(1, 4) / beta)))
                gap = cycle_distance(lag * beta)
                assert gap >= min(size * beta, 1) / 8
                quotient_distances = [
                    cycle_distance((start + b) * beta) for b in range(size)
                ]
                for b in range(size - lag):
                    assert max(
                        quotient_distances[b], quotient_distances[b + lag]
                    ) >= gap / 2
                number_of_drivers = h * sum(d >= gap / 2 for d in quotient_distances)
                assert 4 * number_of_drivers >= h * size
                for root in {0, h - 1}:
                    theta = (root + beta) / h
                    assert cycle_distance(h * theta) == beta
                    for b, distance in enumerate(quotient_distances, start=start):
                        assert cycle_distance(h * b * theta) == distance
                        checked_positions += 1
                configurations += 1
    return configurations, checked_positions


def check_grid_and_discrepancy():
    checks = 0
    intervals = ((F(0), F(1, 13)), (F(1, 11), F(4, 7)), (F(3, 4), F(1)))
    for g in (1, 2, 3, 6, 10, 16, 21, 35, 64, 96):
        for h in range(1, g + 1):
            if g % h:
                continue
            stride = g // h
            for q in (13, 32, 47, 49, 64, 97, 105, 121):
                for p in (1, 3, 7, 23):
                    if gcd(p, q) != 1:
                        continue
                    alpha_checkpoint = F(p, q) + F(1, 3 * q * q)
                    start = F(5, 21) + 2 * stride * alpha_checkpoint
                    rational = [(start + stride * i * F(p, q)) % 1 for i in range(q)]
                    actual = [(start + stride * i * alpha_checkpoint) % 1 for i in range(q)]
                    multiplicity = gcd(stride, q)
                    counts = {value: rational.count(value) for value in set(rational)}
                    assert all(count == multiplicity for count in counts.values())
                    for left, right in intervals:
                        expected = q * (right - left)
                        rational_count = sum(left <= value < right for value in rational)
                        actual_count = sum(left <= value < right for value in actual)
                        assert abs(rational_count - expected) <= multiplicity
                        assert abs(actual_count - expected) <= 7 * stride
                        checks += 1
            assert F(stride, 1) / F(1, g * h) == g * g
    return checks


def check_scale_ledger():
    prime_level = F("0.499")
    switch_level = F("0.498")
    outer_tag = F("0.000001")
    box_bv_level = F("0.4991")
    assert prime_level + outer_tag < box_bv_level
    assert switch_level + outer_tag < box_bv_level
    assert F("0.9995") + outer_tag < F("0.9998")
    assert F("0.33199") * (F("0.99981") - F("0.9998")) > outer_tag
    assert outer_tag < F("0.082")
    assert F("0.0000000001") < F("0.0000000006") / 4

    packet = 2 * F(1, 10) + F(1, 5) / 2 - F(1, 2)
    sparse_dyadic = 2 * F(1, 5) - F(1, 2)
    assert packet == -F(1, 5)
    assert sparse_dyadic == -F(1, 10)
    assert 2 * F(1, 5) + F(1, 10) / 2 < F(1, 2)
    for depth in (64, 129, 256, 4096):
        for h in (1, 2, 7, depth):
            xi = F(1, 4 * depth)
            for root in {0, h - 1}:
                distance = cycle_distance(h * (F(root, h) + xi))
                assert depth * F(depth, h) ** 2 * distance**2 == depth**3 * xi**2
    return packet, sparse_dyadic


def main():
    euler, allowed = check_euler_and_crt()
    drivers, positions = check_quotient_drivers()
    grids = check_grid_and_discrepancy()
    packet, dyadic = check_scale_ledger()
    print(f"joined Euler/CRT configurations: {euler}; admissible class checks: {allowed}")
    print(f"quotient driver configurations: {drivers}; exact cap phases: {positions}")
    print(f"rotated progression interval checks: {grids}; g^2 normalization: exact")
    print(f"strict exponent ledger: passed; packet {packet}; sparse dyadic {dyadic}")


if __name__ == "__main__":
    main()
