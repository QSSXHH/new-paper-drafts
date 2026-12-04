"""Exact checks of the quotient-cell inequalities and the signed kernels."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt
from random import Random


def sign(n):
    return (-1) ** n.bit_count()


def cell_projection_checks():
    rng = Random(20261204)
    seen = 0
    for quotient_count, width in product((3, 5, 8), (2, 4, 7)):
        for shape in (((-1, 0, 2), (3, 7, 2)), ((0,), (1,))):
            shifts, weights = shape
            total_weight = sum(weights)
            size = quotient_count * width
            rows = [[0] * size for _ in range(quotient_count)]
            for point in range(size):
                for shift, weight in zip(shifts, weights):
                    block = (point + shift) // width
                    if 0 <= block < quotient_count:
                        rows[block][point] += weight
            assert all(sum(row) <= width * total_weight for row in rows)
            assert all(sum(column) <= total_weight for column in zip(*rows))
            for _ in range(3):
                kernel = [[rng.randrange(-8, 9) for _ in range(size)] for _ in range(size)]
                entries = [
                    [
                        sum(
                            left[i] * right[j] * kernel[i][j]
                            for i, j in product(range(size), repeat=2)
                        )
                        for right in rows
                    ]
                    for left in rows
                ]
                entry_energy = sum(value * value for row in entries for value in row)
                cell_factor = size**2 * total_weight**4
                raw_energy = sum(value * value for row in kernel for value in row)
                assert quotient_count**2 * entry_energy <= cell_factor * raw_energy
                sums = [0] * (2 * quotient_count - 1)
                for j, k in product(range(quotient_count), repeat=2):
                    sums[j + k] += sign(j) * sign(k) * entries[j][k]
                assert sum(value * value for value in sums) <= quotient_count * entry_energy
                seen += 1
    return seen


def reflected_lattice_checks():
    output = []
    for modulus in (32, 64, 128, 256):
        units = tuple(range(1, modulus, 2))
        kernel = {
            (left, right): modulus // 2 * int((left + right) % modulus == 0)
            - modulus // 4 * int((left + right) % (modulus // 2) == 0)
            for left, right in product(units, repeat=2)
        }
        assert sum(kernel.values()) == 0
        assert all(sum(kernel[left, right] for right in units) == 0 for left in units)
        energy = sum(value * value for value in kernel.values())
        assert 16 * energy == modulus**3
        width = modulus // 8
        short_sum = sum(
            value
            for (left, right), value in kernel.items()
            if left < width and right >= modulus - width
        )
        assert short_sum == modulus * width // 8
        output.append((modulus, energy, short_sum))
    return output


def signed_packet_checks():
    baseline = Counter({height: 3 for height in range(-31, 32)})
    change = {17: 1, -17: 1, 29: -1, -29: -1}
    augmented = baseline.copy()
    decreased = baseline.copy()
    augmented.update(change)
    decreased.subtract(change)
    assert min(augmented.values()) > 0 and min(decreased.values()) > 0
    assert sum(augmented.values()) == sum(decreased.values()) == sum(baseline.values())
    output = []
    for modulus in (32, 64, 128, 256):
        parity_count = modulus // 8
        signed = {
            (i, j): parity_count // 2 * (augmented[i] * augmented[j] + decreased[i] * decreased[j])
            - parity_count * baseline[i] * baseline[j]
            for i, j in product(baseline, repeat=2)
        }
        assert all(
            value == parity_count * change.get(i, 0) * change.get(j, 0)
            for (i, j), value in signed.items()
        )
        far = {
            (i, j): value
            for (i, j), value in signed.items()
            if value and min(abs(i - j), abs(i + j), abs(i), abs(j)) > 8
        }
        assert len(far) == 8
        assert abs(far[17, 29]) == parity_count
        assert sum(abs(value) for value in far.values()) == modulus
        output.append((modulus, len(far), abs(far[17, 29])))
    return output


def odd_primes(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit - 1) + 1):
        if sieve[p]:
            start = p * p
            sieve[start:limit:p] = b"\x00" * ((limit - 1 - start) // p + 1)
    return tuple(p for p in range(3, limit, 2) if sieve[p])


def centered_prime_cell_checks():
    checked = 0
    for modulus, lower in ((32, 8), (64, 16), (128, 16)):
        primes = odd_primes(10 * modulus)
        prime_set = set(primes)
        rows = [tuple(p for p in primes if p // modulus == j) for j in range(10)]
        cell_count = {
            d: [
                [sum((p + q) % d == 0 for p, q in product(left, right)) for right in rows]
                for left in rows
            ]
            for d in (lower, modulus)
        }
        high_factor, low_factor = modulus // 2, lower // 2
        digits = modulus.bit_length() - 1
        for n in range(4, 9):
            difference = [
                high_factor * cell_count[modulus][j][n - j]
                - low_factor * cell_count[lower][j][n - j]
                for j in range(n + 1)
            ]
            weights = [sign(j) * sign(n - j) for j in range(n + 1)]
            mean = Fraction(sum(difference), n + 1)
            centered = [value - mean for value in difference]
            assert sum(centered) == 0
            assert sum(value * value for value in centered) <= sum(
                value * value for value in difference
            )
            carried = (-1) ** (digits + 1)
            weighted_high = sum(weight * value for weight, value in zip(weights, centered))
            weighted_high += mean * sum(weights)
            weighted_low = low_factor * sum(
                weight * cell_count[lower][j][n - j] for j, weight in enumerate(weights)
            )
            actual = carried * Fraction(weighted_low + weighted_high, high_factor)
            target = modulus * (n + 1)
            direct = sum(sign(p) * sign(target - p) for p in primes if target - p in prime_set)
            assert actual == direct
            checked += 1
    return checked


def power_margins():
    s, a, theta = Fraction(1, 50), Fraction(1, 5), Fraction(18, 25)
    old = a + s - (1 - theta) / 2
    new = (a + 2 * s - 1 + theta) / 2
    assert new < 0 < old
    mixed = Fraction(7, 9) + Fraction(30, 13) * Fraction(2, 9)
    mixed += Fraction(13, 25) + Fraction(1, 6) - 2
    assert mixed < 0
    epsilon, xi = Fraction(1, 1000), Fraction(19, 20)
    grh = (xi - 1) * theta + 2 * epsilon
    assert grh < 0 and xi > Fraction(3, 2) - 1 / (2 * theta)
    return tuple(str(gap) for gap in (old, new, mixed, grh))


if __name__ == "__main__":
    print("Exact quotient-cell and antidiagonal inequalities:", cell_projection_checks())
    print("Primitive lattice (modulus, fine energy, short-rectangle sum):", reflected_lattice_checks())
    print("Signed packets (modulus, far nonzero windows, discrepancy):", signed_packet_checks())
    print("Centered cell, low term, and carry checks on true primes:", centered_prime_cell_checks())
    print("Old, new, mixed, and conditional exponent errors:", power_margins())
