"""Exact reflected-character checks and finite prime row comparisons."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import isqrt, sqrt
from random import Random


FIELD = 65537
GENERATOR = 3


def characters(modulus):
    order = modulus // 4
    root = pow(GENERATOR, (FIELD - 1) // order, FIELD)
    coordinates = [
        (((-1) ** sign) * pow(5, exponent, modulus) % modulus, sign, exponent)
        for sign, exponent in product(range(2), range(order))
    ]
    assert len({entry[0] for entry in coordinates}) == modulus // 2
    for sign, frequency in product(range(2), range(order)):
        yield sign, frequency, {
            a: (-1) ** (sign * residue_sign) * pow(root, exponent * frequency % order, FIELD) % FIELD
            for a, residue_sign, exponent in coordinates
        }


def check_primitive_projection():
    count = 0
    for modulus in (8, 16, 32, 64, 128):
        units = tuple(range(1, modulus, 2))
        basis = list(characters(modulus))
        for angle in range(6):
            row = {a: (a * a + 3 * a * angle + (a % 5) * angle * angle) % FIELD for a in units}
            delta = {a: row[a] - row[(a + modulus // 2) % modulus] for a in units}
            reflected = sum(delta[a] * delta[-a % modulus] for a in units) * pow(4, -1, FIELD) % FIELD
            from_characters = 0
            for sign, frequency, character in basis:
                if frequency % 2 == 0:
                    continue
                first = sum(character[a] * row[a] for a in units)
                second = sum(pow(character[a], -1, FIELD) * row[a] for a in units)
                from_characters += (-1) ** sign * first * second
            from_characters = from_characters * pow(modulus // 2, -1, FIELD) % FIELD
            assert from_characters == reflected
            count += 1
    return count


def reflected_profile(modulus, seed):
    signs = Random(seed)
    profile = {}
    for a in range(1, modulus, 2):
        if a in profile:
            continue
        sign = signs.choice((-1, 1))
        profile[a] = profile[-a % modulus] = sign
        profile[(a + modulus // 2) % modulus] = profile[(-a + modulus // 2) % modulus] = -sign
    return profile


def check_pure_top_proxy():
    count = 0
    for modulus in (32, 64, 128, 256):
        profile = reflected_profile(modulus, seed=20261204)
        assert sum(profile.values()) == 0
        for a, value in profile.items():
            assert profile[-a % modulus] == value
            assert profile[(a + modulus // 2) % modulus] == -value
        nonzero = 0
        for sign, frequency, character in characters(modulus):
            coefficient = sum(character[a] * value for a, value in profile.items()) % FIELD
            if coefficient:
                assert sign == 0 and frequency % 2 == 1
                nonzero += 1
            count += 1
        assert nonzero > 0
        for quotient in (8, 16, 64):
            triangle_energy = sum(
                min(k + 1, 2 * quotient - 1 - k) ** 2 for k in range(2 * quotient - 1)
            )
            assert 3 * triangle_energy == 2 * quotient**3 + quotient
    return count


def zero_height_exponent(real_part):
    if real_part <= Fraction(1, 2):
        return 2 - 2 * real_part
    return max(Fraction(13, 15), (4 - 2 * real_part) / 3, 2 * real_part - Fraction(2, 3))


def check_density_curve():
    values = []
    for real_part in (Fraction(2, 5), Fraction(1, 2), Fraction(3, 5), Fraction(7, 10),
                      Fraction(3, 4), Fraction(4, 5), Fraction(5, 6), Fraction(7, 8)):
        threshold = zero_height_exponent(real_part)
        if real_part > Fraction(1, 2):
            density = min(Fraction(30, 13), 3 / (2 - real_part), 3 / (3 * real_part - 1))
            assert density * threshold == 2
        values.append((str(real_part), str(threshold)))
    return values


def odd_primes(limit):
    sieve = bytearray(b'\x01') * limit
    sieve[0:2] = b'\x00\x00'
    for prime in range(2, isqrt(limit - 1) + 1):
        if sieve[prime]:
            start = prime * prime
            count = (limit - 1 - start) // prime + 1
            sieve[start:limit:prime] = b'\x00' * count
    return [n for n in range(3, limit, 2) if sieve[n]]


def quotient_rows(primes, original_modulus, row_modulus, signed):
    rows = [defaultdict(int) for _ in range(row_modulus)]
    for p in primes:
        quotient = p // original_modulus
        rows[p % row_modulus][quotient] += (-1) ** quotient.bit_count() if signed else 1
    return rows


def row_convolution(rows, window):
    modulus = len(rows)
    low, high = window
    result = [0] * (high - low)
    packed = [tuple((k, value) for k, value in row.items() if value) for row in rows]
    for a in range(1, modulus, 2):
        for k, left in packed[a]:
            for j, right in packed[-a % modulus]:
                if low <= k + j < high:
                    result[k + j - low] += left * right
    return result


def row_differences(rows):
    modulus = len(rows)
    half = modulus // 2
    output = [defaultdict(int) for _ in range(modulus)]
    for a in range(1, modulus, 2):
        for k, value in rows[a].items():
            output[a][k] += value
        for k, value in rows[(a + half) % modulus].items():
            output[a][k] -= value
    return output


def finite_prime_projection(length, h):
    scale, original = 2**length, 2**h
    quotient = scale // original
    window = quotient - 1, 3 * quotient // 2 - 1
    primes = odd_primes(scale)
    ordinary = row_convolution(quotient_rows(primes, original, original, signed=False), window)
    signed = {}
    for level in range(h - 4, h + 1):
        modulus = 2**level
        rows = quotient_rows(primes, original, modulus, signed=True)
        signed[modulus] = row_convolution(rows, window)
        if modulus == original:
            difference = row_convolution(row_differences(rows), window)
            assert difference == [4 * full - 2 * half for full, half in zip(signed[original], signed[original // 2])]
    ordinary_energy = sum(value * value for value in ordinary)
    bottom = original // 16
    restored = [2 * bottom * value for value in signed[bottom]]
    components = []
    for level in range(h - 3, h + 1):
        modulus = 2**level
        component = [modulus * (2 * upper - lower) for upper, lower in zip(signed[modulus], signed[modulus // 2])]
        restored = [total + value for total, value in zip(restored, component)]
        relative_rms = sqrt(sum(value**2 for value in component) / ordinary_energy) / (2 * original)
        components.append((level, round(relative_rms, 6)))
    assert restored == [2 * original * value for value in signed[original]]
    full_rms = sqrt(sum(value**2 for value in signed[original]) / ordinary_energy)
    return length, h, len(ordinary), round(full_rms, 6), components


if __name__ == '__main__':
    print('Exact primitive reflection checks:', check_primitive_projection())
    print('Exact top-even primitive support checks:', check_pure_top_proxy())
    print('Zero real part and height exponent:', check_density_curve())
    print('Finite true-prime RMS relative to the ordinary count (unweighted):')
    print(finite_prime_projection(18, 13))
    print(finite_prime_projection(20, 14))
