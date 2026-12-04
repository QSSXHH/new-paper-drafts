"""Exact checks for lifted prime packets and signed difference bands."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, lcm


FIELD = 65537
GENERATOR = 3


def root(length):
    assert (FIELD - 1) % length == 0
    return pow(GENERATOR, (FIELD - 1) // length, FIELD)


def tm(word):
    return (-1) ** word.bit_count()


def odd_primes(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit - 1) + 1):
        if sieve[p]:
            start = p * p
            sieve[start:limit:p] = b"\x00" * ((limit - 1 - start) // p + 1)
    return tuple(p for p in range(3, limit, 2) if sieve[p])


def packet(modulus, base, vertical, horizontal):
    modes = tuple(
        (base + lane * (modulus // vertical) + step) % modulus
        for lane, step in product(range(vertical), range(horizontal))
    )
    assert len(set(modes)) == vertical * horizontal
    return modes


def lifted_prime_checks():
    mode_count = row_count = 0
    for modulus in (32, 64):
        primes = odd_primes(8 * modulus)
        physical_order = modulus * 16
        physical_root = root(physical_order)
        step_root = root(16)
        lower_root = root(modulus)
        for vertical, horizontal, shift, beta in product((1, 2, 4), (2, 3), (0, 7), (1, 9)):
            modes = packet(modulus, modulus - 2, vertical, horizontal)
            for mode in modes:
                direct = sum(
                    tm(p // modulus)
                    * pow(physical_root, shift * p, FIELD)
                    * pow(step_root, beta * (p // modulus), FIELD)
                    * pow(lower_root, mode * p, FIELD)
                    for p in primes
                ) % FIELD
                folded = 0
                for p in primes:
                    quotient, low = divmod(p, modulus)
                    folded += (
                        tm(quotient)
                        * pow(step_root, (beta + shift) * quotient, FIELD)
                        * pow(physical_root, shift * low, FIELD)
                        * pow(lower_root, mode * low, FIELD)
                    )
                assert direct == folded % FIELD
                mode_count += 1

            for lane_start in range(horizontal):
                mode0 = (modulus - 2 + lane_start) % modulus
                residue_plus = [0] * vertical
                residue_minus = [0] * vertical
                for p in primes:
                    exponent = shift * p + beta * (p // modulus) * modulus + 16 * mode0 * p
                    residue_plus[p % vertical] += tm(p // modulus) * pow(physical_root, exponent, FIELD)
                    residue_minus[p % vertical] += tm(p // modulus) * pow(physical_root, -exponent, FIELD)
                left = 0
                for lane in range(vertical):
                    factor = root(vertical)
                    left += sum(value * pow(factor, lane * a, FIELD) for a, value in enumerate(residue_plus)) * sum(
                        value * pow(factor, -lane * a, FIELD) for a, value in enumerate(residue_minus)
                    )
                right = vertical * sum(a * b for a, b in zip(residue_plus, residue_minus))
                assert (left - right) % FIELD == 0
                row_count += 1
    return mode_count, row_count


def smoothing_checks():
    length = 32
    cuts = (
        (Fraction(-5, 4), Fraction(-1, 4), Fraction(2, 5)),
        (Fraction(-1, 4), Fraction(1, 2), Fraction(1, 5)),
        (Fraction(1, 2), Fraction(3, 2), Fraction(2, 5)),
    )
    base = [tm(k // 4) * ((k // 4) % 3 + 1) for k in range(length)]
    pieces = []
    masses = Counter()
    for lower, upper, total in cuts:
        for shift in range(-2, 4):
            left = max(lower, shift - 1)
            right = min(upper, shift)
            if left < right:
                mass = total * (right - left) / (upper - lower)
                pieces.append(((left + right) / 2, mass))
                masses[shift] += mass
    assert sum(masses.values()) == 1
    for sample in range(length):
        direct = sum(mass * base[(sample - midpoint).__floor__() % length] for midpoint, mass in pieces)
        by_convolution = sum(mass * base[(sample - shift) % length] for shift, mass in masses.items())
        assert direct == by_convolution
    return length


def unit_reduction_checks():
    count = 0
    for coarse, denominator in product((1, 2, 4, 8, 16), (3, 5, 12, 15, 20)):
        common = lcm(coarse, denominator)
        units = [c for c in range(common) if gcd(c, common) == 1]
        grouped = Counter(c % coarse for c in units)
        coarse_units = sum(gcd(a, coarse) == 1 for a in range(coarse))
        assert len(grouped) == coarse_units
        assert len(set(grouped.values())) == 1
        assert grouped[next(iter(grouped))] * coarse_units == len(units)
        count += 1
    return count


def restricted_band_checks():
    modulus = 16
    upper_cells = 6
    beta_count = 16
    beta_root = root(beta_count)
    lower_root = root(modulus)
    rows = [[] for _ in range(upper_cells)]
    for p in odd_primes(modulus * upper_cells):
        rows[p // modulus].append(p % modulus)
    values = [
        [tm(j) * sum(pow(lower_root, m * a, FIELD) for a in row) % FIELD for j, row in enumerate(rows)]
        for m in range(modulus)
    ]
    coefficients = []
    fourier = []
    for row in values:
        coefficient = [0] * (2 * upper_cells - 1)
        for j, k in product(range(upper_cells), repeat=2):
            coefficient[j + k] += row[j] * row[k]
        coefficients.append([value % FIELD for value in coefficient])
        fourier.append([
            sum(value * pow(beta_root, beta * j, FIELD) for j, value in enumerate(row)) ** 2 % FIELD
            for beta in range(beta_count)
        ])

    checked = 0
    inverse = pow(beta_count, -1, FIELD)
    for retained_terms, differences in product((range(2, 7), range(4, 10)), (packet(16, 1, 4, 2), packet(16, 0, 2, 3))):
        kernel = [sum(pow(beta_root, shift * n, FIELD) for n in retained_terms) for shift in range(beta_count)]
        projected = [
            [
                inverse * sum(kernel[(beta - gamma) % beta_count] * row[gamma] for gamma in range(beta_count)) % FIELD
                for beta in range(beta_count)
            ]
            for row in fourier
        ]
        for mode, distance in product(range(modulus), differences):
            other = (mode + distance) % modulus
            conjugate_mode = -other % modulus
            inverse_fourier = inverse * sum(
                projected[mode][beta] * fourier[conjugate_mode][-beta % beta_count]
                for beta in range(beta_count)
            )
            direct = sum(coefficients[mode][n] * coefficients[conjugate_mode][n] for n in retained_terms)
            assert (inverse_fourier - direct) % FIELD == 0
            checked += 1
    return checked


def exponent_checks():
    assert 14**2 * 2 > 12**2
    major_bound = Fraction(4, 5) + Fraction(1, 18)
    assert major_bound < Fraction(6, 7)
    assert Fraction(2, 5) + Fraction(1, 18) < 2 * (1 - Fraction(253, 347))
    return str(Fraction(6, 7) - major_bound)


if __name__ == "__main__":
    print("True-prime lifted modes and subgroup Parseval:", lifted_prime_checks())
    print("Periodic mollifier sampling identities:", smoothing_checks())
    print("Unit reduction and equal row counts:", unit_reduction_checks())
    print("Signed target-projected band terms:", restricted_band_checks())
    print("Rational density margin:", exponent_checks())
