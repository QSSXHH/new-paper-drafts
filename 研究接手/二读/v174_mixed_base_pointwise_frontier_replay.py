"""Replay finite Fourier identities in the v174 resonance note."""

from cmath import exp, pi
from fractions import Fraction
from math import gcd, lcm


def phase(turns):
    return exp(2j * pi * turns)


def digit_sum(number, base):
    total = 0
    while number:
        number, digit = divmod(number, base)
        total += digit
    return total


def spectrum(values, shift=0):
    size = len(values)
    return [
        sum(value * phase(-(h + shift) * u / size) for u, value in enumerate(values))
        / size
        for h in range(size)
    ]


def digit_phase(base, length, theta):
    return [phase(theta * digit_sum(u, base)) for u in range(base**length)]


def test_block_identity():
    maximum_error = 0.0
    count = 0
    for base, low_length, high_length in [(2, 3, 4), (3, 2, 2), (4, 2, 1), (6, 1, 1)]:
        for theta in [0, Fraction(1, 900), Fraction(11, 23), Fraction(1, 2)]:
            low = digit_phase(base, low_length, theta)
            high = digit_phase(base, high_length, theta)
            direct = spectrum(digit_phase(base, low_length + high_length, theta))
            for h0, high_coeff in enumerate(spectrum(high)):
                shifted_low = spectrum(low, h0 / len(high))
                for h1, low_coeff in enumerate(shifted_low):
                    index = h0 + len(high) * h1
                    error = abs(direct[index] - high_coeff * low_coeff)
                    maximum_error = max(maximum_error, error)
                    count += 1
    assert maximum_error < 1e-11
    return count, maximum_error


def test_reflected_crt():
    count = 0
    for target in [38, 84, 105]:
        left = digit_phase(2, 3, Fraction(1, 2))
        right = digit_phase(3, 2, Fraction(2, 7))
        period = len(left) * len(right)
        direct = spectrum(
            [left[u % len(left)] * right[(target - u) % len(right)] for u in range(period)]
        )
        occupied = set()
        for h1, a1 in enumerate(spectrum(left)):
            for h2, a2 in enumerate(spectrum(right)):
                index = (h1 * len(right) - h2 * len(left)) % period
                assert index not in occupied
                occupied.add(index)
                assert abs(direct[index] - a1 * a2 * phase(h2 * target / len(right))) < 1e-11
                count += 1
        assert len(occupied) == period
    return count


def test_binary_band():
    bound = Fraction(1000, 1299) + Fraction(11, 175)
    assert Fraction(433, 250) ** 2 < 3
    assert bound < Fraction(5, 6)
    assert Fraction(6, 5) ** 4 > 2
    count = 0
    for length in range(2, 9):
        for theta in [Fraction(49, 100), Fraction(1, 2), Fraction(51, 100)]:
            coeffs = spectrum(digit_phase(2, length, theta))
            assert sum(map(abs, coeffs)) >= float(Fraction(6, 5) ** (length // 2))
            count += 1
    return count, bound


def test_lattice_factor():
    count = 0
    for b1, b2, target in [(2, 3, 120), (4, 6, 122), (3, 5, 126)]:
        m1, m2 = b1 - 1, b2 - 1
        modulus = b1 * b2 * lcm(m1, m2)
        for a in range(modulus):
            if gcd(a * (target - a), modulus) != 1:
                continue
            for k1 in range(m1):
                for k2 in range(m2):
                    lattice = sum(
                        phase(Fraction(j1 * (a - k1), m1) + Fraction(j2 * (target - a - k2), m2))
                        for j1 in range(m1)
                        for j2 in range(m2)
                    )
                    compatible = (a - k1) % m1 == 0 and (target - a - k2) % m2 == 0
                    assert abs(lattice - (m1 * m2 if compatible else 0)) < 1e-11
                    count += 1
    return count


def main():
    cases, max_error = test_block_identity()
    print(f"block coefficients: {cases}, maximum difference {max_error:.2e}")
    print(f"reflected CRT coefficients: {test_reflected_crt()}")
    cases, bound = test_binary_band()
    print(f"binary band: {cases} spectra, exact pair majorant {bound} < 5/6")
    print(f"lattice compatibility entries: {test_lattice_factor()}")


if __name__ == "__main__":
    main()
