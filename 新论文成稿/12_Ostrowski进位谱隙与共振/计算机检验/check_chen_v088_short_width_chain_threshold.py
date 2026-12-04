"""Rational checks for the separated-center frequency estimates."""

from fractions import Fraction
from itertools import product


def distance(value):
    fractional = value % 1
    return min(fractional, 1 - fractional)


def small_frequency_checks():
    tested = off_center = 0
    for base, length in product((43, 257, 1231), (16, 31, 48, 73)):
        midpoint = base + length // 2
        radius = Fraction(1, 8 * length)
        limit = int(midpoint * radius + 1)
        frequencies = {Fraction(k, 211 * midpoint) for k in range(-33, 34)}
        for label, extra in product(range(-limit, limit + 1), (-999, -321, -1, 0, 1, 321, 999)):
            frequency = (label + Fraction(extra, 2048)) / midpoint
            if abs(frequency) <= radius:
                frequencies.add(frequency)
        for stride in (1, 2, 4):
            retained = list(range(0, length // 4 + 1, stride))
            retained.extend(range(3 * length // 4, length, stride))
            for frequency in frequencies:
                if abs(frequency) > radius:
                    continue
                energy = sum(distance((base + i) * frequency)**2 for i in retained)
                scaled = length * distance(midpoint * frequency)**2 + length**3 * frequency**2
                assert 8192 * energy >= scaled
                label = round(midpoint * frequency)
                if label:
                    assert midpoint * abs(frequency) >= abs(label) - Fraction(1, 2)
                    off_center += 1
                tested += 1
    return tested, off_center


def large_frequency_checks():
    tested = 0
    for base, length, denominator in product((43, 257, 1231), (16, 31, 48), (53, 137, 659)):
        for p in range(1, denominator // 2 + 1):
            theta = Fraction(p, denominator)
            if theta < Fraction(1, 16 * length):
                continue
            h = min(length // 2, max(1, int(Fraction(1, 4) / theta)))
            assert Fraction(1, 2) >= h * theta >= min(length * theta, 1) / 8
            drivers = sum(distance((base + i) * theta) >= h * theta / 2 for i in range(length))
            assert 4 * drivers >= length - h
            tested += 1
    return tested


if __name__ == '__main__':
    small, off_center = small_frequency_checks()
    print(f'{small} rational small-frequency tests, including {off_center} noncentral island checks')
    print(f'{large_frequency_checks()} rational lag-driver tests')
