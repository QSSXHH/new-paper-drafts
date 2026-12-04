"""Replay the local density identities for summing away sieve progressions."""

from fractions import Fraction
from math import gcd


PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)


def admissible_residues(target, modulus):
    return [value for value in range(modulus) if gcd(value * (target - value), modulus) == 1]


def phi(modulus):
    return sum(gcd(value, modulus) == 1 for value in range(modulus))


def mass(target, modulus):
    product = Fraction(1)
    for prime in PRIMES:
        if target % prime and modulus % prime:
            product *= Fraction(prime - 2, prime - 1)
    return product / phi(modulus)


def validate():
    outer_windows = 0
    cosets = 0
    inner_moduli = 0
    for target in range(2, 100, 2):
        for modulus in range(1, 46):
            original = admissible_residues(target, modulus)
            assert len(original) * mass(target, modulus) == mass(target, 1)
            inner_moduli += 1
            for prime in (7, 11, 19, 37):
                if gcd(modulus, prime) != 1:
                    continue
                omitted = 1 if target % prime == 0 else 2
                # Compute the joined mass from the actual product, independently
                # of the number of admissible refinements.
                joined_mass = mass(target, modulus * prime)
                for residue in original:
                    refined = sum(
                        gcd(b * (target - b), modulus * prime) == 1
                        for b in range(residue, modulus * prime, modulus)
                    )
                    assert refined == prime - omitted
                    assert refined * joined_mass == mass(target, modulus)
                    cosets += 1
                outer_windows += 1
    print(f"{inner_moduli:,} inner moduli, {outer_windows:,} refined windows, {cosets:,} exact CRT mass sums")


def validate_colour_fibres():
    comparisons = 0
    for target in range(2, 26, 2):
        for common_cap_factor in range(1, 14):
            for modulus in (common_cap_factor, 2 * common_cap_factor, 3 * common_cap_factor):
                allowed = admissible_residues(target, modulus)
                for first, second in ((1, 0), (0, 1), (1, 2), (2, 3), (3, 6)):
                    if gcd(gcd(first, second), common_cap_factor) != 1:
                        continue
                    divisor = gcd(second, common_cap_factor)
                    expected_residues = admissible_residues(target, divisor)
                    for digit in range(common_cap_factor):
                        required = (pow(first, -1, divisor) * digit) % divisor
                        pairs = sum(
                            (first * residue + second * sheet - digit) % common_cap_factor == 0
                            for residue in allowed for sheet in range(modulus)
                        )
                        fibre_count = len(allowed) // len(expected_residues) if required in expected_residues else 0
                        assert pairs == fibre_count * (modulus * divisor // common_cap_factor)
                        comparisons += 1
    print(f"{comparisons:,} exact ordinary-overlap colour fibres")


if __name__ == "__main__":
    validate()
    validate_colour_fibres()
