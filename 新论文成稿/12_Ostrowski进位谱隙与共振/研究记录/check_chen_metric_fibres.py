"""Exact checks of the finite-fibre Fourier energy and exponent costs."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd


def fibre_check(modulus, harmonic, phase_numerator, phase_denominator):
    """Compare both sides as coefficients in formal roots of unity."""
    order = modulus * phase_denominator
    weights = [int((5 * n + 1) % 4 != 0) * (1 + (n**2 + n) % 13)
               for n in range(modulus)]
    residues = defaultdict(list)
    for n, weight in enumerate(weights):
        residues[harmonic * n % modulus].append((n, weight))

    grouped = Counter()
    for entries in residues.values():
        assert len(entries) == gcd(modulus, harmonic)
        for n, a_n in entries:
            for m, a_m in entries:
                phase = harmonic * (n - m) * phase_numerator % order
                grouped[phase] += a_n * a_m

    # In the direct Fourier square, averaging the j-root of unity deletes
    # exactly the coefficients with nonzero j-frequency. The t-phase remains.
    direct = Counter()
    for n, a_n in enumerate(weights):
        for m, a_m in enumerate(weights):
            phase = harmonic * (n - m)
            if phase % modulus == 0:
                direct[phase * phase_numerator % order] += a_n * a_m
    assert grouped == direct
    assert sum(grouped.values()) <= gcd(modulus, harmonic) * sum(
        weight**2 for weight in weights
    )


def verify_exponent(threshold, grid_loss):
    for offset in range(1, 15):
        beta = threshold - Fraction(1, 10 + offset)
        slack = 1 - (2 + grid_loss) * beta
        rho = slack / 8
        sigma = slack / 8
        assert -1 + 2 * rho + sigma + (2 + grid_loss) * beta < 0
    assert (2 + grid_loss) * threshold == 1


def main():
    checks = 0
    for modulus in range(2, 39):
        for harmonic in range(1, 2 * modulus + 1):
            for numerator, denominator in [(0, 1), (1, 3), (3, 7)]:
                fibre_check(modulus, harmonic, numerator, denominator)
                checks += 1
    verify_exponent(Fraction(1, 2), grid_loss=0)
    verify_exponent(Fraction(1, 3), grid_loss=1)
    print(f"Exact conditional Fourier fibre checks: {checks}")
    print("Fixed-band threshold 1/2 and common-grid threshold 1/3 verified.")


if __name__ == "__main__":
    main()
