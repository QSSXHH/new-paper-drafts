"""Exact signed grid projections, a rare-colour obstruction and scale checks."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def subtract(left, right):
    return tuple(x - y for x, y in zip(left, right))


def root_sum(terms, modulus):
    """Coefficient vector at a primitive dyadic root, with X^(modulus/2)=-1."""
    assert modulus >= 2 and modulus & (modulus - 1) == 0
    half = modulus // 2
    result = [Fraction(0)] * half
    for exponent, coefficient in terms:
        residue = exponent % modulus
        if residue < half:
            result[residue] += coefficient
        else:
            result[residue - half] -= coefficient
    return tuple(result)


def check_all_orthogonality():
    total = 0
    for h in range(2, 19):
        grid = tuple(product(range(h), repeat=2))
        for a, b in grid:
            generator = gcd(a, b, h)
            actual = Counter((a * u + b * v) % h for u, v in grid)
            expected = {r: h * generator for r in range(0, h, generator)}
            assert actual == expected
            if generator == h:
                assert actual == {0: h**2}
            total += 1
    print(f"exact two-leg character fibres (including composite h): {total}")


def check_signed_near_inversion():
    data = (
        ((0, 1), (2, 0), Fraction(4, 7)),
        ((3, 1), (1, 0), Fraction(-5, 13)),
        ((8, 2), (2, 1), Fraction(7, 19)),
        ((3, 5), (0, 3), Fraction(-2, 11)),
        ((16, 1), (1, 0), Fraction(-8, 5)),
        ((1, 8), (0, 6), Fraction(2, 17)),
    )
    offsets = ((0, 0), (1, -5), (-6, 9), (10, 2))
    denominator = 32
    comparisons = 0
    for h in (2, 4, 8, 16):
        grid = tuple(product(range(h), repeat=2))
        for z in grid:
            for small_label in offsets:
                for restored in (False, True):
                    left_terms, right_terms = [], []
                    for digits, trimmed, mass in data:
                        full_difference = subtract(digits, z)
                        used_digits = digits if restored else trimmed
                        small_exponent = dot(small_label, subtract(used_digits, z))
                        left_terms.extend(
                            (small_exponent + (denominator // h)
                             * dot(grid_label, full_difference), mass)
                            for grid_label in grid
                        )
                        if all(value % h == 0 for value in full_difference):
                            right_terms.append((small_exponent, h**2 * mass))
                    assert root_sum(left_terms, denominator) == root_sum(
                        right_terms, denominator)
                    comparisons += 1
    true_projector = root_sum(((0, 1), (0, 1)), 2)
    trimmed_projector = root_sum(((0, 1), (1, 1)), 2)
    assert true_projector == (Fraction(2),)
    assert trimmed_projector == (Fraction(0),)
    print(f"signed near-integrand identities with exact and trimmed small phases: {comparisons}")
    print("true-grid versus trimmed-grid colour counterexample: verified")


def check_rare_colour():
    model_given_colour = (Fraction(1, 2), Fraction(1, 2))
    actual_given_colour = (Fraction(1, 4), Fraction(3, 4))
    weights = tuple(a - b for a, b in zip(actual_given_colour, model_given_colour))
    assert sum(weights) == 0
    exact_restored_error = abs(weights[0] - weights[1])
    assert exact_restored_error == Fraction(1, 2)
    for k in (8, 10, 12, 16):
        D = 1 << (8 * k)
        M = 1 << (6 * k)
        h = 1 << (4 * k)
        L = 1 << (12 * k)
        tau = 8 * k
        bad_exponent = 1 << (2 * k)
        assert L % h == 0 and L <= D * M
        assert Fraction(L**2, D**2 * M) == bad_exponent
        assert bad_exponent > 100 * tau
        assert Fraction(1, 4 * L**2) <= Fraction(tau, D**3)
        small_phase_budget = Fraction(tau, 1 << k)
        assert small_phase_budget**2 == Fraction(tau**2 * D**2 * M, D**3)
        assert small_phase_budget < exact_restored_error
        print(f"rare colour k={k}: actual error p/2 versus budget p*{small_phase_budget}")


def check_scales():
    F = Fraction
    tau = sigma = omitted = F(1, 10)
    budget = 3 * tau / 2 + min(omitted, (omitted + sigma) / 2) - F(1, 2)
    assert budget == F(-1, 4)
    assert budget + 2 == F(7, 4)
    for packet in (F(1, 10), F(1, 8), F(19, 100)):
        budget = (5 * packet - 1) / 2
        assert budget < 0 and packet < F(1, 2)
    print("signed-transfer exponents: linear h restores with D^-1/4")


if __name__ == "__main__":
    check_all_orthogonality()
    check_signed_near_inversion()
    check_rare_colour()
    check_scales()
    print("PASS exact projection and rare-colour budget checks")
