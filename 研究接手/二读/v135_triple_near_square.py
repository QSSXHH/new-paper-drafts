"""Exact checks for the one-leg completion, sparse count, and v135 parameters."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt


def polynomial_division(poly, monic):
    remainder = list(poly)
    degree = len(monic) - 1
    quotient = [0] * (len(remainder) - degree)
    for power in range(len(remainder) - 1, degree - 1, -1):
        lead = remainder[power]
        quotient[power - degree] = lead
        for coefficient_power, coefficient in enumerate(monic):
            remainder[power - degree + coefficient_power] -= lead * coefficient
    return quotient, remainder[:degree]


@cache
def cyclotomic(modulus):
    remaining = [-1] + [0] * (modulus - 1) + [1]
    for divisor in range(1, modulus):
        if modulus % divisor == 0:
            remaining, remainder = polynomial_division(remaining, cyclotomic(divisor))
            assert not any(remainder)
    return tuple(remaining)


def root_sum_remainder(histogram, modulus):
    polynomial = [histogram.get(i, 0) for i in range(modulus)]
    _, remainder = polynomial_division(polynomial, cyclotomic(modulus))
    return tuple(remainder)


def check_exact_grouping(prime, quotient, common, modulus):
    original_denominator = common * modulus
    products = Counter()
    original_pairs = []
    cases = 0
    for d, mode in product(range(-8, 9), range(-24, 25)):
        if d == 0 or mode == 0:
            continue
        numerator = d * mode
        active = gcd(numerator, original_denominator) == common
        reduced = numerator % common == 0 and gcd(numerator // common, modulus) == 1
        assert active == reduced
        cases += 1
        if not active:
            continue
        weight = (2 * d + 1) * (1 + mode % 7) * (prime * (mode % prime == 0) - 1)
        products[numerator // common] += weight
        original_pairs.append((d, mode, weight))

    inverse = next(pow(b, -1, original_denominator)
                   for b in range(3, original_denominator) if gcd(b, original_denominator) == 1)
    raw = Counter()
    for d, mode, weight in original_pairs:
        phase = (quotient // prime) * d * mode * inverse % original_denominator
        assert phase % common == 0
        raw[(phase // common) % modulus] += weight
    grouped = Counter()
    for value, weight in products.items():
        grouped[((quotient // prime) * value * inverse) % modulus] += weight
    assert raw == grouped
    return products, cases


def check_one_leg_poisson(prime, quotient, common, modulus):
    beta, gcd_checks = check_exact_grouping(prime, quotient, common, modulus)
    assert beta and all(gcd(n, modulus) == 1 for n in beta)

    beta_by_residue = Counter()
    for n, weight in beta.items():
        beta_by_residue[n % modulus] += weight
    coefficients = [next(a for a in range(start, modulus) if gcd(a, modulus) == 1)
                    for start in [2, 5, 7]]
    multiplier = (quotient // prime) * pow(coefficients[0] * coefficients[1] * coefficients[2],
                                           -1, modulus) % modulus
    assert gcd(multiplier, modulus) == 1

    weight_first_leg = {a: (a * a + 3) % 17 - 8 for a in range(modulus)
                        if a % 4 in (0, 1)}
    units = [(a, pow(a, -1, modulus)) for a in range(modulus) if gcd(a, modulus) == 1]
    lhs = Counter()
    for a, inverse in units:
        for n, b in beta_by_residue.items():
            lhs[multiplier * n * inverse % modulus] += modulus * weight_first_leg.get(a, 0) * b

    rhs = Counter()
    for j in range(modulus):
        for n, b in beta_by_residue.items():
            complete = Counter((j * a + multiplier * n * inverse) % modulus for a, inverse in units)
            for exponent, multiplicity in complete.items():
                for physical_first, weight in weight_first_leg.items():
                    rhs[(exponent - j * physical_first) % modulus] += multiplicity * weight * b
    assert root_sum_remainder(lhs, modulus) == root_sum_remainder(rhs, modulus)
    return gcd_checks, len(beta), sum(value != 0 for value in lhs.values())


def check_sparse_moduli():
    checks = 0
    for scale, common, cofactor_cap in product([1000, 2000, 5000, 10000], [1, 2, 5, 7], [2, 3, 8]):
        max_modulus = 2 * scale // common
        min_modulus = scale // common
        moduli = {
            cofactor * square_root * square_root
            for cofactor in range(1, cofactor_cap + 1)
            for square_root in range(2, isqrt(max_modulus // cofactor) + 1)
            if min_modulus <= cofactor * square_root * square_root
        }
        estimated_count = sum(isqrt(max_modulus // cofactor) for cofactor in range(1, cofactor_cap + 1))
        assert len(moduli) <= estimated_count
        assert estimated_count**2 <= 4 * max_modulus * cofactor_cap
        checks += 1
    return checks


def check_exponents():
    rho = Fraction(1, 50)
    mu = Fraction(11, 500)
    decay_cut = Fraction(1, 1000)
    previous_a = Fraction(41, 80)
    assert Fraction(1, 99) + rho / 2 + decay_cut < mu
    assert Fraction(1, 2) + Fraction(1, 99) + decay_cut < previous_a
    assert Fraction(1, 2) + mu < 1 - rho
    bracket = [
        -(1 - rho) / 32 + mu / 8,
        -(1 - rho) / 32 + 5 * mu / 16,
        -(1 - rho) / 18 + 2 * mu / 3,
    ]
    assert bracket == [Fraction(-223, 8000), Fraction(-19, 800), Fraction(-179, 4500)]
    assert max(bracket) < -Fraction(23, 1000)

    results = []
    for zeta, saving in [(Fraction(1, 200), Fraction(1, 100)), (Fraction(3, 200), Fraction(1, 500))]:
        small_r = zeta - Fraction(23, 1000) + Fraction(1, 198)
        large_r = previous_a - Fraction(1, 2) + zeta - 3 * rho / 2
        assert max(small_r, large_r) < -saving
        results.append((zeta, small_r, large_r))

    higher_powers = previous_a - Fraction(2, 3) + Fraction(2, 3) * Fraction(3, 100)
    assert higher_powers == -Fraction(161, 1200)
    assert Fraction(5, 2) + 3 - 3 > 1  # Maynard 20.3 in the equal-leg example.
    return bracket, results, higher_powers


def main():
    inputs = [(2, 128, 3, 25), (2, 256, 5, 49), (2, 512, 9, 75),
              (3, 243, 2, 25), (3, 729, 5, 49), (3, 729, 7, 50)]
    for prime, quotient, common, modulus in inputs:
        checks, folded, nonzero = check_one_leg_poisson(prime, quotient, common, modulus)
        print(f"p={prime} r={common} q={modulus}: {checks} gcd tests, "
              f"{folded} grouped numerators, {nonzero} nonzero direct phases")
    print(f"Sparse modulus counts: {check_sparse_moduli()} cases")
    bracket, results, higher_powers = check_exponents()
    print("Blomer–Pascadi bracket:", ", ".join(map(str, bracket)))
    for zeta, small_r, large_r in results:
        print(f"zeta={zeta}: small-r exponent {small_r}, large-r exponent {large_r}")
    print("Higher prime powers:", higher_powers)


if __name__ == "__main__":
    main()
