"""Finite checks for v133_triple_physical.md using integer or rational arithmetic."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, lcm, prod


def divisors(n):
    small = [d for d in range(1, isqrt(n) + 1) if n % d == 0]
    return small + [n // d for d in reversed(small) if d * d != n]


def mobius(n):
    sign = 1
    for prime in range(2, isqrt(n) + 1):
        if n % prime:
            continue
        n //= prime
        if n % prime == 0:
            return 0
        sign = -sign
    return -sign if n > 1 else sign


def ramanujan(modulus, shift):
    return sum(d * mobius(modulus // d) for d in divisors(gcd(modulus, shift)))


def rho(modulus):
    count = sum(gcd(a, modulus) for a in range(modulus))
    return Fraction(count, modulus * modulus)


def canonical_powers(coefficients, prime, order):
    """Reduce powers of a primitive prime-power root modulo its cyclotomic polynomial."""
    step = order // prime
    degree = order - step
    reduced = Counter()
    for exponent, weight in coefficients.items():
        exponent %= order
        if exponent < degree:
            reduced[exponent] += weight
        else:
            base = exponent % step
            for lift in range(prime - 1):
                reduced[base + lift * step] -= weight
    return {exponent: weight for exponent, weight in reduced.items() if weight}


def weighted_products(legs, prime):
    result = Counter()
    for terms in product(*legs):
        number = prod(index for index, _ in terms)
        if number % prime:
            result[number] += prod(weight for _, weight in terms)
    return result


def check_fixed_quotients(prime, period, physical, block, multiplier, legs):
    high = period // physical
    complement = high // block
    quotient = period // block
    order = prime * period
    assert quotient == physical * complement
    assert gcd(multiplier, period) == 1

    coefficients = weighted_products(legs, prime)
    assert all(8 * multiplier * m < period for m in coefficients)
    differences = Counter()
    for (m, weight), (n, other_weight) in product(coefficients.items(), repeat=2):
        differences[m - n] += weight * other_weight
    physical_shifts = {delta // quotient: value for delta, value in differences.items()
                       if delta % quotient == 0}
    assert any(h and value for h, value in physical_shifts.items())

    pairs = weighted_products(legs[:2], prime)
    third = dict(legs[2])
    for shift in physical_shifts:
        if not shift:
            continue
        total = 0
        for (x, ax), (y, ay) in product(pairs.items(), repeat=2):
            common = gcd(x, y)
            if shift % common:
                continue
            left, right = x // common, y // common
            scaled_shift = shift // common
            residue = quotient * scaled_shift * pow(left, -1, right) % right
            for c, wc in third.items():
                if c % prime == 0 or c % right != residue:
                    continue
                result, remainder = divmod(left * c - quotient * scaled_shift, right)
                assert remainder == 0 and result % prime
                total += ax * ay * wc * third.get(result, 0)
        assert total == physical_shifts[shift]

    alpha_numerator = 1
    for fixed_class in range(block):
        direct = Counter()
        shifted = Counter()
        for j in range(fixed_class, high, block):
            for lift in range(physical):
                frequency = j + lift * high
                for delta, value in differences.items():
                    phase = multiplier * delta * (alpha_numerator + prime * frequency)
                    direct[phase % order] += value
        for h, value in physical_shifts.items():
            phase = multiplier * quotient * h * (alpha_numerator + prime * fixed_class)
            shifted[phase % order] += quotient * value
        assert canonical_powers(direct, prime, order) == canonical_powers(shifted, prime, order)
    return block, sum(h != 0 and value != 0 for h, value in physical_shifts.items())


def check_poisson_unit_kernel(prime, quotient):
    cases = 0
    for right in range(1, 24):
        if right % prime == 0:
            continue
        modulus = prime * right
        for left in range(1, right + 3):
            if gcd(left, right) != 1 or left % prime == 0:
                continue
            inverse = pow(left, -1, right)
            for displacement in range(-4, 5):
                residue = quotient * displacement * inverse % right
                zero_lift = prime * ((quotient // prime) * displacement * inverse % right)
                assert zero_lift % right == residue
                row = [c for c in range(residue, modulus, right) if c % prime]
                for mode in range(modulus):
                    phases = Counter(mode * c % modulus for c in row)
                    reference = mode * zero_lift % modulus
                    if mode % prime == 0:
                        assert phases == Counter({reference: prime - 1})
                    else:
                        assert phases == Counter((reference + j * right) % modulus
                                                 for j in range(1, prime))
                    cases += 1
    return cases


def check_model(prime, quotient, cutoff):
    unit = Fraction(prime - 1, prime)
    moduli = [q for q in range(1, cutoff + 1) if q % prime]
    coefficient_checks = 0
    for q in moduli:
        for m in range(prime * q):
            shifted_centres = unit**3 * (ramanujan(q, m) -
                                          Fraction(ramanujan(prime * q, m), prime - 1))
            inverse_coefficient = unit**2 * (m % prime != 0) * ramanujan(q, m)
            assert shifted_centres == inverse_coefficient
            coefficient_checks += 1

    ramanujan_periods = {q: [ramanujan(q, j) for j in range(q)] for q in moduli}
    pair_checks = 0
    for q, other in product(moduli, repeat=2):
        cycle = lcm(prime, q, other)
        for shift in range(-3, 4):
            total = sum(ramanujan_periods[q][m % q] *
                        ramanujan_periods[other][(m - quotient * shift) % other]
                        for m in range(cycle) if m % prime)
            expected = unit * (q == other) * ramanujan(q, quotient * shift)
            assert Fraction(total, cycle) == expected
            pair_checks += 1

    for shift in range(1, 4 * cutoff + 1):
        ramanujan_sum = sum(rho(q)**2 * ramanujan(q, quotient * shift) for q in moduli)
        gcd_sum = sum(g * mobius(q // g) * rho(q)**2
                      for g in divisors(shift) for q in moduli if q % g == 0)
        assert ramanujan_sum == gcd_sum
    return coefficient_checks, pair_checks, 4 * cutoff


def check_exponents():
    v, a, theta = Fraction(151, 100), Fraction(1, 12), Fraction(7, 64)
    powers = [
        a + (v + a) / 2 - 1,
        a + (v + a) / 16 - (1 - 2 * theta) / 4,
        a - Fraction(1, 12) - a / 3,
        a + (v - 4 - 7 * a) / 32,
        a - (1 - 2 * theta) / (12 - 28 * theta) - a * (2 - 7 * theta) / (6 - 14 * theta),
        a + (v - 4 * (1 - 2 * theta) - (7 - 56 * theta) * a) / (16 * (2 - 7 * theta)),
        a - Fraction(3, 28) - a * (2 - 7 * theta) / (14 - 28 * theta),
        a + (3 * v + (56 * theta - 5) * a - 12 * (1 - 2 * theta)) / (16 * (5 - 14 * theta)),
    ]
    assert max(powers) == Fraction(-101, 47400) < Fraction(-1, 500)
    beta = Fraction(1, 200)
    assert v * (Fraction(2, 3) - beta) > 1 - beta
    assert 1 - Fraction(3, 4) - beta > Fraction(2, 3) / 10
    return powers


def main():
    cases = [
        (2, 2048, 8, 128, 3, [[(1, 2), (3, -1)], [(1, 1), (3, 2), (5, 1)],
                              [(1, 1), (3, -2), (5, 3)]]),
        (3, 2187, 9, 81, 2, [[(1, 1), (2, 1)], [(1, 2), (2, 3), (5, 1), (7, 1)],
                            [(1, -1), (2, 5), (4, 2), (5, 1)]]),
    ]
    for prime, period, physical, block, multiplier, legs in cases:
        quotient = period // block
        classes, shifts = check_fixed_quotients(prime, period, physical, block, multiplier, legs)
        kernels = check_poisson_unit_kernel(prime, quotient)
        coefficients, orthogonality, euler = check_model(prime, quotient, 29)
        print(f"p={prime}: {classes} fixed classes, {shifts} nonzero physical shifts, "
              f"{kernels} unit-kernel checks")
        print(f"p={prime}: {coefficients} inverse coefficients, {orthogonality} quotient correlations, "
              f"{euler} Euler rearrangements")
    print("Pascadi exponents:", ", ".join(map(str, check_exponents())))


if __name__ == "__main__":
    main()
