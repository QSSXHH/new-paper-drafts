"""Finite algebra checks for the rank-three Fourier sieve and dense modulus pairs."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt, lcm, prod

from v134_triple_main_band import kernel_histogram
from v135_triple_near_square import root_sum_remainder


@cache
def prime_powers(modulus):
    factors = []
    remaining = modulus
    prime = 2
    while prime * prime <= remaining:
        if remaining % prime == 0:
            power = 1
            while remaining % prime == 0:
                remaining //= prime
                power *= prime
            factors.append((prime, power))
        prime += 1
    if remaining > 1:
        factors.append((remaining, remaining))
    return factors


@cache
def unit_inverses(modulus):
    return [(x, pow(x, -1, modulus)) for x in range(modulus) if gcd(x, modulus) == 1]


@cache
def kl3_histogram(modulus, coefficient, argument):
    return Counter((x + y + coefficient * argument * x_inv * y_inv) % modulus
                   for (x, x_inv), (y, y_inv) in product(unit_inverses(modulus), repeat=2))


def kl2_histogram(modulus, argument):
    return Counter((x + argument * inverse) % modulus for x, inverse in unit_inverses(modulus))


def add_shifted(total, histogram, shift, modulus):
    for phase, count in histogram.items():
        total[(phase + shift) % modulus] += count


def check_single_transform():
    transforms = vanishing = means = 0
    for modulus in [4, 5, 8, 9, 12, 15, 25, 27]:
        for coefficient in [1, modulus - 1]:
            for index in range(modulus):
                raw = Counter()
                for argument in range(modulus):
                    add_shifted(raw, kl3_histogram(modulus, coefficient, argument),
                                -index * argument, modulus)
                expected = Counter()
                if gcd(index, modulus) == 1:
                    expected = Counter({phase: modulus * count for phase, count in
                                        kl2_histogram(modulus, coefficient * pow(index, -1, modulus)).items()})
                assert root_sum_remainder(raw, modulus) == root_sum_remainder(expected, modulus)
                transforms += 1

            if len(prime_powers(modulus)) != 1:
                continue
            prime, power = prime_powers(modulus)[0]
            unit_bulk = Counter()
            if prime == power:
                for argument in range(1, modulus):
                    unit_bulk.update(kl3_histogram(modulus, coefficient, argument))
                assert root_sum_remainder(unit_bulk, modulus) == root_sum_remainder({0: -1}, modulus)
                means += 1
            else:
                for argument in range(0, modulus, prime):
                    zero = root_sum_remainder(kl3_histogram(modulus, coefficient, argument), modulus)
                    assert not any(zero)
                    vanishing += 1
    return transforms, means, vanishing


def check_missing_units():
    factored = vanishing = 0
    for modulus in [8, 9, 12, 15, 25, 35, 45, 77]:
        indices = [0, 1, 2, 3, 5, 7]
        for coefficient, first, second in product([1, modulus - 1], indices, indices):
            direct = kernel_histogram(modulus, coefficient, first, second)
            powers = prime_powers(modulus)
            degenerate_higher_power = any(power > prime and first * second % prime == 0
                                          for prime, power in powers)
            if degenerate_higher_power:
                assert not any(root_sum_remainder(direct, modulus))
                vanishing += 1
                continue

            common_primes = [prime for prime, _ in powers if first % prime == second % prime == 0]
            removed = prod(prime for prime, _ in powers if first * second % prime == 0)
            final_modulus = modulus // removed
            twist = coefficient * first * second * pow(removed, -3, final_modulus)
            scalar = prod(-(prime - 1) for prime in common_primes)
            expected = Counter({removed * phase: scalar * weight for phase, weight in
                                kl3_histogram(final_modulus, twist, 1).items()})
            assert root_sum_remainder(direct, modulus) == root_sum_remainder(expected, modulus)
            factored += 1
    return factored, vanishing


def correlation_histogram(q, other, coefficient, other_coefficient, t):
    modulus = lcm(q, other)
    times_left, times_right = modulus // q, modulus // other
    histogram = Counter()
    for (phase, weight), (right_phase, right_weight) in product(
            kl3_histogram(q, coefficient, t % q).items(),
            kl3_histogram(other, other_coefficient, t % other).items()):
        histogram[(times_left * phase - times_right * right_phase) % modulus] += weight * right_weight
    return histogram


def complete_unit_correlation(q, other, coefficient, other_coefficient):
    modulus = lcm(q, other)
    histogram = Counter()
    for t in range(modulus):
        if gcd(t, modulus) == 1:
            histogram.update(correlation_histogram(q, other, coefficient, other_coefficient, t))
    return histogram


def check_unit_correlations():
    checks = vanishing = 0
    pairs = [(5, 7), (15, 21), (3, 9), (9, 27), (6, 10), (18, 12), (15, 15), (25, 15), (8, 8)]
    for q, other in pairs:
        for coefficient, other_coefficient in [(1, 1), (q - 1, 1), (1, other - 1)]:
            modulus = lcm(q, other)
            direct = complete_unit_correlation(q, other, coefficient, other_coefficient)
            factored = Counter({0: 1})
            high_mismatch = False
            for prime, largest in prime_powers(modulus):
                left_part, right_part = gcd(q, largest), gcd(other, largest)
                left_coeff = coefficient * pow(q // left_part, -3, left_part)
                right_coeff = other_coefficient * pow(other // right_part, -3, right_part)
                local = complete_unit_correlation(left_part, right_part, left_coeff, right_coeff)
                if left_part != right_part and largest > prime:
                    assert not any(root_sum_remainder(local, largest))
                    high_mismatch = True
                multiplier = modulus // largest
                next_factors = Counter()
                for (phase, weight), (change, multiplicity) in product(factored.items(), local.items()):
                    next_factors[(phase + multiplier * change) % modulus] += weight * multiplicity
                factored = next_factors
            assert direct == factored
            if high_mismatch:
                assert not any(root_sum_remainder(direct, modulus))
                vanishing += 1
            checks += 1
    return checks, vanishing


def check_coprime_cubic_difference():
    checks = 0
    for q, other in [(5, 7), (8, 9), (9, 10), (12, 5), (15, 8), (25, 7)]:
        modulus = q * other
        for coefficient, other_coefficient in [(1, 1), (q - 1, 1), (1, other - 1)]:
            rows = [correlation_histogram(q, other, coefficient, other_coefficient, t)
                    for t in range(modulus)]
            for index in [0, 1, -1, 2, q, other, q + other]:
                direct = Counter()
                for t, row in enumerate(rows):
                    add_shifted(direct, row, -index * t, modulus)
                expected = Counter()
                if gcd(index, modulus) == 1:
                    argument = (coefficient * other**3 - other_coefficient * q**3)
                    argument *= pow(index, -1, modulus)
                    expected = Counter({phase: modulus * weight for phase, weight in
                                        kl2_histogram(modulus, argument).items()})
                assert root_sum_remainder(direct, modulus) == root_sum_remainder(expected, modulus)
                checks += 1
    return checks


def legendre(value, prime):
    value %= prime
    if not value:
        return 0
    return 1 if pow(value, (prime - 1) // 2, prime) == 1 else -1


def check_quadratic_obstruction():
    left, right = [73, 97], [193, 241]
    pairs = list(product(left, right))
    squares = 0
    for a, b in pairs:
        assert a % 24 == b % 24 == 1
        assert legendre(b, a) * legendre(a, b) == 1
        assert legendre(2, a) * legendre(2, b) == 1
        assert legendre(3, a) * legendre(3, b) == 1
    for root in range(isqrt(10**6), isqrt(2 * 10**6) + 1):
        if gcd(root, 6) != 1:
            continue
        direct = sum(legendre(root**2, a) * legendre(root**2, b) for a, b in pairs)
        assert direct == sum(gcd(root, a * b) == 1 for a, b in pairs)
        squares += 1
    return squares


def check_exponents():
    a = Fraction(41, 80)
    individual = a / 2 - 2 * Fraction(7, 50)
    square_layers = a / 2 - Fraction(3, 2) * Fraction(9, 50)
    first_tail = a / 2 - Fraction(13, 50)
    second_tail = a - Fraction(1, 2) - Fraction(3, 2) * Fraction(13, 50)
    assert individual == -Fraction(19, 800) < -Fraction(1, 50)
    assert square_layers == -Fraction(11, 800) < -Fraction(1, 100)
    assert first_tail == -Fraction(3, 800) < -Fraction(1, 400)
    assert second_tail == -Fraction(151, 400) < first_tail
    grouped_length = Fraction(3, 2) + Fraction(3, 400)
    assert 2 - grouped_length < Fraction(1, 2)
    quadratic_loss = 1 - grouped_length / 2
    assert quadratic_loss == Fraction(197, 800)
    return individual, square_layers, first_tail, second_tail, quadratic_loss


def main():
    print("One-modulus transforms, prime means, higher-power zero rows:", check_single_transform())
    print("Dual index splittings:", check_missing_units())
    print("Unit CRT correlations and zero correlations:", check_unit_correlations())
    print("Coprime rank-two Fourier coefficients:", check_coprime_cubic_difference())
    print("Quadratic character square arguments:", check_quadratic_obstruction())
    print("Individual, square-gcd, full-tail exponents, quadratic-norm loss:", check_exponents())


if __name__ == "__main__":
    main()
