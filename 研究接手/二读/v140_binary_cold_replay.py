# Exact checks for the binary digit-statistics proof.
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt
from random import Random


def digits(n, q, length):
    result = []
    for _ in range(length):
        n, digit = divmod(n, q)
        result.append(digit)
    return result


def covariance_lipschitz():
    offsets_checked = replacements = 0
    for q, length in ((2, 9), (3, 5), (4, 4), (6, 3)):
        period = q**length
        values = [digits(n, q, length) for n in range(period)]
        left = [sum(row) for row in values]
        right = [sum(a * b for a, b in zip(row, row[1:])) for row in values]
        left_sum = sum(left)
        right_sum = sum(right)
        covariance = []
        for shift in range(period):
            moment = sum(left[n] * right[(n + shift) % period] for n in range(period))
            covariance.append(Fraction(moment, period) - Fraction(left_sum * right_sum, period**2))
            offsets_checked += 1
        assert sum(covariance) == 0
        # The proof gives a fixed constant depending on q and the two tables.
        cap = Fraction(6 * (q - 1) ** 4 + 6)
        for a in range(period):
            for k, digit in enumerate(values[a]):
                for new_digit in range(q):
                    offset = a + (new_digit - digit) * q**k
                    assert abs(covariance[a] - covariance[offset]) <= cap
                    replacements += 1
    print(f"Covariance centering on {offsets_checked} offsets and {replacements} digit replacements.")


def euler_coefficients():
    rng = Random(9140)
    factor_tests = vanishing_tests = 0
    for prime in (2, 3, 5, 7):
        k = 3
        period = prime**k
        units = tuple(n for n in range(period) if n % prime)
        phi = len(units)
        for depth_left, depth_right in product(range(3), repeat=2):
            q_left, q_right = prime**depth_left, prime**depth_right
            phi_left = 1 if depth_left == 0 else q_left - q_left // prime
            phi_right = 1 if depth_right == 0 else q_right - q_right // prime
            gcd = prime ** min(depth_left, depth_right)
            for _ in range(3):
                a, b = rng.choice(units) % q_left, rng.choice(units) % q_right
                allowed_a = [u for u in units if u % q_left == a]
                allowed_b = [u for u in units if u % q_right == b]
                counts = Counter((u + v) % period for u in allowed_a for v in allowed_b)
                for target in [*range(min(period, 8)), *rng.sample(range(period), min(period, 6))]:
                    values = [Fraction(sum(counts.values()), phi**2)]
                    for j in range(1, k + 1):
                        modulus = prime**j
                        modulus0 = modulus // prime
                        count_full = count_lower = 0
                        for total, frequency in counts.items():
                            if (total - target) % modulus0 == 0:
                                count_lower += frequency
                                if (total - target) % modulus == 0:
                                    count_full += frequency
                        numerator = modulus * count_full - modulus0 * count_lower
                        values.append(Fraction(numerator, phi**2))
                        if j > max(1, min(depth_left, depth_right)):
                            assert values[-1] == 0
                            vanishing_tests += 1
                    factor = Fraction(period * counts[target], phi**2)
                    assert factor == sum(values)
                    if factor and depth_left and depth_right:
                        assert factor == Fraction(gcd, phi_left * phi_right)
                    if factor and bool(depth_left) != bool(depth_right):
                        assert factor == Fraction(prime, (prime - 1) * phi_left * phi_right)
                    factor_tests += 1
    print(f"Exact local Ramanujan factors: {factor_tests} cases. High-frequency zero tests: {vanishing_tests}.")


def targets_and_sums():
    for length in range(3, 18):
        modulus = 1 << length
        target = modulus - 2
        values = [
            n.bit_count() + ((target - n) % modulus).bit_count() - length
            for n in range(modulus)
        ]
        assert sum(values) == 0
        assert Fraction(sum(x * x for x in values), modulus) == 2 - Fraction(2, modulus)
        assert all(values[n] >= 0 for n in range(1, modulus - 1, 2))
    print("Exact variance and odd-summand obstruction for 15 word lengths.")

    primes = 37361, 48673
    assert sum(primes) == 86034
    for p, lower, residue_modulus in zip(primes, (9, 11), (4, 12), strict=True):
        assert all(p % d for d in range(2, isqrt(p) + 1))
        assert lower * 4096 <= p < (lower + 1) * 4096
        assert p % residue_modulus == 1
        assert p.bit_count() == 8
        assert (p & (p >> 1)).bit_count() == 4
    print("True prime pair 86034 = 37361 + 48673 in two chosen cells and both exact statistic classes.")


if __name__ == "__main__":
    euler_coefficients()
    covariance_lipschitz()
    targets_and_sums()
