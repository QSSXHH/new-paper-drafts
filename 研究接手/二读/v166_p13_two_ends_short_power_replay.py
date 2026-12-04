"""Exact audits of conductor lifting, clipped switches and the short-cell budget."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement
from math import gcd


def divisors(value):
    return [d for d in range(1, value + 1) if value % d == 0]


@lru_cache(maxsize=None)
def phi(value):
    return sum(gcd(n, value) == 1 for n in range(1, value + 1))


@lru_cache(maxsize=None)
def primitive_count(value):
    return phi(value) - sum(
        primitive_count(d) for d in divisors(value) if d < value
    )


def check_conductor_projection():
    distinct_weights = 0
    for fixed in (8, 27, 72, 125, 210, 512):
        for cap in (7, 19, 34, 57):
            admissible = [modulus for modulus in range(1, cap + 1)
                          if gcd(fixed, modulus) == 1]
            numerator = 0
            original = Fraction(0)
            regrouped = Fraction(0)
            for e in admissible:
                q = fixed * e
                for candidate in divisors(fixed):
                    for r in divisors(e):
                        s = candidate * r
                        assert gcd(s, fixed) == candidate
                        assert primitive_count(s) == (
                            primitive_count(candidate) * primitive_count(r)
                        )
                        distinct_weights += 1
                        numerator += primitive_count(s)
                        original += Fraction(primitive_count(s) * (s + 7), phi(q))
            assert numerator == sum(phi(fixed * e) for e in admissible)
            for r in admissible:
                lifting_weight = sum(
                    Fraction(1, phi(e)) for e in admissible if e % r == 0
                )
                zero_weights = sum(
                    primitive_count(s * r) * (s * r + 7) for s in divisors(fixed)
                )
                regrouped += lifting_weight * Fraction(zero_weights, phi(fixed))
            assert original == regrouped
    return distinct_weights


def check_clipped_products():
    ceiling = 10000
    primes = [n for n in range(2, 124) if all(n % d for d in range(2, int(n**.5) + 1))]
    lower, dividing_line = 5, 13
    checked = 0
    for second_switch in (False, True):
        true_products = []
        for first, second, third in combinations_with_replacement(primes, 3):
            if second_switch:
                allowed = dividing_line <= first
            else:
                allowed = lower <= first < dividing_line <= second
            if allowed and first * second * third < ceiling:
                true_products.append(first * second * third)
        assert len(true_products) == len(set(true_products))
        for left, right in ((500, 800), (307, 4630), (1211, 1820),
                            (3374, 4700), (8000, 10000), (4912, 4912)):
            for modulus in (4, 9, 16, 32):
                for residue in range(1, modulus):
                    if gcd(residue, modulus) != 1:
                        continue
                    projected = []
                    for first, second in combinations_with_replacement(primes, 2):
                        if second_switch:
                            allowed = dividing_line <= first
                        else:
                            allowed = lower <= first < dividing_line <= second
                        if not allowed:
                            continue
                        b = first * second
                        assert gcd(b, modulus) == 1
                        reduced_residue = residue * pow(b, -1, modulus) % modulus
                        minimum = max(second, left // b + 1)
                        maximum = min(right // b, (ceiling - 1) // b)
                        projected.extend(b * p for p in primes
                                         if minimum <= p <= maximum
                                         and p % modulus == reduced_residue)
                    actual = [value for value in true_products if
                              left < value <= right and value % modulus == residue]
                    assert sorted(actual) == sorted(projected)
                    checked += 1
    return checked


def check_physical_cells():
    checked = 0
    for q in range(2, 6):
        for k in range(3, 6):
            high_width = q**k
            for low_length in range(k - 1):
                for run_digit in (0, q - 1):
                    baseline = run_digit * sum(q**i for i in range(low_length, k))
                    for suffix in (0, q**low_length - 1):
                        low_part = baseline + suffix
                        target = 3 * high_width + low_part
                        if run_digit == 0:
                            assert target - 3 * high_width < q**low_length
                        else:
                            for value in range(high_width):
                                first_run_digit = (value // q**low_length) % q
                                if first_run_digit != run_digit:
                                    assert value < low_part
                        for edge in (0, 3, high_width - 1, high_width + 5):
                            if 2 * edge >= target:
                                continue
                            cells = []
                            for high in range(target // high_width + 1):
                                l = max(high * high_width, edge)
                                r = min((high + 1) * high_width, target - edge)
                                if l < r:
                                    cells.append((l, r))
                            assert sum(r - l for l, r in cells) == target - 2 * edge
                            assert len(cells) * high_width <= target + high_width
                            assert all(l <= r and r - l <= high_width for l, r in cells)
                            checked += 1
    return checked


def check_exponents():
    delta = Fraction(1, 200)
    r, t = Fraction(1, 100), Fraction(1, 20)
    z = Fraction(2, 21)
    prime_d = Fraction(1, 2) - delta
    switch_d = Fraction(1, 2) - 2 * delta
    checks = 0
    for numerator in range(1, 49):
        low = Fraction(numerator, 10000)
        for other in range(1, 50 - numerator):
            high = Fraction(other, 10000)
            relative = 1 - low - high
            density_exponent = 2 * (low + r) + t
            min_y = Fraction(1, 3) - 2 * high
            assert low + high < delta
            assert 3 * density_exponent < min_y
            assert density_exponent < min_y / 2
            assert r + low + high < t
            assert r + low + high < Fraction(1, 6)
            for exp in (1 - r, Fraction(19, 20), prime_d + Fraction(1, 2),
                        Fraction(1, 5) + low / 2 + 3 * prime_d / 2,
                        1 - z / 2, switch_d + Fraction(1, 2)):
                assert exp < relative
            assert max(r, 1 - high - z - low) < relative
            checks += 1
    return checks


def main():
    print("Weighted conductor lifts:", check_conductor_projection())
    print("Clipped products in reduced progressions:", check_clipped_products())
    print("Physical end-cell budgets and terminal branches:", check_physical_cells())
    print("Exact analytic exponent budgets:", check_exponents())


if __name__ == "__main__":
    main()
