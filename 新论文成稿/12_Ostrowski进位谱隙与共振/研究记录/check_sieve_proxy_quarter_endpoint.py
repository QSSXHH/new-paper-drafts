"""Exact checks used in chen_sieve_proxy_quarter_endpoint_section.tex."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, prod


def check_exponents():
    quarter = Fraction(1, 4)
    half = Fraction(1, 2)
    upper_epsilon = Fraction(1, 10000)
    r_low = Fraction(563, 2500)
    r_high = Fraction(3, 25)

    # The coefficients of these polynomials in epsilon are exact.
    # Bounding negative contributions at upper_epsilon proves each
    # normalized positive gap on the full range 0 < epsilon <= upper_epsilon.
    gap_coefficients = {
        "shell width, after dividing by epsilon": (quarter, -1),
        "Type I replacement, after dividing by epsilon": (Fraction(99, 100), Fraction(1, 50)),
        "Type II replacement, after dividing by epsilon": (Fraction(197, 400), Fraction(1, 50)),
        "lower-range Selberg cutoff versus rough threshold": (quarter - r_low, -7),
        "upper-range Selberg cutoff versus least prime": (half - r_high, -4),
        "first end-range Type I length": (half - 2 * r_low, -5),
        "second end-range Type I length": (quarter - 2 * r_high, -3),
        "low unequal-harmonic denominator, after dividing by epsilon": (Fraction(149, 200), Fraction(3, 400)),
        "ordinary double-low correlation": (quarter, -Fraction(227, 100)),
        "slope factor in the middle arcs": (quarter, -Fraction(451, 200), -Fraction(1, 80)),
        "middle arcs versus the target prime weight": (Fraction(1, 8), -Fraction(17, 8)),
    }
    for name, coefficients in gap_coefficients.items():
        lower_bound = coefficients[0] + sum(
            min(0, coefficient) * upper_epsilon**degree
            for degree, coefficient in enumerate(coefficients[1:], start=1)
        )
        assert lower_bound > 0, (name, lower_bound)

    for power in range(4, 11):
        epsilon = Fraction(1, 10**power)
        tau = 1 + epsilon / 100
        a = quarter + 2 * epsilon
        b = half - 4 * epsilon
        c = b - a - epsilon
        t0 = 3 * quarter - 3 * epsilon
        h0 = quarter + epsilon
        h = quarter + epsilon / 4
        p0 = quarter - epsilon
        p1 = quarter + epsilon

        assert tau * (h0 + t0) == 1 - Fraction(199, 100) * epsilon - epsilon**2 / 50
        assert 2 * h0 + 1 + b == 2 - 2 * epsilon
        assert h0 + 1 + tau - tau * a == 2 - Fraction(397, 400) * epsilon - epsilon**2 / 50
        assert h0 * (1 - epsilon) - quarter == 3 * epsilon / 4 - epsilon**2
        assert a + c < b < half
        assert r_low < c and r_high < b
        assert max(a + 2 * r_low, half + 2 * r_high) < t0
        assert max(1 - p1, 1 - a, h + b) == 3 * quarter - epsilon
        assert (h + 1) * tau / (1 + tau) < Fraction(63, 100)
        assert h + 3 * p0 - 1 == -11 * epsilon / 4
        assert h + 3 * p1 - 1 == 13 * epsilon / 4
        assert p1 + tau * (h + p1) - 1 == -quarter + Fraction(451, 200) * epsilon + epsilon**2 / 80
        assert tau * h + (tau + 2) * p0 == 1 - Fraction(549, 200) * epsilon - Fraction(3, 400) * epsilon**2
        assert h + 2 * p1 + 2 * (tau - 1) - 1 == -quarter + Fraction(227, 100) * epsilon
        assert 1 - p0 / 2 + 13 * epsilon / 8 == Fraction(7, 8) + 17 * epsilon / 8

    print(f"Positive polynomial gaps for the full epsilon range: {len(gap_coefficients)}")
    print("Exact dyadic and sieve exponent identities at 7 rational scales")


def check_proxy_support():
    x = 6400
    rough_threshold = 7
    lower_type_ii = 11
    upper_type_ii = 80
    assert lower_type_ii * rough_threshold < upper_type_ii
    assert upper_type_ii**2 <= 2 * x

    least_prime = list(range(2 * x + 1))
    least_prime[1] = 2 * x + 1
    for prime in range(2, 2 * x + 1):
        if least_prime[prime] == prime:
            for multiple in range(prime * prime, 2 * x + 1, prime):
                if least_prime[multiple] == multiple:
                    least_prime[multiple] = prime
    primes = [n for n in range(2, 2 * x + 1) if least_prime[n] == n]
    small_primes = [p for p in primes if p < rough_threshold]
    type_ii_primes = [p for p in primes if lower_type_ii <= p <= upper_type_ii]

    tail_counts = Counter()
    crossings = 0
    for n in range(x + 1, 2 * x + 1):
        small_factors = [p for p in small_primes if n % p == 0]
        prefix_sum = 0
        for length in range(len(small_factors) + 1):
            for selected in combinations(small_factors, length):
                d = prod(selected)
                if d <= lower_type_ii:
                    prefix_sum += (-1) ** length
                elif d // selected[0] <= lower_type_ii:
                    assert d < upper_type_ii
                    prefix_sum += (-1) ** length * (least_prime[n // d] >= selected[0])
                    crossings += 1
        assert prefix_sum == (least_prime[n] >= rough_threshold)

        removed = sum(
            n % p == 0 and least_prime[n // p] >= p
            for p in type_ii_primes
        )
        left_tail = rough_threshold <= least_prime[n] < lower_type_ii
        right_tail = upper_type_ii < least_prime[n] < n
        expected_proxy = int(least_prime[n] == n or left_tail or right_tail)
        assert prefix_sum - removed == expected_proxy
        tail_counts["left"] += left_tail
        tail_counts["right"] += right_tail

    assert crossings > 0 and all(tail_counts[side] for side in ("left", "right"))
    print(f"Exact sieve indicator: {x} integers and {crossings} first crossings")
    print(f"Retained composite endpoints: left {tail_counts['left']}, right {tail_counts['right']}")


def check_numerator_differences():
    pair_count = 0
    for q in range(1, 25):
        for other_q in range(q, 25):
            grid_step = gcd(q, other_q)
            grid_modulus = q * other_q
            frequencies = Counter(
                (a * other_q - b * q) % grid_modulus
                for a in range(q)
                for b in range(other_q)
            )
            expected = dict.fromkeys(range(0, grid_modulus, grid_step), grid_step)
            assert frequencies == expected, (q, other_q)
            pair_count += 1
    print(f"Exact difference-grid and numerator multiplicity: {pair_count} denominator pairs")


if __name__ == "__main__":
    check_exponents()
    check_proxy_support()
    check_numerator_differences()
