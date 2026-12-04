from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, isqrt

empty_layer_checks = 0
for t in (2, 3, 5):
    for order in range(1, 6):
        thresholds = [t ** (2 + 3 * level) for level in range(order + 2)]
        representatives = sorted({1, *(x for x in thresholds), *(x + 1 for x in thresholds)})
        for gaps in combinations_with_replacement(representatives, order - 1):
            low, high = next(
                (low, high)
                for low, high in zip(thresholds, thresholds[1:])
                if not any(low < gap <= high for gap in gaps)
            )
            longest_span = 0
            span = 0
            for gap in gaps:
                if gap <= low:
                    span += gap
                    longest_span = max(span, longest_span)
                else:
                    assert gap > high
                    span = 0
            assert longest_span <= order * low
            empty_layer_checks += 1

nonzero_checks = 0
for base in (2, 3, 4, 6, 10):
    harmonics = [h for h in range(-4, 5) if h == 0 or h % base]
    for positions in combinations(range(8), 3):
        for harmonics_at_positions in product(harmonics, repeat=3):
            active = [(j, h) for j, h in zip(positions, harmonics_at_positions) if h]
            if not active:
                continue
            top, head = active[-1]
            numerator = sum(h * base ** (top - j) for j, h in active)
            assert numerator % base == head % base != 0
            nonzero_checks += 1


def divisors(n):
    return {d for j in range(1, isqrt(n) + 1) if n % j == 0 for d in (j, n // j)}


divisor_checks = 0
for target in (180, 224, 256):
    for value in range(1, target):
        delta = target - value
        factors = divisors(delta)
        counts = {d: len(divisors(d)) for d in factors}
        for power in (0, 2, 4, 6):
            left = sum(counts[d1 * d2] ** power for d1 in factors for d2 in factors
                       if d1 * d2 in factors)
            assert left == sum(counts[d] ** (power + 1) for d in factors)
            assert left <= len(factors) ** (power + 2)
            divisor_checks += 1

moment_checks = 0
for order in (8, 12, 20, 32):
    masses = [(-1) ** j * comb(order, j) for j in range(order + 1)]
    for degree in range(order):
        assert sum(masses[j] * j**degree for j in range(order + 1)) == 0
        moment_checks += 1
    assert abs(sum(masses[:order // 2 + 1])) == comb(order - 1, order // 2)

budget_checks = 0
for cap, level, threshold in (
    (Fraction(2, 3), Fraction(99, 200), Fraction(1, 3) - Fraction(1, 200)),
    (Fraction(2, 3) + Fraction(1, 200), Fraction(49, 100), Fraction(0)),
):
    for j in range(401):
        long_leg = Fraction(1, 2) + (cap - Fraction(1, 2)) * Fraction(j, 400)
        outer = max(threshold, level + Fraction(1, 2) - long_leg)
        inner = level - outer
        assert max(
            outer + long_leg - 1, outer + 2 * inner - long_leg,
            inner + long_leg - 1, 2 * level - 1
        ) < 0
        budget_checks += 1

print("Empty gap layers:", empty_layer_checks)
print("Nonzero highest harmonics:", nonzero_checks)
print("Divisor grouping identities:", divisor_checks)
print("Signed vanishing moments:", moment_checks)
print("Rational sieve exponent checks:", budget_checks)
