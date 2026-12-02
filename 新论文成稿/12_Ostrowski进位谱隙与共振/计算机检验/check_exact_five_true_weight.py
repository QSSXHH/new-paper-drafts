"""Certify the Rosser remainder budgets in the exact five-factor region."""

from fractions import Fraction as Q
from math import factorial


WEIGHT_SCALE = 10**6
REPORT_SCALE = 10**9
UPPER_LEVEL = Q(499, 1000)
SPARE_EXPONENT = Q(1, 1000)
MAIN_MULTIPLIER = 2 / UPPER_LEVEL
REMAINDER_SHARE = Q(419, 9980)


def reciprocal_counts(first, limit, *, lower):
    """Convolve four reciprocal-prime interval weights, rounded outward."""
    if lower:
        weights = [WEIGHT_SCALE // (i + 1) for i in range(limit + 1)]
    else:
        weights = [0] + [
            (WEIGHT_SCALE + i - 1) // i for i in range(1, limit + 1)
        ]
    counts = [1]
    for dimension in range(1, 5):
        updated = [0] * (limit + 1)
        last_prefix = min(len(counts) - 1, limit - first)
        for prefix in range((dimension - 1) * first, last_prefix + 1):
            count = counts[prefix]
            for index in range(first, limit - prefix + 1):
                updated[prefix + index] += count * weights[index]
        counts = updated
    return counts


def normalize(value):
    return Q(value) / (factorial(4) * WEIGHT_SCALE**4)


def ceil_fraction(value):
    return -(-value.numerator // value.denominator)


def main_region_lower():
    grid = 2400
    first = 132
    full_lower = normalize(Q(sum(reciprocal_counts(first, grid - first - 4,
                                                    lower=True))))
    giant_counts = reciprocal_counts(first, grid // 3, lower=False)
    giant_upper = normalize(sum(
        count * Q(grid, grid - u - 4)
        for u, count in enumerate(giant_counts) if count
    ))
    difference = full_lower - giant_upper
    assert difference > Q(77, 100)
    print(f"central simplex lower bound times 10^9, rounded down: "
          f"{difference * REPORT_SCALE // 1}")


def endpoint_bounds():
    grid = 6000
    first = 330
    lower = grid // 3 - 4
    counts = reciprocal_counts(first, 2040, lower=False)
    original_defect, direct_excess = Q(0), Q(0)
    for u in range(lower, len(counts)):
        t = Q(grid - u - 4, grid)
        weight = normalize(counts[u] / t)
        if u <= 2010:
            original_defect += weight * MAIN_MULTIPLIER * (
                2*t / (t - UPPER_LEVEL - SPARE_EXPONENT) - 1
            )
        direct_excess += weight * (
            8*t / (t - SPARE_EXPONENT)**2 - MAIN_MULTIPLIER
        )
    assert original_defect < Q(26, 1000)
    assert direct_excess < Q(24, 1000)
    print(f"true .499 defect for t > .665, scaled upper: "
          f"{ceil_fraction(REPORT_SCALE * original_defect)}")
    print(f"two-prime excess for t > .660, scaled upper: "
          f"{ceil_fraction(REPORT_SCALE * direct_excess)}")


def remaining_budgets():
    assert Q(81, 20) - MAIN_MULTIPLIER == REMAINDER_SHARE
    cap = REMAINDER_SHARE * Q(77, 100)
    auxiliary = Q(1, 1000) * Q(801, 1000)
    assert Q(26, 1000) + Q(5, 1000) + auxiliary < cap
    assert Q(24, 1000) + Q(7, 1000) + auxiliary < cap
    # The rough-part group charge is smaller on the balanced band.
    for beta, base_cutoffs in ((Q(110, 1000), (Q(50, 1000), Q(100, 1000))),
                               (Q(132, 1000), (Q(60, 1000), Q(120, 1000)))):
        constant = sum(2*kappa / (beta - kappa)**2 for kappa in base_cutoffs)
        assert constant <= Q(250, 9) + 2000
    charge = 3 * (Q(250, 9) + 2000) * 13 / factorial(12)
    assert charge < Q(166, 10**6)
    print("both residual budgets fit 419/9980 times the central simplex mass")
    print(f"two rough-part cuts with digit modulus 2, bound times 10^9: "
          f"{ceil_fraction(REPORT_SCALE * charge)}")


if __name__ == "__main__":
    main_region_lower()
    endpoint_bounds()
    remaining_budgets()
    print("PASS")
