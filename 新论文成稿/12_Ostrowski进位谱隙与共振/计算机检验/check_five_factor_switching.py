"""Check the switching constants using integers and exact fractions."""

from fractions import Fraction
from math import factorial


WEIGHT_SCALE = 10**6
REPORT_SCALE = 10**9


def grid_counts(first_index, total_index, max_dimension, *, lower):
    """Return convolution totals for the lower or upper integration boxes."""
    if lower:
        weights = [WEIGHT_SCALE // (i + 1) for i in range(total_index + 1)]
    else:
        weights = [0] + [
            (WEIGHT_SCALE + i - 1) // i for i in range(1, total_index + 1)
        ]

    counts = [1]
    totals = [1]
    for dimension in range(1, max_dimension + 1):
        # Lower boxes must fit even at the upper endpoint of each coordinate.
        limit = total_index - dimension if lower else total_index
        updated = [0] * (limit + 1)
        last_prefix = min(len(counts) - 1, limit - first_index)
        for prefix in range((dimension - 1) * first_index, last_prefix + 1):
            count = counts[prefix]
            for index in range(first_index, limit - prefix + 1):
                updated[prefix + index] += count * weights[index]
        counts = updated
        totals.append(sum(counts))
    return totals


def normalize(count, dimension):
    return Fraction(count, factorial(dimension) * WEIGHT_SCALE**dimension)


def ceil_fraction(value):
    return -(-value.numerator // value.denominator)


def log_half_terms(x, term_count):
    """Bound the half-log series for (1+x)/(1-x)."""
    terms = [x ** (2 * i + 1) / (2 * i + 1) for i in range(term_count)]
    next_power = 2 * term_count + 1
    tail = x**next_power / (next_power * (1 - x*x))
    return terms, tail


def check_fixed_cutoff():
    first_index, total_index = 22, 378
    upper_counts = grid_counts(first_index, total_index, 17, lower=False)
    upper_tail = sum(normalize(upper_counts[j], j) for j in range(5, 18))
    upper_floor = upper_tail * REPORT_SCALE // 1
    assert upper_floor == 254497664
    assert upper_tail < Fraction(51, 200)
    print(f"P5 upper tail floor at scale 10^9 = {upper_floor}")

    terms, tail = log_half_terms(Fraction(3, 14), 2)
    lower_coefficient = Fraction(200, 7) * sum(terms)
    upper_coefficient = lower_coefficient + Fraction(200, 7) * tail
    assert lower_coefficient > Fraction(621, 100)
    assert upper_coefficient < Fraction(311, 50)
    assert Fraction(200, 9) * Fraction(51, 200) == Fraction(17, 3)
    print("P5 initial coefficient > 6.21 and switched deduction < 17/3")

    lower_counts = grid_counts(first_index, total_index, 8, lower=True)
    lower_bounds = [normalize(lower_counts[j], j) for j in range(4, 9)]
    floors = [bound * 10**6 // 1 for bound in lower_bounds]
    assert floors == [751903, 182307, 29126, 3077, 212]
    assert lower_bounds[0] > Fraction(3, 4)
    assert sum(lower_bounds) > Fraction(483, 500)
    assert Fraction(200, 31) * Fraction(483, 500) > upper_coefficient
    print(f"P4 lower tail floors at scale 10^6 for k = 5,...,9: {floors}")
    print("P4 at a = 11/200: the full tail exceeds 0.966")


def check_small_cutoffs():
    # The Taylor bounds also verify the elementary constants in the proof.
    terms, tail = log_half_terms(Fraction(1, 3), 2)
    cutoff_log_upper = Fraction(417, 100)
    assert 12 * (sum(terms) + tail) < cutoff_log_upper

    harmonic_sum = sum(Fraction(1, j) for j in range(1, 11))
    exponential_arg = Fraction(73, 25)
    assert harmonic_sum > exponential_arg
    assert sum(exponential_arg**j / factorial(j) for j in range(8)) > Fraction(
        55, 3
    )

    low_factor_mass = Fraction(2, 125) * sum(
        cutoff_log_upper**j / factorial(j) for j in range(4)
    )
    assert low_factor_mass == Fraction(415195768, REPORT_SCALE)
    assert Fraction(50, 7) * (Fraction(1, 2) - low_factor_mass) > Fraction(3, 5)
    print("P4 for 0 < a <= 0.016: the upper bound on a times the low-factor mass is 0.415195768")


def check_all_cutoffs():
    check_small_cutoffs()
    checked = []
    for j in range(16, 72):
        # The cutoff is at the right endpoint of the interval.
        counts = grid_counts(j + 1, 999 - j, 10, lower=True)
        mass_lower = sum(
            normalize(counts[r], r) * REPORT_SCALE // 1 for r in range(4, 11)
        )
        # The lower sieve coefficient is upper bounded at the left endpoint.
        if j <= 35:
            sieve_upper = ceil_fraction(Fraction(600 * REPORT_SCALE, j))
        else:
            x = Fraction(1000 - 14 * j, 1000)
            terms, tail = log_half_terms(x, 8)
            sieve_upper = sum(
                ceil_fraction(28 * REPORT_SCALE * term) for term in [*terms, tail]
            )
        checked.append((50 * mass_lower - 7 * sieve_upper, j, mass_lower, sieve_upper))

    gap, j, mass_lower, sieve_upper = min(checked)
    assert len(checked) == 56
    assert (gap, j, mass_lower, sieve_upper) == (
        774428207,
        51,
        1168770092,
        8237725199,
    )
    assert gap > 7 * REPORT_SCALE // 10
    print(f"P4 checked {len(checked)} cutoff intervals with a in [0.016, 1/14]")
    print(f"Minimum 50*Y_j - 7*Z_j = {gap} at j = {j}")
    print(f"Y_{j} = {mass_lower}, Z_{j} = {sieve_upper}")


if __name__ == "__main__":
    check_fixed_cutoff()
    check_all_cutoffs()
    print("PASS")
