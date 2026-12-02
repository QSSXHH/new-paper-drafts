"""Exact fine-grid enclosure for the four-factor switching bracket."""

from fractions import Fraction as Q
from math import factorial


GRID = 12000
ROUNDING = 10**14
REPORT = 10**12


def convolve_cut(left, right, limit):
    """Compute a truncated positive integer convolution with no roundoff."""
    coefficient_bound = max(left) * max(right) * min(len(left), len(right))
    width = max(1, (coefficient_bound.bit_length() + 7) // 8)
    left_integer = int.from_bytes(b"".join(v.to_bytes(width, "little") for v in left), "little")
    right_integer = int.from_bytes(b"".join(v.to_bytes(width, "little") for v in right), "little")
    length = limit + 1
    mask = (1 << (8 * width * length)) - 1
    contribution = ((left_integer * right_integer) & mask).to_bytes(width * length, "little")
    return [int.from_bytes(contribution[i:i + width], "little") for i in range(0, len(contribution), width)]


def enclose_tail():
    cutoff = GRID // 12
    limit = GRID - cutoff
    lower_weights = [0] * (limit + 1)
    upper_weights = [0] * (limit + 1)
    for i in range(cutoff, limit + 1):
        # 1/i-1/(2i^2) <= log(1+1/i) <= 1/i-1/(2i^2)+1/(3i^3).
        if i < limit:
            lower_weights[i + 1] = ROUNDING * (2 * i - 1) // (2 * i**2)
        numerator = ROUNDING * (6 * i**2 - 3 * i + 2)
        upper_weights[i] = -(-numerator // (6 * i**3))

    lower_histogram = upper_histogram = [1]
    lower_total = upper_total = Q(0)
    for dimension in range(1, 11):
        lower_histogram = convolve_cut(lower_histogram, lower_weights, limit)
        upper_histogram = convolve_cut(upper_histogram, upper_weights, limit)
        if dimension >= 4:
            denominator = factorial(dimension) * ROUNDING**dimension
            lower_total += Q(sum(lower_histogram), denominator)
            upper_total += Q(sum(upper_histogram), denominator)
    return lower_total, upper_total


def floor_scaled(bound):
    return bound * REPORT // 1


def ceil_scaled(bound):
    return -floor_scaled(-bound)


if __name__ == "__main__":
    assert convolve_cut([2, 3, 5], [7, 11], 2) == [14, 43, 68]
    a, original_level, switched_level = Q(1, 12), Q(99, 500), Q(83, 500)
    eta, vaughan_exponent, prime_level = Q(".499"), Q(".4"), Q(".199")
    local_interval, type_one_level = Q(".9996"), Q(".9996")
    assert original_level < prime_level < eta * vaughan_exponent
    assert 2 * vaughan_exponent + prime_level < local_interval * type_one_level < 1
    assert switched_level < eta / 3 and switched_level / 3 < a
    assert 2 <= original_level / a <= 4

    x = Q(47, 297)
    assert (1 + x) / (1 - x) == original_level / a - 1
    factor = 4 * sum(x**(2 * j + 1) / (2 * j + 1) for j in range(6)) / original_level
    lower, upper = enclose_tail()
    deduction = 2 / switched_level * upper
    retained = factor - deduction
    assert lower > Q(".25108") and upper < Q(".25145") < Q(".2529")
    assert retained > Q(".19457")
    print(f"grid 1/{GRID}; exact enclosure at scale {REPORT} with outgoing rounding")
    print(f"tail mass: [{floor_scaled(lower)}, {ceil_scaled(upper)}]")
    print(f"original lower coefficient: >= {floor_scaled(factor)}")
    print(f"switched deduction: <= {ceil_scaled(deduction)}")
    print(f"retained coefficient: >= {floor_scaled(retained)} > .19457 times {REPORT}")
    print("PASS: the finite-grid estimates and all sieve-level margins")
