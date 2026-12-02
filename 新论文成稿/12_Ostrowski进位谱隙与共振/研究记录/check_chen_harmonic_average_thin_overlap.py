"""Exact scale checks for the doubly averaged thin-window bounds."""

from decimal import Decimal, localcontext
from fractions import Fraction as F


def dec(value):
    with localcontext() as context:
        context.prec = 40
        result = Decimal(value.numerator) / Decimal(value.denominator)
    return str(result)


def check_small_and_square():
    small = F(".3329")
    vaughan = F(".333475")
    period = 2 * vaughan + small
    ratio = vaughan - small
    threshold = F(".00057")
    kernel = F(".000282")
    assert period == F(".99985")
    assert ratio == F(".000575") > threshold
    assert vaughan > F(".33")
    assert F(".33") - 2 * F(".05") > kernel
    assert F(".05") / 2 > kernel
    assert threshold / 2 > kernel
    assert kernel / 2 == F(".000141")
    return period, threshold, kernel / 2


def check_true_redistribution():
    cut = F(".99985")
    chi = F(".99984")
    good = F(".00058")
    zeta = F(".00056")
    level = F(".499")
    small_level = F(".3329")
    largest_q = F(".332")
    u, nu, v = F(".00095"), F(".49964"), F(".49973")
    low, high, omega = F(".16820"), F(".33265"), F(".0001")

    assert cut > chi
    assert u > good > zeta
    assert small_level - largest_q == F(".0009") > good
    assert high >= largest_q + good
    assert chi - level - largest_q - good == F(".16826") > low
    assert chi - 2 * level - 2 * good == F(".00068") > 0
    assert chi - level - nu - 2 * good == F(".00004") > 0
    assert nu < v and nu - level > F(".00057")
    assert high - low + omega < v
    assert 3 * high < chi
    first = u + v + level
    second = 2 * high - low + level + 2 * omega
    assert first == F(".99968") and second == F(".99630")
    return cut, zeta, first, second


def check_nested(margin):
    displacement = F(".000546")
    gcd_switch = F(".000275")
    outer_switch = F(".00056")
    kernel = F(".000277")
    assert 0 < gcd_switch < displacement < margin
    merged_range = 2 * margin + displacement - 3 * gcd_switch
    assert merged_range == F(".000841")
    assert merged_range - outer_switch == F(".000281") > kernel
    assert outer_switch / 2 == F(".000280") > kernel
    assert merged_range / 2 > kernel
    assert margin > kernel
    nested = min(displacement, gcd_switch, kernel) / 2
    assert nested == F(".0001375")
    return merged_range, nested


def check_switched():
    start = F(".332")
    stop = 1 - F(".082") - start
    width = (stop - start) / 12000
    cut = F(".9998")
    least_ratio = F(1)

    for i in range(12000):
        lo = start + i * width
        hi = lo + width
        short = min(lo, 1 - hi)
        level = min(F(".498"), F(".998") * short)
        assert cut * short > F(".33")
        least_ratio = min(least_ratio, cut * short - level)

    assert least_ratio == F(".0005976") > F(".00057")
    return cut, least_ratio


def main():
    smaller, square_ratio, square_saving = check_small_and_square()
    prime_cut, margin, first, second = check_true_redistribution()
    nested_range, nested_saving = check_nested(margin)
    switch_cut, switch_ratio = check_switched()
    erosion = F(".000150")
    absolute = F(".000135")
    overlap = F(".000130")
    limiting = min(
        square_saving, nested_saving, erosion, 1 - smaller, 1 - prime_cut,
        1 - first, 1 - second, 1 - switch_cut,
    )
    assert limiting == nested_saving > absolute > overlap

    print(f"small, first, second Type I periods: {dec(smaller)}, {dec(first)}, {dec(second)}")
    print(f"full-square modulus ratio at least {dec(square_ratio)}")
    print(f"nested merged W at least {dec(nested_range)} in exponent")
    print(f"switched minimum ratio across 12000 cells: {dec(switch_ratio)}")
    print(f"limiting saving before losses {dec(limiting)}")
    print(f"absolute saving {dec(absolute)}; certified overlap exponent {dec(overlap)}")
    print("All explicit margins passed in Fraction arithmetic.")


if __name__ == "__main__":
    main()
