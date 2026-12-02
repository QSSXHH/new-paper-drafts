"""Exact exponent and switched-budget checks for the relative harmonic proof."""

from decimal import Decimal, localcontext
from fractions import Fraction as F


def dec(value):
    with localcontext() as context:
        context.prec = 35
        return str(Decimal(value.numerator) / Decimal(value.denominator))


def full_square_margin(window, ratio):
    return min(ratio / 2 - window, (ratio - 3 * window) / 4)


def switch_order_ratios():
    start = F(".332")
    stop = 1 - F(".082") - start
    step = (stop - start) / 12000
    cut = F(".99975")
    best = [F(1), F(1)]
    largest_inflation = F(1)
    for index in range(12000):
        left = start + index * step
        right = left + step
        shorter = min(left, 1 - right)
        original = min(F(".498"), F(".998") * shorter)
        reduced = min(F(".498"), F(".9975") * shorter)
        assert cut * shorter > F(".33")
        best[0] = min(best[0], cut * shorter - original)
        best[1] = min(best[1], cut * shorter - reduced)
        largest_inflation = max(largest_inflation, original / reduced)

    assert best == [F(".000581"), F(".000747")]
    assert largest_inflation == F(1996, 1995)
    return best, largest_inflation


def main():
    low_level = F(".3326")
    low_threshold = F(".33355")
    small_period = low_level + 2 * low_threshold
    small_ratio = low_threshold - low_level
    assert small_period == F(".99970")
    assert small_ratio == F(".00095")

    cut = F(".99975")
    chi = F(".99974")
    margin = F(".00049")
    cofactor_margin = F(".000485")
    q_max = F(".332")
    level = F(".499")
    u, nu, v = F(".00082"), F(".49972"), F(".49980")
    low, high, omega = F(".16820"), F(".33260"), F(".00010")
    first_period = u + v + level
    second_period = 2 * high - low + level + 2 * omega
    assert first_period == F(".99962")
    assert second_period == F(".99620")
    assert cut > chi and nu < v and u > margin > cofactor_margin
    assert low_level - q_max == F(".00060") > margin
    assert high > q_max + margin
    assert chi - level - q_max - margin == F(".16825") > low
    assert chi - 2 * level - 2 * margin == F(".00076") > 0
    assert chi - level - nu - 2 * margin == F(".00004") > 0
    assert 3 * high < chi and high - low + omega < v

    rho = F(".000470")
    assert rho < cofactor_margin
    unsplit_w = 2 * cofactor_margin + rho
    assert unsplit_w == F(".001440")
    ratios, inflation = switch_order_ratios()
    lower_pay = F(".005210087751")
    upper_cost = F(25, 7) * (F(".057003682097") + F(".000009033389"))
    assert upper_cost < F(".204")
    assert lower_pay > F(".005210")
    remainder_after_larger_cost = lower_pay - F(".204") * (inflation - 1)
    assert remainder_after_larger_cost > F(".005100")

    for target, switch_ratio in zip((F(".000190"), F(".000230")), ratios):
        checked_switch_ratio = switch_ratio - F(".000001")
        full_square_ratio = min(F(".00071"), checked_switch_ratio)
        nested = min(
            rho / 2 - target,
            cofactor_margin / 2 - target,
            (unsplit_w - 5 * target) / 6,
        )
        uniform_margin = min(
            full_square_margin(target, full_square_ratio),
            nested,
            1 - cut - target,
            1 - small_period - target,
            1 - first_period - target,
            1 - second_period - target,
        )
        assert uniform_margin > F(".000001")
        print(f"relative cutoff {dec(target)}: strict margin at least {dec(uniform_margin)}")

    print(f"Type I periods {dec(small_period)}, {dec(first_period)}, {dec(second_period)}")
    print(f"unsplit nested W exponent {dec(unsplit_w)}")
    print(f"switched ratio minima over 12000 cells: {dec(ratios[0])}, {dec(ratios[1])}")
    print(f"maximum switched cost inflation {inflation}")
    print(f"lower budget after decreased auxiliary level exceeds {dec(remainder_after_larger_cost)}")
    print("All margins passed in Fraction arithmetic.")


if __name__ == "__main__":
    main()
