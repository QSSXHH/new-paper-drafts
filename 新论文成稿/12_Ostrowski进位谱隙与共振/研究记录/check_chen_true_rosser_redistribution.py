"""Exact scale and Rosser-support checks for the adaptive-cutoff proof."""

from decimal import Decimal, localcontext
from fractions import Fraction


def decimal(value):
    with localcontext() as context:
        context.prec = 120
        exact = Decimal(value.numerator) / Decimal(value.denominator)
        text = format(exact, "f")
    return text.rstrip("0").rstrip(".") if "." in text else text


D = Fraction(".499")
Q_MAX = Fraction(".332")
CHI = Fraction(".9999")
DELTA = Fraction(".0001")
U = Fraction(".001")
A = Fraction(".1687")
B = Fraction(".3322")
NU = Fraction(".4992")
V = Fraction(".4995")
OMEGA = Fraction(".0002")
ETA = Fraction(".9998")
MODULUS_SPLIT = Fraction(".333")


def check_uniform_margins():
    cutoff = (1 + CHI) / 2
    first_type_one = U + V + D
    second_type_one = 2 * B - A + D + 2 * OMEGA
    low_width_margin = CHI - 2 * D - 2 * DELTA
    high_width_margin = CHI - D - NU - 2 * DELTA
    low_stop = CHI - D - Q_MAX - DELTA
    new_other_leg = (CHI - B) / 2
    assert 0 < DELTA < U < A < B < NU < V < cutoff < 1
    assert D < NU < Fraction(1, 2)
    assert first_type_one < 1
    assert ETA < 1 and ETA * NU > D
    assert 0 < OMEGA < V - (B - A)
    assert second_type_one < 1
    assert 3 * B < CHI and new_other_leg > B
    assert DELTA < MODULUS_SPLIT - Q_MAX and A < MODULUS_SPLIT
    assert U - DELTA > DELTA and A < low_stop
    assert B > Q_MAX + DELTA
    assert low_width_margin > 0 and high_width_margin > 0
    assert MODULUS_SPLIT < cutoff * Fraction(".3332") < Fraction(1, 3)
    print("Uniform analytic margins")
    print(f"  product cutoff {decimal(cutoff)}; low-modulus cutoff {decimal(MODULUS_SPLIT)}")
    print(f"  initial and adaptive Type I {decimal(first_type_one)}, {decimal(second_type_one)}")
    print(f"  full-square exponent {decimal(ETA * NU)} > {decimal(D)}")
    print(f"  low/high window surplus over gap {decimal(low_width_margin)}, {decimal(high_width_margin)}")
    print(f"  low coverage endpoint at least {decimal(low_stop)}")
    print(f"  regrouped legs at least {decimal(B + OMEGA)}, {decimal(new_other_leg)} before dyadic losses")


def subset_sums(atoms):
    values = {Fraction(0)}
    for atom in atoms:
        values |= {prior + atom for prior in values}
    return sorted(values)


def consecutive_gap(values):
    return max((y - x for x, y in zip(values, values[1:])), default=Fraction(0))


def odd_tests(word, leading):
    return [leading + sum(word[:i]) + 3 * word[i] for i in range(0, len(word), 2)]


def check_tail_defects(word, leading):
    kappa = leading + sum(word)
    slack = D - kappa
    assert slack > 0
    assert all(test < D for test in odd_tests(word, leading))
    for i, atom in enumerate(word):
        assert atom - sum(word[i + 1:]) < slack


def merge(intervals):
    result = []
    for start, stop in sorted(intervals):
        assert start <= stop
        if result and start <= result[-1][1]:
            result[-1] = result[-1][0], max(result[-1][1], stop)
        else:
            result.append((start, stop))
    return result


def covers(intervals, start, stop):
    return any(left <= start and stop <= right for left, right in merge(intervals))


def check_projection(word, leading):
    kappa = leading + sum(word)
    values = subset_sums(word)
    assert consecutive_gap(values) <= D - kappa
    if kappa <= MODULUS_SPLIT:
        return False

    low = [(gamma + DELTA, gamma + CHI - 2 * kappa - DELTA)
           for gamma in values]
    assert covers(low, U - DELTA, A)
    high = [(kappa - inner + DELTA, CHI - kappa - inner - DELTA)
            for inner in values if inner >= DELTA]
    assert covers(high, B, NU)
    return True


def check_4931_box():
    leading = Fraction(".300")
    word = tuple(map(Fraction, (
        ".060", ".057", ".020", ".019", ".014", ".013", ".0052", ".0049",
    )))
    half_width = Fraction(".00002")
    assert leading + sum(word) == Fraction(".4931")
    assert leading + sum(word) + 9 * half_width == Fraction(".49328")
    assert Fraction(".295") < leading - half_width < leading + half_width < Q_MAX
    assert leading - half_width > Fraction(".082") > word[0] + half_width
    assert all(first - second > 2 * half_width for first, second in zip(word, word[1:]))
    for i, value in enumerate(odd_tests(word, leading)):
        coefficient_total = 2 * i + 4
        assert value + coefficient_total * half_width < D
    assert word[-1] - half_width > max(Fraction(19, 7500), Fraction(1, 38000))
    assert leading + sum(word) - 9 * half_width > MODULUS_SPLIT
    assert leading + word[0] - 2 * half_width > Fraction(".3327")
    assert word[0] - half_width > (D - leading + half_width) / 11
    check_tail_defects(word, leading)

    nested = 0
    for mask in range(1 << (len(word) + 1)):
        retained = tuple(atom for i, atom in enumerate(word) if mask & (1 << i))
        retained_leading = leading if mask & (1 << len(word)) else Fraction(0)
        retained_total = retained_leading + sum(retained)
        removed_total = leading + sum(word) - retained_total
        assert D - (leading + sum(word)) + removed_total == D - retained_total
        nested += check_projection(retained, retained_leading)

    print(".4931 actual nine-band family")
    print("  tests " + " / ".join(map(decimal, odd_tests(word, leading))))
    print("  maximum band exponent .49328; actual sign +1")
    print(f"  {1 << (len(word) + 1)} total projected subsets checked, {nested} above .333")
    return leading, word


def check_near_half_family(leading, word):
    slack = D - leading - sum(word)
    for _ in range(12):
        first, second = Fraction(".30") * slack, Fraction(".29") * slack
        assert word[-1] > first > second > 0
        assert 3 * first < slack
        word += (first, second)
        slack *= Fraction(".41")
        assert slack == D - leading - sum(word)
        check_tail_defects(word, leading)
    print(f"Near-half continuation after 12 pairs has slack {decimal(slack)}")
    print("All scale and support checks passed with Fraction arithmetic.")


if __name__ == "__main__":
    check_uniform_margins()
    check_near_half_family(*check_4931_box())
