from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations
from math import comb
from random import Random


def verify_power_margins(delta):
    tau = 1 + delta / 100
    harmonic = F(1, 4) + 2 * delta
    lower = F(1, 4) + 4 * delta
    upper = F(1, 2) - 8 * delta
    small_modulus = delta / 90
    type_i = small_modulus + tau * (harmonic + 1 - lower + small_modulus)
    type_ii = 2 * small_modulus + max(
        2 * harmonic + 1 + upper,
        harmonic + 1 + tau * (1 - lower),
    ) / 2
    width_margin = 3 * delta / 4 - 2 * delta**2
    assert type_i < 1 - delta
    assert type_ii < 1 - delta / 2
    assert width_margin > delta / 2
    assert tau * (harmonic + F(1, 2) + 6 * delta) < 1 - delta
    assert 5 * (upper - lower) > 1 > 3 * lower + 2 * lower - upper
    assert (F(1, 2) + 6 * delta) / 3 < F(17, 100) < upper - lower
    print(
        f"delta={delta}: normalized margins "
        f"Type I {(1 - type_i) / delta}, Type II {(1 - type_ii) / delta}, "
        f"window {(width_margin / delta)}"
    )


def has_paid_group(sizes, lower, upper):
    if max(sizes) >= lower:
        return True
    reachable = 1
    for exponent in sizes:
        reachable |= reachable << exponent
    bracket = ((1 << (upper - lower + 1)) - 1) << lower
    return (reachable & bracket) != 0


def has_quarter_gate(sizes, lower, upper):
    big = [exponent for exponent in sizes if exponent > upper - lower]
    if len(big) != 4:
        return False
    big.sort()
    tiny = sum(sizes) - sum(big)
    return tiny + big[-1] < lower and big[0] + big[1] > upper


def verify_quarter_gate():
    # A coarser integer mesh tests the combinatorial lemma, not its analytic hypotheses.
    scale = 4000
    lower, upper = 1004, 1992
    cases = 0
    unresolved = 0
    for total in [scale, scale + 1]:
        for big in combinations_with_replacement(range(988, 1006), 4):
            tiny = total - sum(big)
            if tiny < 0:
                continue
            for tail in [(tiny,), (tiny // 2, tiny - tiny // 2)]:
                sizes = (*big, *tail)
                paid = has_paid_group(sizes, lower, upper)
                gate = has_quarter_gate(sizes, lower, upper)
                assert paid != gate, sizes
                cases += 1
                unresolved += gate
    fixed_random = Random(13)
    for _ in range(6000):
        bars = sorted([0, scale, *(fixed_random.randrange(scale + 1) for _ in range(20))])
        sizes = [right - left for left, right in zip(bars, bars[1:])]
        paid = has_paid_group(sizes, lower, upper)
        gate = has_quarter_gate(sizes, lower, upper)
        assert paid != gate, sizes
        cases += 1
        unresolved += gate
    assert unresolved > 0
    print(f"quarter gate versus exact subset sums: {cases} tuples, {unresolved} unresolved")


def verify_slot_counts():
    hb_coefficients = [0, 3, -3, 1]
    for large in [1, 2]:
        log_on_large = sum(
            hb_coefficients[order] * comb(order - 1, large - 1)
            for order in range(large, 4)
        )
        log_on_small = sum(
            hb_coefficients[order] * comb(order - 1, large)
            for order in range(large + 1, 4)
        )
        assert log_on_large == (-1) ** (large - 1)
        assert log_on_small == (-1) ** large
        print(f"HB slot sums at {large} large factors: {log_on_large}, {log_on_small}")


def verify_signed_symmetries():
    # Positive rational values stand for the four individual logarithms.
    archives = [
        [(31, 3), (33, 4), (37, 5), (41, 7)],
        [(15, 1), (17, 19), (19, 3), (24, 500)],
    ]
    expected = (F(1, 8), F(1, 4), F(-1, 8))
    for data in archives:
        totals = [F(0), F(0), F(0)]
        for ((a, la), (b, lb), (c, lc), (d, ld)) in permutations(data):
            assert a * b != c * d
            if a * b < c * d:
                totals[0] += F(la, la + lb) * F(lc, lc + ld)
            if b < a:
                totals[1] += F(lc, lc + ld)
            if b < a and b < c < d:
                totals[2] -= 1
        means = tuple(value / 24 for value in totals)
        assert means == expected
        assert sum(means) == F(1, 4)
    print(f"central d=1 signed coefficients: {expected}, total {sum(expected)}")


if __name__ == "__main__":
    for delta in [F(1, 10**7), F(1, 2 * 10**7), F(1, 10**12)]:
        verify_power_margins(delta)
    verify_quarter_gate()
    verify_slot_counts()
    verify_signed_symmetries()

