"""Check the odd-tail polynomial and enclose its complete depth-three charge."""

from fractions import Fraction as Q
from math import prod

from check_chen_first_crossing import (
    EARLY_STOP,
    GAMMA,
    LEVEL,
    START,
    THRESHOLD,
    coefficient,
    first_crossing,
    subsets,
    verify_euler_bound,
)


ROWS = 128
SCALE = 10**16
GAP = LEVEL - THRESHOLD


def check_finite_tail():
    q = 101
    prefix = (83, 79, 73)
    k = q * prod(prefix)
    crossing = (k + q * prod(prefix[:2])) // 2
    primes = (29, 23, 19, 17, 13, 11, 7, 5, 3)
    words = tuple(subsets(primes))
    positive_patterns = 0
    for level, auxiliary_level in ((6_000, 4_500), (12_000, 12_000), (50_000, 100_000)):
        assert all(p < prefix[-1] for p in primes)
        assert prefix[-1] ** 2 < 5_500 < level
        assert first_crossing(prefix, q, crossing) == prefix
        assert coefficient(prefix, level * k, q) == -1
        lower = {word: coefficient(word, level, 1, 0) for word in words}
        upper = {word: coefficient(word, auxiliary_level, 1) for word in words}
        lower_at_small_level = {word: coefficient(word, 5_500, 1, 0) for word in words}
        for word in words:
            assert coefficient(prefix + word, level * k, q) == -lower[word]

        difference_model = Q(0)
        tilted_model = Q(0)
        unconditioned_mass = Q(1, prod(primes))
        for pattern in words:
            divisor_words = tuple(subsets(pattern))
            lower_value = sum(lower[word] for word in divisor_words)
            upper_value = sum(upper[word] for word in divisor_words)
            low_value = sum(lower_at_small_level[word] for word in divisor_words)
            rough = int(not pattern)
            gap = upper_value - lower_value
            assert lower_value <= rough <= upper_value
            assert low_value <= rough
            assert -lower_value <= gap
            assert -lower_value <= gap - low_value
            positive_patterns += int(lower_value < 0)
            rest = tuple(p for p in primes if p not in pattern)
            mass = Q(prod(p - 2 for p in rest), prod(p - 1 for p in primes))
            difference_model += mass * gap
            # Weight the original CRT law by the conditional left density.
            crt_mass = unconditioned_mass * prod(p - 1 for p in rest)
            left_tilt = prod(Q(p, p - 1) for p in pattern)
            left_tilt *= prod(Q(p * (p - 2), (p - 1)**2) for p in rest)
            tilted_model += crt_mass * left_tilt * gap

        divisor_model = sum(
            Q(upper[word] - lower[word], prod(p - 1 for p in word)) for word in words
        )
        assert difference_model == divisor_model == tilted_model
    assert positive_patterns > 0
    print(f"Finite odd tails: 3 levels, {3 * len(words)} divisor words and patterns, {positive_patterns} with -L > 0")
    print("Exact weighted defect agrees in the divisor, Bernoulli and tilted CRT models")


def upper_rectangles(end, rho, auxiliary_level):
    assert EARLY_STOP == Q(".4685") and START == Q(".2855")
    assert START < end <= Q(".330")
    assert LEVEL <= auxiliary_level and rho + auxiliary_level < 1
    t_max = (end - START) / 3
    u_min = (LEVEL - end) / 3
    g_min = GAP / 2 - t_max
    r_max = 3 * GAP / 2
    assert g_min > Q(".0156") and GAP / g_min < 4
    assert u_min - t_max > Q(".0618") > r_max / 3
    if auxiliary_level == LEVEL:
        assert GAP / g_min < 3
    else:
        assert 2 + 3 * (auxiliary_level - LEVEL) / r_max > 3

    prefactor = 2 / rho
    du = (end - START) / ROWS
    dz = Q(1, ROWS)
    total = 0
    for i in range(ROWS):
        u_lo = START + i * du
        u_hi = u_lo + du
        t_hi = (u_hi - START) / 3
        minimum_u = (LEVEL - u_hi) / 3
        for j in range(ROWS):
            z_lo, z_hi = j * dz, (j + 1) * dz
            t = t_hi * z_hi
            g = GAP / 2 - t_hi * (1 - z_lo)
            r_min = g + GAP
            s = GAP / g

            ell = t / minimum_u
            log_upper = ell + ell**2 / 2 + ell**3 / (3 * (1 - ell))
            outer = t_hi / u_lo * log_upper / (2 * minimum_u - t) * GAMMA / r_min
            atanh_arg = (s - 2) / (s + 2)
            integral_f_lower = 2 * (s - 2)**2 / (s * (s + 2)) + Q(4, 3) * atanh_arg**3
            if auxiliary_level == LEVEL:
                integral_f_upper = 2 * atanh_arg + 2 * atanh_arg**3 / (3 * (1 - atanh_arg**2))
            else:
                integral_f_upper = (s - 2) / 3
            inner = prefactor * integral_f_upper - (prefactor - 1) * integral_f_lower
            assert inner >= 0
            value = Q(25, 7) * outer * inner * du * dz * SCALE
            total += -(-value.numerator // value.denominator)
    return Q(total, SCALE)


def check_budgets():
    cases = (
        ("Fibonacci", Q(".305"), Q(".021"), Q(".560"), Q(".000691"), Q(".000194"), Q(".001")),
        ("Fibonacci", Q(".310"), Q(".021"), Q(".560"), Q(".001759"), Q(".000194"), Q(".002")),
        ("Full levels", Q(".330"), Q(".398"), Q(".600"), Q(".000816"), Q(".000949"), Q(".002")),
    )
    assert cases[0][2] + cases[0][3] == Q(".581") < Q(25, 43)
    assert cases[2][2] + cases[2][3] == Q(".998")
    for name, end, rho, level, bound, old, budget in cases:
        enclosure = upper_rectangles(end, rho, level)
        assert enclosure < bound
        assert bound + old < budget
        print(f"{name} to {float(end):.3f}: {enclosure} < {float(bound):.6f}, combined < {float(bound + old):.6f}")


if __name__ == "__main__":
    check_finite_tail()
    verify_euler_bound()
    check_budgets()
