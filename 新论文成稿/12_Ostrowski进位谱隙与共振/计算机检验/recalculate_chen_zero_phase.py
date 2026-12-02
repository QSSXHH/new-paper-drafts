"""Certify the split Chen prime-side levels with rational endpoint bounds.

Run with python -B recalculate_chen_zero_phase.py.
"""

from fractions import Fraction
from math import log

from recalculate_chen_levels import (
    EULER_EXP,
    SCALE,
    LinearSieveBounds,
    branch_bounds,
    lower_sieve,
    scaled_ceil,
    scaled_floor,
    simpson,
    upper_sieve,
)


BASE = Fraction("0.499")
GAMMA = Fraction("0.108")
Y = Fraction("0.381")
SPECTRAL_EXPONENT = Fraction(7, 32)


def add_intervals(first, second):
    return first[0] + second[0], first[1] + second[1]


def normalized_f(sieve, argument):
    left, right = sieve.numerator_bounds(sieve.lower, argument, argument)
    return Fraction(left, SCALE) / argument, Fraction(right, SCALE) / argument


def normalized_penalty(sieve, gamma, left, right, level, steps=6_000):
    """Enclose half the prime-side upper integral divided by 2e^gamma_E."""
    assert level - right > gamma
    step = (right - left) / steps
    low, high = 0, 0
    u0 = left
    for index in range(1, steps + 1):
        u1 = left + index * step
        small_s, large_s = (level - u1) / gamma, (level - u0) / gamma
        lower, upper = sieve.numerator_bounds(sieve.upper, small_s, large_s)
        low += scaled_floor(lower * step / (u1 * large_s))
        high += scaled_ceil(upper * step / (u0 * small_s))
        u0 = u1
    return Fraction(low, 2 * SCALE), Fraction(high, 2 * SCALE)


def numeric_penalty(gamma, left, right, level):
    gamma, left, right, level = map(float, (gamma, left, right, level))
    split = max(left, min(right, level - 3 * gamma))

    def integrand(u):
        return upper_sieve((level - u) / gamma) / (2 * u)

    return simpson(integrand, left, split) + simpson(integrand, split, right)


def profile(middle_level):
    endpoints = [GAMMA, Fraction(".125"), Fraction(".219"), Fraction(".225"),
                 Fraction(".230"), Fraction(".330"), Y]
    levels = [BASE, Fraction(".56"), Fraction(".551"), Fraction(".544"),
              middle_level, BASE]
    return list(zip(endpoints[:-1], endpoints[1:], levels))


def check_factorization_margins():
    for left, right, level in profile(Fraction(".56"))[1:4]:
        # The three affine bounds in Lichtman's (6.2) reach their minima
        # at the left endpoint for the first one and at the right for the others.
        limit = min(
            (1 + left) / 2,
            (1 - (Fraction(3, 2) - 2 * SPECTRAL_EXPONENT) * right)
            / (1 + SPECTRAL_EXPONENT),
            1 - (SPECTRAL_EXPONENT + 3 * right) / 2,
        )
        assert level < limit and 2 * right < level and GAMMA + right < level
        print(f"Factorization band [{float(left):.3f},{float(right):.3f}): "
              f"level {float(level):.3f} < {float(limit):.6f}")


def switching_level(endpoint):
    if endpoint <= Fraction(1, 5):
        theoretical_limit = (1 - endpoint) / 4
    else:
        theoretical_limit = (1 - 2 * endpoint) / 3
    return theoretical_limit - Fraction(1, 2000)


def switched_loss():
    lower, upper = Fraction(0), Fraction(0)
    numeric = 0.0
    for index in range(13):
        left = GAMMA + Fraction(index, 100)
        right = left + Fraction(1, 100)
        level = switching_level(right)
        assert 4 * level + right < 1 and 3 * level + 2 * right < 1
        raw_lower, raw_upper = branch_bounds(left, right, lambda u: (1 - u - Y) / Y, steps=1_000)
        lower += GAMMA * raw_lower / (2 * level)
        upper += GAMMA * raw_upper / (2 * level)
        ratio = lambda u: log((1 - u - float(Y)) / float(Y)) / (u * (1 - u))
        numeric += EULER_EXP * float(GAMMA / level) * simpson(ratio, float(left), float(right))
    return lower, upper, numeric


def display(label, low, high, numeric):
    print(f"{label}: numerical Phi={numeric:+.9f}")
    print(f"  rational interval for Phi/(2e^gamma_E): [{float(low):+.9f}, {float(high):+.9f}]")


def main():
    check_factorization_margins()
    sieve = LinearSieveBounds()
    switch_low, switch_high, switch_numeric = switched_loss()
    f_low, f_high = normalized_f(sieve, BASE / GAMMA)
    print(f"13 switching bands, total loss in Phi units: {switch_numeric:.9f}")
    for middle_level in map(Fraction, [".56", ".557", ".555", ".499"]):
        penalty_bounds = (Fraction(0), Fraction(0))
        penalty_numeric = 0.0
        for left, right, level in profile(middle_level):
            penalty_bounds = add_intervals(
                penalty_bounds, normalized_penalty(sieve, GAMMA, left, right, level)
            )
            penalty_numeric += numeric_penalty(GAMMA, left, right, level)
        low = f_low - penalty_bounds[1] - switch_high
        high = f_high - penalty_bounds[0] - switch_low
        numeric = lower_sieve(float(BASE / GAMMA)) - penalty_numeric - switch_numeric
        display(f"Remaining q band level {float(middle_level):.3f}", low, high, numeric)
        if middle_level == Fraction(".56"):
            assert low > Fraction(1, 1_000)
        elif middle_level == Fraction(".557"):
            assert low > Fraction(1, 3_400)
        else:
            assert high < 0

    gamma = Fraction(".1")
    for y, upper_level, switch_level, required in [
        (Fraction(".4"), Fraction(".53"), Fraction(".1975"), Fraction(0)),
        (Fraction(".451"), Fraction(".56"), None, Fraction(3, 3_400)),
    ]:
        penalty_low, penalty_high = normalized_penalty(
            sieve, gamma, gamma, y, upper_level, steps=24_000
        )
        f_low, f_high = normalized_f(sieve, BASE / gamma)
        loss_low, loss_high = Fraction(0), Fraction(0)
        loss_numeric = 0.0
        if switch_level is not None:
            raw_low, raw_high = branch_bounds(gamma, 1 - 2 * y, lambda u: (1 - u - y) / y)
            loss_low, loss_high = gamma * raw_low / (2 * switch_level), gamma * raw_high / (2 * switch_level)
            loss_numeric = EULER_EXP * float(gamma / switch_level) * simpson(
                lambda u: log((1 - u - float(y)) / float(y)) / (u * (1 - u)),
                float(gamma), float(1 - 2 * y),
            )
        low, high = f_low - penalty_high - loss_high, f_high - penalty_low - loss_low
        numeric = lower_sieve(float(BASE / gamma)) - numeric_penalty(gamma, gamma, y, upper_level) - loss_numeric
        display(f"Original variant y exponent {float(y):.3f} with lowered H0", low, high, numeric)
        assert low > required


if __name__ == "__main__":
    main()
