"""Rational positivity certificate for the dimension-two Richert bracket."""

from fractions import Fraction as F

from recalculate_chen_levels import log_bounds


UNITS = 10**15
THETA = F(19, 20)
GAMMA = F(19, 100)
BETA_UPPER = F(427, 100)
LAST_PRIME_EXPONENT = F(1, 3)


def upper_sieve_bounds(s):
    """Bounds for F_2(s)/(8 exp(2 EulerGamma)), for 2 <= s <= 4."""
    assert 2 <= s <= 4
    log_lo, log_hi = log_bounds(s / 2)
    quadratic = 4 * (s - 1)**2
    return 1 / (quadratic - 2 * s * s * log_lo), 1 / (
        quadratic - 2 * s * s * log_hi
    )


def lower_sifting_bound(steps):
    # f_2(5)/C = 5^(-2) times the integral of 2t F_2(t-1)/C.
    # Replacing beta_2 by its upper bound can only decrease the integral.
    stride = (5 - BETA_UPPER) / steps
    acc = 0
    for index in range(steps):
        left = BETA_UPPER + index * stride
        right = left + stride
        cell = F(2, 25) * left * upper_sieve_bounds(right - 1)[0] * stride
        units = cell * UNITS
        acc += units.numerator // units.denominator
    return F(acc, UNITS)


def upper_penalty_bound(steps):
    stride = (LAST_PRIME_EXPONENT - GAMMA) / steps
    acc = 0
    for index in range(steps):
        left = GAMMA + index * stride
        right = left + stride
        sieve_upper = upper_sieve_bounds((THETA - right) / GAMMA)[1]
        cell = 2 * (1 / left - 3) * sieve_upper * stride
        units = cell * UNITS
        acc += -(-units.numerator // units.denominator)
    return F(acc, UNITS)


if __name__ == "__main__":
    steps = 1024
    lower = lower_sifting_bound(steps)
    upper = upper_penalty_bound(steps)
    certified_gain = lower - upper
    assert THETA / GAMMA == 5
    assert F(8, 9) + F(76 - 3, 4) > THETA / (1 - THETA)
    assert certified_gain > F(17, 10_000)
    print("theta=19/20, gamma=19/100, y=N^(1/3), beta_2 < 427/100.")
    print(f"Lower main term / C >= {float(lower):.12f} (C=8 exp(2 EulerGamma)).")
    print(f"Upper penalty / C <= {float(upper):.12f}.")
    print(f"Signed bracket / C >= {float(certified_gain):.12f} > 0.0017.")
