"""Enclose the Chen bracket when both original weights use level N^.499."""

from fractions import Fraction

from check_chen_full_square_budget import (
    D,
    GAMMA,
    REPORT,
    Y,
    LinearSieveBounds,
    check_levels_and_euler_lower_bound,
    normalized_f,
    normalized_penalty,
    scaled_ceil,
    scaled_floor,
    switched_upper,
)


if __name__ == "__main__":
    check_levels_and_euler_lower_bound()
    sieve = LinearSieveBounds(mesh=48_000, largest_argument=7)
    lower = normalized_f(sieve, D / GAMMA)[0]
    upper = normalized_penalty(sieve, GAMMA, GAMMA, Y, D, steps=48_000)[1]
    one_small, all_large = switched_upper()
    bracket = lower - upper - one_small - all_large
    assert bracket > 0
    net = Fraction(89, 25) * bracket
    assert net > Fraction(".02385")
    print(f"lower f/(2 exp(gamma_E)): >= {scaled_floor(lower * REPORT)} / 10^12")
    for label, term in (
        ("original half-penalty", upper),
        ("one-small switch", one_small),
        ("all-large switch", all_large),
    ):
        print(f"{label}/(2 exp(gamma_E)): <= {scaled_ceil(term * REPORT)} / 10^12")
    print(f"bracket after both switches: >= {scaled_floor(net * REPORT)} / 10^12")
    print("PASS: both original Rosser supports at level .499, bracket > .02385")
