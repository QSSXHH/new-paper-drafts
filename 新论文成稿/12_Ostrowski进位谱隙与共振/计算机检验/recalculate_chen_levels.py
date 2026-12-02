"""Recompute the Chen bracket and enclose its sign by rational arithmetic.

Run with Python 3.10+ from any working directory. The numerical columns use
Simpson quadrature. The sign tests use integer endpoint bounds and a rational
series remainder for the logarithms. No external modules are required.
"""

from fractions import Fraction
from math import exp, log


SCALE = 10**18
EULER_EXP = exp(0.5772156649015329)
THIRD = Fraction(1, 3)


def ceil_div(numerator, denominator):
    return -(-numerator // denominator)


def scaled_floor(value):
    return value.numerator // value.denominator


def scaled_ceil(value):
    return ceil_div(value.numerator, value.denominator)


class LinearSieveBounds:
    """Integer enclosures for sF(s)/(2e^gamma) and sf(s)/(2e^gamma)."""

    def __init__(self, mesh=16_000, largest_argument=6):
        self.mesh = mesh
        size = largest_argument * mesh + 1
        upper_lower = [SCALE] * size
        upper_upper = [SCALE] * size
        lower_lower = [0] * size
        lower_upper = [0] * size
        for right in range(2 * mesh + 1, size):
            # On a mesh cell, each integrated numerator is nondecreasing.
            # The denominator s-1 lies between left_delay/mesh and right_delay/mesh.
            left_delay = right - 1 - mesh
            right_delay = right - mesh
            lower_lower[right] = lower_lower[right - 1] + upper_lower[left_delay] // right_delay
            lower_upper[right] = lower_upper[right - 1] + ceil_div(upper_upper[right_delay], left_delay)
            if right > 3 * mesh:
                upper_lower[right] = upper_lower[right - 1] + lower_lower[left_delay] // right_delay
                upper_upper[right] = upper_upper[right - 1] + ceil_div(lower_upper[right_delay], left_delay)
        self.upper = upper_lower, upper_upper
        self.lower = lower_lower, lower_upper

    def numerator_bounds(self, values, left, right):
        return values[0][scaled_floor(left * self.mesh)], values[1][scaled_ceil(right * self.mesh)]

    def prime_bracket(self, level_a, gamma, y, steps=24_000):
        """Enclose the two prime-side terms divided by 2e^gamma."""
        assert y + gamma < level_a
        lower, upper = self.numerator_bounds(self.lower, level_a / gamma, level_a / gamma)
        lower = Fraction(lower) / (level_a / gamma)
        upper = Fraction(upper) / (level_a / gamma)
        penalty_lower = 0
        penalty_upper = 0
        left = gamma
        step = (y - gamma) / steps
        for index in range(1, steps + 1):
            right = gamma + index * step
            small_s = (level_a - right) / gamma
            large_s = (level_a - left) / gamma
            fl, fu = self.numerator_bounds(self.upper, small_s, large_s)
            penalty_lower += scaled_floor(fl * step / (right * large_s))
            penalty_upper += scaled_ceil(fu * step / (left * small_s))
            left = right
        return (lower - Fraction(penalty_upper, 2)) / SCALE, (upper - Fraction(penalty_lower, 2)) / SCALE


def log_bounds(argument, terms=12):
    assert argument >= 1
    ratio = (argument - 1) / (argument + 1)
    square = ratio * ratio
    power = ratio
    partial = Fraction(0)
    for index in range(terms):
        partial += 2 * power / (2 * index + 1)
        power *= square
    tail = 2 * power / ((2 * terms + 1) * (1 - square))
    return partial, partial + tail


def branch_bounds(left, right, ratio, steps=8_000):
    """Enclose a branch integral using monotone Darboux sums."""
    if right <= left:
        return Fraction(0), Fraction(0)
    assert 0 < left < right <= THIRD
    stride = (right - left) / steps
    left_sum = 0
    right_sum = 0
    for index in range(steps + 1):
        u = left + index * stride
        lower, upper = log_bounds(ratio(u))
        weight = SCALE * stride / (u * (1 - u))
        if index:
            left_sum += scaled_floor(weight * lower)
        if index < steps:
            right_sum += scaled_ceil(weight * upper)
    return Fraction(left_sum, SCALE), Fraction(right_sum, SCALE)


def switching_bounds(gamma, y):
    low, high = branch_bounds(gamma, min(y, 1 - 2 * y), lambda u: (1 - u - y) / y)
    low_prime, high_prime = branch_bounds(y, THIRD, lambda u: (1 - 2 * u) / u)
    return gamma * (low + 2 * low_prime) / 2, gamma * (high + 2 * high_prime) / 2


def simpson(function, left, right, steps=256):
    if right <= left:
        return 0.0
    stride = (right - left) / steps
    total = function(left) + function(right)
    for index in range(1, steps):
        total += (4 if index % 2 else 2) * function(left + index * stride)
    return total * stride / 3


def upper_sieve(s):
    return 2 * EULER_EXP / s * (1 + simpson(lambda t: log(t - 2) / (t - 1), 3, s))


def lower_sieve(s):
    return 2 * EULER_EXP / s * (
        log(s - 1) + simpson(lambda t: log(t - 2) * log((s - 1) / t) / (t - 1), 3, s - 1)
    )


def numeric_bracket(level_a, gamma, y):
    assert 2 < level_a / gamma <= 6 and y + gamma < level_a
    split = max(gamma, min(y, level_a - 3 * gamma))
    penalty = lambda u: upper_sieve((level_a - u) / gamma) / u
    prime_term = lower_sieve(level_a / gamma) - (
        simpson(penalty, gamma, split) + simpson(penalty, split, y)
    ) / 2
    main_r = simpson(lambda u: log((1 - u - y) / y) / (u * (1 - u)), gamma, min(y, 1 - 2 * y))
    main_r_prime = simpson(lambda u: log((1 - 2 * u) / u) / (u * (1 - u)), y, 1 / 3)
    switch_term = EULER_EXP * gamma * (main_r + 2 * main_r_prime)
    return prime_term, switch_term, main_r, main_r_prime


def show_sample(label, a, gamma, y, b=None):
    prime, switch, first_branch, second_branch = numeric_bracket(float(a), float(gamma), float(y))
    print(f"{label}: A={float(a):.6f}, gamma={float(gamma):.6f}, y={float(y):.6f}")
    print(f"  I3={first_branch:.11f}, I3_prime={second_branch:.11f}, A_star={prime:.11f}")
    if switch:
        print(f"  C_B={switch:.11f}, common B threshold={switch / prime:.11f}")
    if b is not None:
        print(f"  B={float(b):.6f}, Phi={prime - switch / float(b):+.11f}")
    elif not switch:
        print(f"  both switching branches vanish, Phi={prime:+.11f}")


def certify(label, sieve, a, gamma, y, switch_bounds, level_b, lower_limit=None, upper_limit=None):
    prime_l, prime_u = sieve.prime_bracket(a, gamma, y)
    switch_l, switch_u = switch_bounds
    if level_b is None:
        assert switch_l == switch_u == 0
        phi_l, phi_u = prime_l, prime_u
    else:
        phi_l = prime_l - switch_u / level_b
        phi_u = prime_u - switch_l / level_b
    print(f"  {label}, rigorous Phi/(2e^gamma): [{float(phi_l):+.8f}, {float(phi_u):+.8f}]")
    if lower_limit is not None:
        assert phi_l > lower_limit
    if upper_limit is not None:
        assert phi_u < upper_limit


def main():
    old_gamma = Fraction(2, 21)
    old_y = Fraction(197, 600)
    easy_gamma = Fraction(1, 10)
    one_branch_y = Fraction(2, 5)
    no_branch_y = Fraction(451, 1000)
    feasible_b = Fraction(79, 400)
    print("Numerical reconstruction")
    show_sample("Original", Fraction(99, 200), old_gamma, old_y, Fraction(49, 100))
    show_sample("Original near BV endpoint", Fraction(1, 2), old_gamma, old_y, THIRD)
    show_sample("Original formal high level", Fraction(9, 16), old_gamma, old_y, Fraction(1, 4))
    show_sample("Changed cutoffs, original A", Fraction(99, 200), Fraction(93, 1000),
                Fraction(173, 500), Fraction(39, 100))
    show_sample("Only R, conditional A", Fraction(53, 100), easy_gamma, one_branch_y, feasible_b)
    show_sample("Neither branch, conditional A", Fraction(14, 25), easy_gamma, no_branch_y)

    print("Rational sign certificates (displayed endpoints rounded to eight decimals)")
    sieve = LinearSieveBounds()
    original_switch = switching_bounds(old_gamma, old_y)
    certify("Original A=9/16 and B=1/4", sieve, Fraction(9, 16), old_gamma, old_y,
            original_switch, Fraction(1, 4), upper_limit=Fraction(-1, 100))
    certify("Original limiting A=1/2 and B=1/3", sieve, Fraction(1, 2), old_gamma, old_y,
            original_switch, THIRD, upper_limit=Fraction(-1, 125))
    certify("Only R", sieve, Fraction(53, 100), easy_gamma, one_branch_y,
            switching_bounds(easy_gamma, one_branch_y), feasible_b, lower_limit=Fraction(1, 3400))
    certify("Neither branch", sieve, Fraction(14, 25), easy_gamma, no_branch_y,
            switching_bounds(easy_gamma, no_branch_y), None, lower_limit=Fraction(1, 850))


if __name__ == "__main__":
    main()
