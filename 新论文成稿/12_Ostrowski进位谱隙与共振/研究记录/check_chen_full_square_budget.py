"""Rational budget for the digital Chen half-weight with true level .499."""

from fractions import Fraction as Q
from itertools import product
from math import factorial
from pathlib import Path
import sys


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "计算机检验"))
from recalculate_chen_levels import (
    SCALE, LinearSieveBounds, log_bounds, scaled_ceil, scaled_floor,
)
from recalculate_chen_zero_phase import normalized_f, normalized_penalty
from check_chen_first_crossing import verify_euler_bound


GAMMA = Q(".082")
Y = Q(".332")
A = Q(".3329")
D = Q(".499")
BETA = Q(".333")
ETA = Q(".999")
LEFT_LEVEL = Q(".499")
CUTS = ((Q(".295"), 14), (Q(".3325"), 18))
SWITCH_ROWS = 12_000
REPORT = 10**12


def rectangle_primitive(w, lower, upper):
    if upper <= lower:
        return Q(0)
    assert 0 < lower < upper < w
    ratio = upper * (w - lower) / (lower * (w - upper))
    return log_bounds(ratio, terms=14)[1] / w


def switched_upper():
    """Upper enclosure after dividing by 2 exp(gamma_E)."""
    start, end = Y, 1 - GAMMA - Y
    length = (end - start) / SWITCH_ROWS
    one_small = all_large = 0
    for i in range(SWITCH_ROWS):
        low, high = start + i * length, start + (i + 1) * length
        balance = min(low, 1 - high)
        level = min(Q(".498"), Q(".998") * balance)
        assert 0 < level < ETA * balance and level < Q(".5")
        w = 1 - high
        local_mid = rectangle_primitive(w, max(GAMMA, 1 - 2 * high), min(Y, 1 - Y - low))
        local_large = rectangle_primitive(w, max(Y, 1 - 2 * high), (1 - low) / 2)
        multiplier = SCALE * GAMMA * length / (2 * low * level)
        one_small += scaled_ceil(multiplier * local_mid)
        all_large += scaled_ceil(2 * multiplier * local_large)
    return Q(one_small, SCALE), Q(all_large, SCALE)


def core_costs():
    assert 2 * log_bounds(Q(2), terms=24)[1] + log_bounds(Y / (4 * GAMMA), terms=24)[1] < Q(3, 2)
    assert D + LEFT_LEVEL == Q(".998")
    costs = []
    previous = GAMMA
    for kappa, depth in CUTS:
        omega = (BETA - kappa) / (depth + 1)
        assert 0 < omega < previous
        previous = omega
        cost = (2 / LEFT_LEVEL - 1) * Q(3, 2) * Q(25, 7) * GAMMA**2 * (depth + 1)
        cost /= (BETA - kappa)**2 * factorial(depth)
        costs.append(cost)
        print(f"small-core cut ({kappa}, {omega}): charge <= {scaled_ceil(cost * REPORT)} / 10^12")
    assert Y < CUTS[-1][0] < BETA
    return sum(costs)


def check_levels_and_euler_lower_bound():
    u = Q(".3334")
    assert A < BETA < ETA * u
    assert 2 * u + BETA < Q(".99995")**2 < 1
    assert D < Q(".5") and D - Y > GAMMA
    assert GAMMA + 3 * Y > 1 and 4 * Y > 1 and 3 * Y < 1
    # H_n - log(n+1) < gamma_E, with the logarithm bounded from above.
    argument = Q(89, 50) * 1001 / 1024
    logarithm = 10 * log_bounds(Q(2), terms=24)[1] + log_bounds(argument, terms=24)[1]
    assert sum(Q(1, j) for j in range(1, 1001)) > logarithm
    print("Euler constant: rational proof of 2 exp(gamma_E) > 89/25")


def check_residual_cells():
    width = Q(".0001")
    for center in ((".312", ".055"), (".285", ".066", ".062")):
        for corner in product(*[(Q(x) - width, Q(x) + width) for x in center]):
            u, *word = corner
            assert GAMMA < u < Y
            assert GAMMA > word[0] and all(a > b for a, b in zip(word, word[1:]))
            assert all(x > (BETA - CUTS[0][0]) / (CUTS[0][1] + 1) for x in word)
            assert BETA < sum(corner) < D and u + 3 * word[0] < D
    print("Two residual cells: both true signs, all support inequalities strict at every corner")


if __name__ == "__main__":
    check_levels_and_euler_lower_bound()
    verify_euler_bound()
    check_residual_cells()
    sieve = LinearSieveBounds(mesh=48_000)
    lower = normalized_f(sieve, A / GAMMA)[0]
    original_upper = normalized_penalty(sieve, GAMMA, GAMMA, Y, D, steps=48_000)[1]
    one_small, all_large = switched_upper()
    margin = lower - original_upper - one_small - all_large
    net = Q(89, 25) * margin - core_costs() / 2
    assert margin > 0
    assert net > Q(".0051") > Q(".010") / 2
    print(f"lower f/(2 exp(gamma_E)): >= {scaled_floor(lower * REPORT)} / 10^12")
    print(f"original half-penalty/(2 exp(gamma_E)): <= {scaled_ceil(original_upper * REPORT)} / 10^12")
    print(f"one-small switch/(2 exp(gamma_E)): <= {scaled_ceil(one_small * REPORT)} / 10^12")
    print(f"all-large switch/(2 exp(gamma_E)): <= {scaled_ceil(all_large * REPORT)} / 10^12")
    print(f"true budget after two small-core charges: >= {scaled_floor(net * REPORT)} / 10^12")
    print("PASS: .010 in the true upper remainder still leaves a positive Chen bracket")
