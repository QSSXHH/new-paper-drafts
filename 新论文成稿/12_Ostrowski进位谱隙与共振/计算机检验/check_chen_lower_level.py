"""Certify the N^.556 lower sieve and the new Chen band endpoints.

Run from this directory with python -B check_chen_lower_level.py.
"""

from fractions import Fraction as Q

from recalculate_chen_levels import log_bounds
from recalculate_chen_zero_phase import (
    BASE,
    GAMMA,
    LinearSieveBounds,
    normalized_f,
    normalized_penalty,
    profile,
    switched_loss,
)

LOWER_LEVEL = Q(".556")
SPECTRAL_EXPONENT = Q(7, 32)
OLD_BRACKET_LOWER = Q(".00112673")
LOWER_GAIN = Q(".0009777898")


def check_prefix_boxes():
    middle_low, middle_high = Q(".113"), Q(".221")
    assert middle_high == middle_low + GAMMA
    assert middle_high + Q(1, 3) < LOWER_LEVEL
    assert 2 * LOWER_LEVEL - middle_low == Q(".999") < 1
    assert SPECTRAL_EXPONENT + 2 * LOWER_LEVEL + 3 * middle_high == Q("1.99375") < 2
    assert (
        (2 + 2 * SPECTRAL_EXPONENT) * LOWER_LEVEL
        + (3 - 4 * SPECTRAL_EXPONENT) * middle_high
    ) == Q("1.824875") < 2
    print("The lower-sieve prefix bounds are .999, 1.99375 and 1.824875.")


def check_old_bracket_and_lower_gain():
    sieve = LinearSieveBounds()
    old_f_low, old_f_high = normalized_f(sieve, BASE / GAMMA)
    old_bracket = old_f_low - switched_loss()[1] - sum(
        normalized_penalty(sieve, GAMMA, u, v, level)[1]
        for u, v, level in profile(Q(".560"))
    )
    new_f_low, _ = normalized_f(sieve, LOWER_LEVEL / GAMMA)
    assert old_bracket > OLD_BRACKET_LOWER
    assert new_f_low - old_f_high > LOWER_GAIN

    harmonic = sum(Q(1, j) for j in range(1, 17))
    log_seventeen = 4 * log_bounds(Q(2), terms=16)[1] + log_bounds(Q(17, 16), terms=16)[1]
    # H_16 - log(17) < Euler's constant.
    assert harmonic - log_seventeen > log_bounds(Q("1.7"), terms=16)[1]
    print("Old normalized bracket > .00112673. Normalized lower gain > .0009777898.")


def upper_sieve_loss(endpoint):
    loss = Q(0)
    chi = SPECTRAL_EXPONENT
    old_level = Q(".560")
    for cell in range(230, endpoint):
        left, right = Q(cell, 1000), Q(cell + 1, 1000)
        level = 1 - (chi + 3 * right) / 2 - Q(".00025")
        ceiling = min(
            (1 + left) / 2,
            (1 - (Q(3, 2) - 2 * chi) * right) / (1 + chi),
            1 - (chi + 3 * right) / 2,
        )
        assert max(2 * right, right + GAMMA) < level < ceiling
        assert 1 < (level - right) / GAMMA <= (level - left) / GAMMA <= 3
        loss += GAMMA * (old_level - level) * (right - left) / (
            2 * left * (level - right) * (old_level - right)
        )
    return loss


def check_cutoffs():
    for endpoint, loss_cap, bracket_floor, error_budget, margin in [
        (252, ".001755762", ".00118577", ".002", ".00018577"),
        (253, ".001888730", ".00073368", ".001", ".00023368"),
    ]:
        assert upper_sieve_loss(endpoint) < Q(loss_cap)
        assert Q("3.4") * (OLD_BRACKET_LOWER + LOWER_GAIN - Q(loss_cap)) > Q(bracket_floor)
        assert Q(bracket_floor) - Q(error_budget) / 2 == Q(margin) > 0
        print(f"At .{endpoint} the loss is < {loss_cap} and the bracket is > {bracket_floor}. "
              f"The margin after half of {error_budget} is > {margin}.")


if __name__ == "__main__":
    check_prefix_boxes()
    check_old_bracket_and_lower_gain()
    check_cutoffs()
