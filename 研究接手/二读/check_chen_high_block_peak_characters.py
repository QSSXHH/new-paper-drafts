#!/usr/bin/env python3
"""Replay the high and low character formulas on true Ostrowski charts."""

from math import gcd
from random import Random

from check_ostrowski_lattice_resonance import (
    add,
    convergents,
    digits,
    dual_row,
    quadratic_alpha,
    scale,
)


CASES = [
    (2, (2, 1, 1), (2, 4)),
    (6, (1, 1, 2), (6, 12)),
    (30, (1, 1, 2), (30, 60)),
    (126, (1, 1, 2), (126, 252)),
]


def integer_coordinate(alpha, value):
    rational, radical = value
    assert radical == 0 and rational % alpha.denominator == 0
    return rational // alpha.denominator


def check_case(g, prefix, period, random):
    alpha = quadratic_alpha(prefix, period)
    caps, q, p = convergents(prefix, period, 35)
    h_q, h_p = dual_row(g, len(prefix), q, p)
    defects = [1 - h_q * q[i] - h_p * p[i] for i in range(len(prefix))]
    example = None
    checked = 0

    for depth in [len(prefix) + 1, len(prefix) + 2, 12, 19]:
        q_now, q_prev = q[depth], q[depth - 1]
        p_now, p_prev = p[depth], p[depth - 1]
        determinant = q_now * p_prev - q_prev * p_now
        assert abs(determinant) == 1

        # Store g*xi as integer representatives in [-g/2, g/2].
        peak_lifts = []
        for residue in range(g):
            u = determinant * residue * (-h_q * q_prev - h_p * p_prev)
            v = determinant * residue * (h_p * p_now + h_q * q_now)
            u = (u + g // 2) % g - g // 2
            v = (v + g // 2) % g - g // 2
            assert (u * p_now + v * p_prev - residue * h_q) % g == 0
            assert (-u * q_now - v * q_prev - residue * h_p) % g == 0
            peak_lifts.append((u, v))
        if example is None:
            u, v = peak_lifts[1]
            example = (depth, u, v, (-u * q_now - v * q_prev) % g)

        error_now = alpha.error(q_now, p_now)
        error_prev = alpha.error(q_prev, p_prev)
        orientation = (-1) ** depth
        e_now = scale(error_now, orientation)
        e_prev = scale(error_prev, -orientation)
        samples = [0, q_now - 1, q_now, q_now + 1, q[depth + 5] - 1]
        samples.extend(random.randrange(q[depth + 5]) for _ in range(59))
        for n in samples:
            word = digits(n, q, caps)
            low_word = word[:depth]
            low_value = sum(digit * denominator for digit, denominator in zip(low_word, q))
            low_label = sum(digit * numerator for digit, numerator in zip(low_word, p))
            floor = alpha.floor_mul(n + 1)
            tail = alpha.error(n - low_value, floor - low_label)
            oriented_tail = scale(tail, orientation)
            upper = add(e_prev, scale(e_now, -int(low_word[-1] > 0)))
            assert alpha.compare(oriented_tail, scale(e_now, -1)) > 0
            assert alpha.compare(oriented_tail, upper) < 0

            z_now = add(scale(error_now, low_value), scale(tail, q_now))
            z_prev = add(scale(error_prev, low_value), scale(tail, q_prev))
            x_prime = alpha.error(n, floor)
            high_now = integer_coordinate(alpha, add(z_now, scale(error_now, -n)))
            high_prev = integer_coordinate(alpha, add(z_prev, scale(error_prev, -n)))
            low_now = integer_coordinate(alpha, add(z_now, scale(x_prime, -q_now)))
            low_prev = integer_coordinate(alpha, add(z_prev, scale(x_prime, -q_prev)))
            psi = sum(digit * defect for digit, defect in zip(word, defects))
            high_digit_sum = sum(word[depth:])
            low_digit_sum = sum(low_word)

            for residue, (u, v) in enumerate(peak_lifts):
                assert (u * high_now + v * high_prev - residue * high_digit_sum) % g == 0
                assert (u * low_now + v * low_prev - residue * psi
                        + residue * low_digit_sum) % g == 0
                checked += 1

    print(
        f"g={g}, h={(h_q, h_p)}, gcd(h_q,g)={gcd(h_q, g)}, "
        f"gcd(h_p,g)={gcd(h_p, g)}, example "
        f"(depth, g*xi_1, g*xi_2, naked floor numerator mod g)={example}"
    )
    return checked


def main():
    random = Random(20261202)
    checked = sum(check_case(g, prefix, period, random) for g, prefix, period in CASES)
    assert checked == 41_984
    print(f"PASS: {checked} paired high and low character identities")


if __name__ == "__main__":
    main()
