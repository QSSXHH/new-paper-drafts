#!/usr/bin/env python3
"""Exact replay of the conditioned native-colour Pell rescaling."""

import argparse
from math import gcd, isqrt


def convergents(max_index):
    numerators = [0, 1]
    denominators = [1, 2]
    for _ in range(2, max_index + 1):
        numerators.append(2 * numerators[-1] + numerators[-2])
        denominators.append(2 * denominators[-1] + denominators[-2])
    return numerators, denominators


def floor_pell(x):
    """Return floor((x + 1) * (sqrt(2) - 1)) for x >= 0."""
    x += 1
    return isqrt(2 * x * x) - x


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def subtract(left, right):
    return left[0] - right[0], left[1] - right[1]


def multiply(left, right):
    """Multiply in Z[alpha], with alpha**2 = 1 - 2*alpha."""
    a, b = left
    c, d = right
    return a * c + b * d, a * d + b * c - 2 * b * d


def sign(value):
    """Return the exact sign of a + b*alpha."""
    a, b = value
    rational = a - b
    if not rational:
        return (b > 0) - (b < 0)
    if not b or (rational > 0) == (b > 0):
        return (rational > 0) - (rational < 0)
    square_difference = rational * rational - 2 * b * b
    assert square_difference
    return ((rational > 0) - (rational < 0)) * (
        (square_difference > 0) - (square_difference < 0)
    )


def greedy_digits(n, denominators, depth):
    digits = [0] * depth
    for i in range(depth - 1, -1, -1):
        digits[i], n = divmod(n, denominators[i])
    assert n == 0 and digits[0] < 2
    assert all(
        digits[i] < 2 or (digits[i] == 2 and digits[i - 1] == 0)
        for i in range(1, depth)
    )
    return digits


def certificate(k, j, numerators, denominators, enumerate_all):
    assert k > j >= 2 and k % 2 == j % 2 == 0
    d = k - j
    p, q = numerators, denominators
    goal = q[k] + q[j] - 2
    reduced_goal = q[d] - 1
    locked_word = [i % 2 * 2 for i in range(j)]
    low_value = sum(digit * q[i] for i, digit in enumerate(locked_word))
    assert low_value == q[j] - 1 and sum(locked_word) == j
    assert goal % 2 == (p[k] + p[j]) % 2 == 0
    assert q[j] % 2 == p[j - 1] % 2 == 1
    assert q[j - 1] % 2 == p[j] % 2 == 0

    lower_bracket_error = (p[j - 1], -q[j - 1])
    error_j = (-p[j], q[j])
    error_d = (-p[d], q[d])
    error_k = (-p[k], q[k])
    alpha_power_j = lower_bracket_error
    assert error_j == multiply(alpha_power_j, (0, 1))
    assert error_k == multiply(alpha_power_j, error_d)
    base = subtract((0, low_value + 1), (p[j], 0))
    assert base == error_j
    # At even depth and a positive terminal, the residual interval is
    # (-e_j, e_{j-1}-e_j), so the two endpoints below are exact.
    assert subtract(base, error_j) == (0, 0)
    assert add(base, subtract(lower_bracket_error, error_j)) == lower_bracket_error
    target_arc = add(error_k, error_j)
    assert sign(target_arc) > 0
    assert sign(subtract(lower_bracket_error, target_arc)) > 0
    reduced_arc = add((0, 1), error_d)
    assert sign(reduced_arc) > 0 and sign(subtract((1, 0), reduced_arc)) > 0
    assert target_arc == multiply(alpha_power_j, reduced_arc)

    assert gcd(q[j], q[j - 1]) == 1
    assert sign((q[j] - 2, q[j - 1])) > 0
    for h in range(d + 1):
        assert q[j + h] == q[j] * q[h] + q[j - 1] * p[h]
        assert p[j + h] == p[j] * q[h] + p[j - 1] * p[h]
    assert goal - 2 * low_value == q[j] * reduced_goal + q[j - 1] * p[d]

    def lift(x):
        return low_value + q[j] * x + q[j - 1] * floor_pell(x)

    def in_reduced_odd_arc(x):
        floor_x = floor_pell(x)
        return (
            x % 2 == 1
            and floor_x % 2 == 0
            and sign((p[d] - floor_x, x - q[d])) < 0
        )

    def check_lift(x):
        y = reduced_goal - x
        n = lift(x)
        refl = lift(y)
        dx = greedy_digits(x, q, d)
        dy = greedy_digits(y, q, d)
        assert n + refl == goal
        assert greedy_digits(n, q, k + 1) == locked_word + dx + [0]
        assert greedy_digits(refl, q, k + 1) == locked_word + dy + [0]
        assert (n % 2, sum(dx) % 2, sum(dy) % 2) == (1, 1, 1)
        return n, j + sum(dx), j + sum(dy)

    if not enumerate_all:
        for x in {1, min(3, reduced_goal), reduced_goal // 2, reduced_goal - 1}:
            if in_reduced_odd_arc(x):
                check_lift(x)
        return None

    actual = []
    for n in range(1, goal + 1, 2):
        z1 = sum(greedy_digits(n, q, k + 1))
        z2 = sum(greedy_digits(goal - n, q, k + 1))
        if (z1 % 2, z2 % 2) == (1, 1):
            actual.append((n, z1, z2))
    predicted = [
        check_lift(x)
        for x in range(1, reduced_goal + 1, 2)
        if in_reduced_odd_arc(x)
    ]
    assert predicted == actual
    return len(actual)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("K", type=int, nargs="?")
    parser.add_argument("j", type=int, nargs="?")
    args = parser.parse_args()
    if (args.K is None) != (args.j is None):
        parser.error("provide both even indices K and j")
    if args.K is not None and not (
        args.K > args.j >= 2 and args.K % 2 == args.j % 2 == 0
    ):
        parser.error("require even K > j >= 2")

    if args.K is None:
        small = [(k, j) for k in range(4, 13, 2) for j in range(2, k, 2)]
        large = [(48, 2), (120, 38), (400, 398), (1024, 222), (1024, 1022)]
    else:
        small = [(args.K, args.j)] if args.K <= 12 else []
        large = [(args.K, args.j)] if args.K > 12 else []
    p, q = convergents(max(k for k, _ in small + large))
    points = 0
    for k, j in small:
        count = certificate(k, j, p, q, enumerate_all=True)
        points += count
        print(f"K={k:4d} j={j:4d} exact candidate and digit-vector list: {count}")
    for k, j in large:
        certificate(k, j, p, q, enumerate_all=False)
        print(f"K={k:4d} j={j:4d} full arc containment and lattice identities: exact")
    print(f"PASS: {len(small)} complete lists ({points} points), {len(large)} large anchors")


if __name__ == "__main__":
    main()
