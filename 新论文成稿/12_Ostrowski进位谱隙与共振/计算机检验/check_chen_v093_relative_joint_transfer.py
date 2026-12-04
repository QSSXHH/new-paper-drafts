"""Exact residue bridges, conditional covariance and CRT checks for v0.93."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path


width = run_path(str(Path(__file__).with_name(
    "check_chen_v088_true_reflection_width_chain.py"
)))


def word_vector(value, q, p, level):
    digits = width["digits"](value, q[:level + 1])
    return (value, sum(digit * numerator for digit, numerator in zip(digits, p)))


def two_columns(q, p, level, rhs, g):
    q0, q1 = q[level], q[level + 1]
    p0, p1 = p[level], p[level + 1]
    determinant = q0 * p1 - p0 * q1
    assert abs(determinant) == 1
    return ((p1 * rhs[0] - q1 * rhs[1]) * determinant % g,
            (-p0 * rhs[0] + q0 * rhs[1]) * determinant % g)


def residue_interval(low, high, residue, g):
    first = low + (residue - low) % g
    last = high - (high - residue) % g
    assert first <= last
    return first, last, (last - first) // g + 1


def route_intervals(caps, target_word, level, state, itinerary):
    intervals = []
    rows = []
    for i, next_b in enumerate(itinerary, start=level):
        a, b, _, _ = state
        pair_sum = b * caps[i] + next_b - target_word[i] - a
        low = max(1, pair_sum - (caps[i] - 1))
        high = min(caps[i] - 1, pair_sum - 1)
        assert high - low + 1 >= caps[i] // 10
        state = (b, next_b, 1, 1)
        intervals.append((low, high, pair_sum))
        rows.append(state)
    assert state == (1, 1, 1, 1)
    return intervals, rows


def vector_carry(pair, q, p, i, state):
    a, b, _, _ = state
    left = word_vector(pair[0], q, p, i)
    right = word_vector(pair[1], q, p, i)
    return (left[0] + right[0] - a * q[i] - b * q[i - 1],
            left[1] + right[1] - a * p[i] - b * p[i - 1])


def bridge_replay(caps, target_word, level, entrants, q, p, alpha, error, delta, target):
    tally = Counter()
    for pair, state in entrants:
        entrance_width = width["direct_width"](alpha, q, error, level, pair, target)
        assert entrance_width == width["width"](error, delta, level, state)
        assert entrance_width.sign() > 0
        exit_width = width["width"](error, delta, level + 3, (1, 1, 1, 1))
        entering_vector = word_vector(pair[0], q, p, level)
        routes = [route_intervals(caps, target_word, level, state, itinerary)
                  for itinerary in ((1, 1, 1), (2, 1, 1))]
        for g in (2, 3, 4, 6, 8):
            for exit_residue in product(range(g), repeat=2):
                rhs = tuple(a - b for a, b in zip(exit_residue, entering_vector))
                residues = (*two_columns(q, p, level, rhs, g), 0)
                moments = []
                for intervals, rows in routes:
                    branch_count = 1
                    difference_mean = sum_value = 0
                    difference_var = F(0)
                    representatives = []
                    for (low, high, pair_sum), residue in zip(intervals, residues):
                        first, last, count = residue_interval(low, high, residue, g)
                        branch_count *= count
                        difference_mean += first + last - pair_sum
                        difference_var += F(g * g * (count * count - 1), 3)
                        sum_value += pair_sum
                        representatives.append((first, pair_sum - first))
                    assert abs(difference_mean) < 3 * g
                    assert difference_var > F(caps[level + 1]**2, 1000)
                    restricted_mass = branch_count * exit_width / entrance_width
                    assert (restricted_mass - F(1, 100_000 * g**3)).sign() > 0

                    exit_vector = (
                        entering_vector[0] + sum(digits[0] * q[i] for i, digits in
                                                 enumerate(representatives, start=level)),
                        entering_vector[1] + sum(digits[0] * p[i] for i, digits in
                                                 enumerate(representatives, start=level)),
                    )
                    assert tuple(coordinate % g for coordinate in exit_vector) == exit_residue
                    if exit_residue == (0, 0):
                        actual_pair, old_state = pair, state
                        for i, digits, new_state in zip(range(level, level + 3), representatives, rows):
                            following = tuple(value + digit * q[i] for value, digit in
                                              zip(actual_pair, digits))
                            assert width["direct_width"](alpha, q, error, i + 1, following, target) == (
                                width["width"](error, delta, i + 1, new_state))
                            before = vector_carry(actual_pair, q, p, i, old_state)
                            after = vector_carry(following, q, p, i + 1, new_state)
                            assert tuple(b - a for a, b in zip(before, after)) == (
                                -target_word[i] * q[i], -target_word[i] * p[i])
                            actual_pair, old_state = following, new_state
                            tally["actual_edges"] += 1
                    moments.append((sum_value, difference_mean, difference_var))
                    tally["restricted_routes"] += 1
                cap = caps[level + 1]
                assert moments[1][0] - moments[0][0] == cap
                shift = moments[1][1] - moments[0][1]
                var_sum = F(cap**2, 4)
                var_difference = (moments[0][2] + moments[1][2]) / 2 + F(shift**2, 4)
                covariance = F(cap * shift, 4)
                determinant = var_sum * var_difference - covariance * covariance
                assert determinant / (var_sum + var_difference) > F(cap**2, 10000)
                tally["covariance"] += 1
        tally["entrances"] += 1
    return tally


def actual_bridges():
    tally = Counter()
    for base, fraction in product((71, 111, 165), (32, 51, 74)):
        caps = [base + i + (i % 3) for i in range(12)]
        q, p = width["continuants"](caps)
        alpha = width["irrational"](caps, tail=5)
        error = width["errors"](alpha, q, p)
        depth, level = 9, 3
        target_word = [cap * fraction // 100 for cap in caps[:depth]]
        signed_prefix = width["offset_prefix"](target_word, q)
        target = q[depth] - 1 + signed_prefix[-1]
        delta = width["reflected_errors"](error, target_word)
        assert target_word == width["digits"](q[depth] - 1 - target, q[:depth + 1])
        entrants = []
        for a, b in product((1, 2), repeat=2):
            total = a * q[level] + b * q[level - 1] - 1 + signed_prefix[level]
            components = (total // 2, q[level - 1] // 2, total - q[level - 1] // 2)
            for first in components if a == 1 else components[:1]:
                pair = (first, total - first)
                assert 0 <= min(pair) and max(pair) < q[level]
                state = width["carry_state"](q, signed_prefix, level, pair)
                assert state[:2] == (a, b)
                entrants.append((pair, state))
        tally.update(bridge_replay(caps, target_word, level, entrants, q, p, alpha, error,
                                   delta, target))
    return tally


def unit_progressions():
    checked = 0
    for g, prime, target in product((2, 3, 4, 6, 10, 12), (17, 19, 23), (72, 90, 100)):
        for r, b in product(range(g), range(prime)):
            if gcd(r * (target - r), g) != 1 or gcd(b * (target - b), prime) != 1:
                continue
            joint = (r + g * ((b - r) * pow(g, -1, prime) % prime)) % (g * prime)
            assert joint % g == r and joint % prime == b
            assert (target - joint) % g == (target - r) % g
            assert (target - joint) % prime == (target - b) % prime
            assert gcd(joint * (target - joint), g * prime) == 1
            for d in range(2, 25):
                if gcd(d, g) > 1:
                    assert all((joint + i * g * prime) % d and
                               (target - joint - i * g * prime) % d for i in (-1, 0, 1))
            checked += 1
    return checked


def subgroup_replays():
    checked = 0
    for g in range(2, 13):
        for left, right in product(range(g), repeat=2):
            possible = {0}
            for residue in (left, right) * (g - 1):
                possible |= {(old + residue) % g for old in possible}
            assert possible == set(range(0, g, gcd(left, right, g)))
            checked += 1
    return checked


def main():
    tally = actual_bridges()
    print(f'{tally["entrances"]} actual entrances, {tally["restricted_routes"]} positive residue routes, '
          f'{tally["actual_edges"]} exact geometry and vector-carry edges')
    print(f'{tally["covariance"]} residue-conditioned covariance determinants')
    print(f'{unit_progressions()} double-unit CRT checks and {subgroup_replays()} marked-support checks')


if __name__ == "__main__":
    main()
