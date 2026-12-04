"""Exact replay of the sparse-exception detectors and terminal congruences."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path


width = run_path(str(Path(__file__).with_name(
    "check_chen_v088_true_reflection_width_chain.py"
)))


def determinant(q, p, i):
    value = q[i] * p[i - 1] - p[i] * q[i - 1]
    assert abs(value) == 1
    return value


def character(q, p, i):
    det = determinant(q, p, i)
    return ((p[i - 1] - p[i]) * det, (q[i] - q[i - 1]) * det)


def apply(row, vector):
    return sum(a * b for a, b in zip(row, vector))


def prefix(word, q, p, i):
    return (apply(word[:i], q[:i]), apply(word[:i], p[:i]))


def beta(q, p, i, label):
    return (q[i] * label[1] - p[i] * label[0]) * determinant(q, p, i)


def decode_sheet_polygons(angle, g, q, p, errors, i):
    """Find the actual polygon via its inverse linear coordinates."""
    q0, q1 = q[i], q[i - 1]
    p0, p1 = p[i], p[i - 1]
    error0, error1 = errors[i], errors[i - 1]
    det = determinant(q, p, i)
    sign = (-1)**i
    e, previous = sign * error0, -sign * error1
    z0, z1 = (g * (den * angle).fractional() for den in (q0, q1))
    candidates = []
    origin0, origin1 = z0.floor(), z1.floor()
    for k0 in range(origin0 - 3, origin0 + 4):
        for k1 in range(origin1 - 3, origin1 + 4):
            first, second = z0 - k0, z1 - k1
            label = (q1 * first - q0 * second) * det
            if label < -Fraction(1, 2) or not label < q0 - Fraction(1, 2):
                continue
            flag = int(not label < q1 - Fraction(1, 2))
            residual = (error0 * second - error1 * first) * det
            oriented = sign * residual
            if -e < oriented and oriented < previous - flag * e:
                value = -(q1 * k0 - q0 * k1) * det
                floor_minus_prefix = -(-p1 * k0 + p0 * k1) * det
                candidates.append((label, residual, value, floor_minus_prefix))
    assert len(candidates) == 1, (g, i, angle, candidates)
    return candidates[0]


def replay_cover(q, p, errors, alpha, target, depth):
    checked = Counter()
    for i in range(2, depth):
        overlaps = width["overlaps"](alpha, q, errors, i, target)
        stride = max(1, len(overlaps) // 26)
        for labels, (_, midpoint) in list(overlaps.items())[::stride]:
            reflected = (target * alpha - midpoint).fractional()
            for angle, label in zip((midpoint, reflected), labels):
                word = width["digits"](label, q[:i + 1])
                pair = prefix(word, q, p, i)
                ordinary = (angle + alpha).fractional()
                for g in (2, 3, 4):
                    for sheet in range(g):
                        lifted = (ordinary + sheet - alpha) / g
                        decoded = decode_sheet_polygons(lifted, g, q, p, errors, i)
                        exact_label, _, value, lift_floor = decoded
                        assert exact_label == alpha.lift(label)
                        assert (value - pair[0]) % g == 0
                        assert (sheet - lift_floor - pair[1]) % g == 0
                        assert (beta(q, p, i, (value, sheet - lift_floor))
                                - beta(q, p, i, pair)) % g == 0
                        checked["cover"] += 1

            first = decode_sheet_polygons(midpoint, 1, q, p, errors, i)
            second = decode_sheet_polygons(reflected, 1, q, p, errors, i)
            complement = width["digits"](q[depth] - 1 - target, q[:depth + 1])
            target_prefix = width["offset_prefix"](complement, q)
            delta = width["reflected_errors"](errors, complement)
            _, b, _, _ = width["carry_state"](q, target_prefix, i, labels)
            shifted = ((-1)**i * (first[1] + second[1]) - delta[i]) / ((-1)**(i - 1) * errors[i - 1])
            assert (shifted + Fraction(1, 2)).floor() == b
            checked["diagonal_polygon"] += 1
    return checked


def actual_integers(caps, q, p, alpha, target, depth):
    checked = Counter()
    previous = q[depth - 1]
    high_residue = target % previous
    target_word = width["digits"](q[depth] - 1 - target, q[:depth + 1])
    signed_prefix = width["offset_prefix"](target_word, q)
    rows = [character(q, p, i) for i in range(1, depth)]
    for n in range(target + 1):
        reflected = target - n
        pair_words = [width["digits"](leg, q[:depth + 1]) for leg in (n, reflected)]
        actual_sums = tuple(map(sum, pair_words))
        j = 2
        carry_path = []
        for i in range(j, depth + 1):
            labels = tuple(prefix(word, q, p, i)[0] for word in pair_words)
            carry_path.append(width["carry_state"](q, signed_prefix, i, labels)[:2])
        assert carry_path[-1] == (1, 0)
        assert carry_path[-2][1] == 1
        assert carry_path[-3][1] == (int(high_residue >= q[depth - 2])
                                      + int(n % previous > high_residue))
        checked["terminal_states"] += 1

        for g in (2, 3, 4, 6):
            for n_leg, word, digit_sum in zip((n, reflected), pair_words, actual_sums):
                numerator = ((n_leg + 1) * alpha).floor()
                assert prefix(word, q, p, depth) == (n_leg, numerator)
                low_word = prefix(word, q, p, j)
                constant = sum(word[:j]) - apply(rows[j - 1], low_word)
                correction = sum(caps[i] * beta(q, p, i, prefix(word, q, p, i))
                                 for i in range(j, depth - 1) if caps[i] % g)
                exact = constant + apply(rows[depth - 2], (n_leg, numerator)) + correction
                assert (digit_sum - exact) % g == 0
                assert (beta(q, p, depth - 1, (n_leg, numerator))
                        == beta(q, p, depth - 1, prefix(word, q, p, depth - 1)))
                checked["single_leg"] += 1

            base = (sum(sum(word[:j]) for word in pair_words) - sum(target_word[j:])
                    + 1 - sum(carry_path[0]) + caps[depth - 1])
            exceptional = sum(caps[j + pos] * b
                              for pos, (_, b) in enumerate(carry_path[:-2]) if caps[j + pos] % g)
            assert (sum(actual_sums) - base - exceptional) % g == 0
            checked["diagonal_carry"] += 1
    return checked


def finite_deck_characters():
    checked = 0
    for g in range(2, 10):
        for a, b, first, second in product(range(g), repeat=4):
            if gcd(a, b, g) != 1:
                continue
            phases = Counter(b * (first - second) * sheet % g for sheet in range(g))
            subgroup = gcd(b * (first - second), g)
            assert phases == {value: subgroup for value in range(0, g, subgroup)}
            if subgroup == g:
                quotient = gcd(b, g)
                assert all((a * (first - second) * (r + quotient)
                            - a * (first - second) * r) % g == 0 for r in range(g))
            checked += 1
    return checked


def main():
    counts = Counter()
    for caps in ((6, 8, 9, 10, 12, 14), (7, 12, 13, 16, 19, 24)):
        depth = 4
        q, p = width["continuants"](caps)
        alpha = width["irrational"](caps, tail=5)
        errors = width["errors"](alpha, q, p)
        target = 2 * q[depth - 1] + q[depth - 1] // 3
        target -= target % 2
        counts.update(replay_cover(q, p, errors, alpha, target, depth))
        counts.update(actual_integers(caps, q, p, alpha, target, depth))

    parity_caps = (1, 4, 4, 6, 6)
    denominators, _ = width["continuants"](parity_caps)
    assert all(value % 2 for value in denominators)
    for n in range(denominators[-1]):
        assert sum(width["digits"](n, denominators)) % 2 == n % 2
        counts["parity_obstruction"] += 1

    print(f'{counts["cover"]} exact sheet polygon decodes and '
          f'{counts["diagonal_polygon"]} reflected polygon carries')
    print(f'{counts["single_leg"]} single-leg telescopes, {counts["diagonal_carry"]} reflected congruences, '
          f'{counts["terminal_states"]} last and penultimate carry replays')
    print(f'{finite_deck_characters()} exact deck character sums, '
          f'{counts["parity_obstruction"]} parity obstruction replays')


if __name__ == "__main__":
    main()
