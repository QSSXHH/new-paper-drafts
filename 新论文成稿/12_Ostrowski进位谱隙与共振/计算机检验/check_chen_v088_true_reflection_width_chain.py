"""Independent exact overlap, carry-state and integer-endpoint replays."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


overlay = run_path(str(Path(__file__).with_name('check_chen_v086_minus_one_carry_geometry.py')))
continuants, irrational, errors, digits, overlaps, residual = (
    overlay[key] for key in ('continuants', 'irrational', 'errors', 'digits', 'overlaps', 'residual'))


def offset_prefix(digit_word, q):
    result = [0]
    for digit, denominator in zip(digit_word, q):
        result.append(result[-1] - digit * denominator)
    return result


def reflected_errors(error, digit_word):
    depth = len(digit_word)
    return [(-1)**r * (error[depth] - sum(m * e for m, e in zip(digit_word[r:], error[r:])))
            for r in range(depth + 1)]


def carry_state(q, signed_prefix, level, labels):
    integer_sum = sum(labels) + 1 - signed_prefix[level]
    choices = [(a, b) for a, b in product(range(4), repeat=2)
               if a * q[level] + b * q[level - 1] == integer_sum]
    assert len(choices) == 1, (level, labels, integer_sum)
    return (*choices[0], *(int(v >= q[level - 1]) for v in labels))


def width(error, delta, level, state):
    a, b, flag, mirror = state
    e = (-1)**level * error[level]
    previous = -(-1)**level * error[level - 1]
    total = b * previous - a * e + delta[level]
    top, top_mirror = previous - flag * e, previous - mirror * e
    low, high = max(-e, total - top_mirror), min(top, total + e)
    return high - low if low < high else e.lift(0)


def expected_children(q, caps, digits_target, error, delta, r, labels, state):
    a, b, f, g = state
    cap = caps[r]
    child_widths = {}
    for new_b in range(4):
        paired_sum = b * cap + new_b - digits_target[r] - a
        low, high = max(0, paired_sum - (cap - g)), min(cap - f, paired_sum)
        for digit in range(low, high + 1):
            pair = (digit, paired_sum - digit)
            child = tuple(v + x * q[r] for v, x in zip(labels, pair))
            state_child = (b, new_b, *(int(x > 0) for x in pair))
            measure = width(error, delta, r + 1, state_child)
            if measure.sign() > 0:
                assert child not in child_widths
                child_widths[child] = (state_child, measure)
    return child_widths


def check_overlay(caps, depth, q, alpha, error, target):
    start = 2
    word = digits(q[depth] - 1 - target, q[:depth + 1])
    signed_prefix = offset_prefix(word, q)
    delta = reflected_errors(error, word)
    state_cells = {}
    overlaps_checked = transitions_checked = 0
    for level in range(start, depth + 1):
        found = {}
        for labels, (measure, midpoint) in overlaps(alpha, q, error, level, target).items():
            state = carry_state(q, signed_prefix, level, labels)
            assert width(error, delta, level, state) == measure
            y = residual(alpha, midpoint, labels[0], level)
            y_ref = residual(alpha, (target * alpha - midpoint).fractional(), labels[1], level)
            a, b = state[:2]
            assert y + y_ref == (-1)**(level - 1) * b * error[level - 1] - (-1)**level * a * error[level] + delta[level]
            found[labels] = (state, measure)
            overlaps_checked += 1
        if level > start:
            children = defaultdict(dict)
            for labels, child in found.items():
                base_labels = []
                for label in labels:
                    decomposition = digits(label, q[:level + 1])
                    base_labels.append(label - decomposition[-1] * q[level - 1])
                children[tuple(base_labels)][labels] = child
            assert children.keys() == state_cells.keys()
            for labels, (state, measure) in state_cells.items():
                actual = children[labels]
                predicted = expected_children(q, caps, word, error, delta, level - 1, labels, state)
                assert actual == predicted
                assert sum(item[1] for item in actual.values()) == measure
                transitions_checked += 1
        state_cells = found

    terminal_labels = {labels for labels, (state, measure) in state_cells.items() if state[:2] == (1, 0)}
    assert terminal_labels == {(n, target - n) for n in range(target + 1)}
    assert all(state_cells[pair][1] == 2 * (-1)**depth * error[depth] for pair in terminal_labels)
    return overlaps_checked, transitions_checked, len(terminal_labels)


def lift_arc(alpha, q, error, level, label):
    sign = (-1)**level
    e, previous = sign * error[level], -sign * error[level - 1]
    centre = label * alpha
    ends = (centre - sign * e, centre + sign * (previous - int(label >= q[level - 1]) * e))
    left, right = min(ends), max(ends)
    fractional = left.fractional()
    return fractional, fractional + right - left


def direct_width(alpha, q, error, level, labels, target):
    low, high = lift_arc(alpha, q, error, level, labels[0])
    second_lo, second_hi = lift_arc(alpha, q, error, level, labels[1])
    reflected_lo = (target * alpha - second_hi).fractional()
    reflected_hi = reflected_lo + second_hi - second_lo
    total = alpha.lift(0)
    for lift in (-1, 0, 1):
        left, right = max(low, reflected_lo + lift), min(high, reflected_hi + lift)
        if left < right:
            total += right - left
    return total


def check_middle_routes():
    counts = Counter()
    for base, percentage in product((71, 129, 257), (21, 49, 78)):
        caps = [base + r for r in range(10)]
        q, p = continuants(caps)
        alpha = irrational(caps, tail=5)
        error = errors(alpha, q, p)
        depth, level = 8, 3
        word = [cap * percentage // 100 for cap in caps[:depth]]
        signed_prefix = offset_prefix(word, q)
        delta = reflected_errors(error, word)
        target = q[depth] - 1 + signed_prefix[depth]
        assert word == digits(q[depth] - 1 - target, q[:depth + 1])
        for a, b in product((1, 2), repeat=2):
            total = a * q[level] + b * q[level - 1] - 1 + signed_prefix[level]
            firsts = (total // 2, q[level - 1] // 2, total - q[level - 1] // 2) if a == 1 else (total // 2,)
            for first in firsts:
                labels = (first, total - first)
                assert min(labels) >= 0 and max(labels) < q[level]
                state = carry_state(q, signed_prefix, level, labels)
                entrance_width = direct_width(alpha, q, error, level, labels, target)
                assert entrance_width == width(error, delta, level, state) and entrance_width.sign() > 0
                paired_sums = []
                for route in ((1, 1, 1), (2, 1, 1)):
                    v, current = labels, state
                    route_mass, pair_sum, variance = 1, 0, Fraction(0)
                    for pos, next_b in enumerate(route, start=level):
                        cap = caps[pos]
                        following = (current[1], next_b, 1, 1)
                        pair_total = current[1] * cap + next_b - word[pos] - current[0]
                        low, high = max(1, pair_total - cap + 1), min(cap - 1, pair_total - 1)
                        length = high - low + 1
                        assert length >= cap // 10 and low + high == pair_total
                        variance += Fraction(length**2 - 1, 3)
                        pair_sum += pair_total
                        route_mass *= length
                        for chosen in (low, (low + high) // 2, high):
                            new = (v[0] + chosen * q[pos], v[1] + (pair_total - chosen) * q[pos])
                            next_width = direct_width(alpha, q, error, pos + 1, new, target)
                            assert next_width == width(error, delta, pos + 1, following) and next_width.sign() > 0
                            counts['true_bridge_edges'] += 1
                        chosen = (low + high) // 2
                        v = (v[0] + chosen * q[pos], v[1] + (pair_total - chosen) * q[pos])
                        current = following
                    assert current == (1, 1, 1, 1)
                    probability = route_mass * width(error, delta, level + 3, current) / entrance_width
                    assert (probability - Fraction(1, 10_000)).sign() > 0
                    assert variance >= Fraction(caps[level + 1]**2, 500)
                    paired_sums.append(pair_sum)
                    counts['complete_routes'] += 1
                assert paired_sums[1] - paired_sums[0] == caps[level + 1]
                counts['distinct_entrances'] += 1
    return counts


def main():
    overlay_checks = Counter()
    for caps, depth in (([4, 7, 10, 11, 12, 13, 14], 4), ([3, 8, 9, 12, 13, 14, 15], 4)):
        q, p = continuants(caps)
        alpha = irrational(caps, tail=5)
        error = errors(alpha, q, p)
        targets = (q[depth] - 1, q[depth - 1], (q[depth] + q[depth - 1]) // 2,
                   q[depth] - 1 - sum(q[2:depth]))
        for target in targets:
            totals = check_overlay(caps, depth, q, alpha, error, target)
            overlay_checks.update(dict(zip(('overlaps', 'parents', 'terminals'), totals)))
    print(f'{overlay_checks["overlaps"]} true overlap cells, {overlay_checks["parents"]} exact parent transition rows, '
          f'{overlay_checks["terminals"]} equal-width integer terminal cells')
    bridges = check_middle_routes()
    print(f'{bridges["distinct_entrances"]} actual middle-state entrances, {bridges["complete_routes"]} two-route branches, '
          f'{bridges["true_bridge_edges"]} exact bridge edge replays')


if __name__ == '__main__':
    main()
