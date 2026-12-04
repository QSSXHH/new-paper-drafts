"""Exact carry, refinement and whole-cylinder checks for dense minus-one offsets."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path


prior = run_path(str(Path(__file__).with_name('check_chen_v083_varying_large_cap_haar.py')))
continuants, irrational, errors, digits, tiles = (prior[name] for name in
                                                ('continuants', 'irrational', 'errors', 'digits', 'tiles'))

G, G0, X, W, Y, Z = 'G++', 'G0', 'X', 'W', 'Y', 'Z'
base_states = ((1, 0), (1, 1), (0, 2), (2, 1), (1, 2))


def cylinder_prefix(word, q, level):
    return sum(value * den for value, den in zip(word[:level], q))


def overlaps(alpha, q, error, level, target):
    first = tiles(alpha, q, error, level)
    second = tiles(alpha, q, error, level, target * alpha)
    result = {}
    left = right = 0
    while left < len(first) and right < len(second):
        lo = max(first[left][0], second[right][0])
        hi = min(first[left][1], second[right][1])
        if lo < hi:
            pair = (first[left][2], second[right][2])
            width, _ = result.get(pair, (alpha.lift(0), None))
            result[pair] = (width + hi - lo, (lo + hi) / 2)
        left += hi == first[left][1]
        right += hi == second[right][1]
    assert left == len(first) and right == len(second)
    return result


def residual(alpha, point, label, level):
    distance = (point - label * alpha).fractional()
    if (distance - Fraction(1, 2)).sign() > 0:
        distance -= 1
    return (-1)**level * distance


def states_for_pair(pair, q, j, level):
    label_sum = sum(pair) + 1 + sum(q[j:level])
    states = [(a, b) for a, b in base_states
              if a * q[level] + b * q[level - 1] == label_sum]
    assert len(states) == 1
    return states[0]


def named_state(state, pair, q_previous):
    if state == (1, 1):
        return G if all(label >= q_previous for label in pair) else G0
    return {(1, 0): X, (0, 2): W, (2, 1): Y, (1, 2): Z}[state]


def verify_true_pair(alpha, q, error, j, level, depth, target, pair, width, midpoint):
    a, b = states_for_pair(pair, q, j, level)
    e, previous = (-1)**level * error[level], (-1)**(level - 1) * error[level - 1]
    delta = (-1)**level * (error[depth] - sum(error[level:depth]))
    eta = delta + e
    assert eta.sign() > 0 and eta < e / 2
    state = named_state((a, b), pair, q[level - 1])
    expected_width = {G: previous - eta, G0: previous, X: eta,
                      W: e - eta, Y: previous - e + eta, Z: e - eta}
    assert width == expected_width[state], (level, pair, state)
    reflected = (target * alpha - midpoint).fractional()
    y = residual(alpha, midpoint, pair[0], level)
    y_reflected = residual(alpha, reflected, pair[1], level)
    assert y + y_reflected == b * previous - a * e + delta
    suffix_sum = sum(q[j:level - 1])
    if state == Z:
        assert sum(label < q[level - 1] for label in pair) == 1
        assert q[level - 1] - suffix_sum <= min(pair) < q[level - 1]
    return a, b, state


def exact_transition_counts(state, cap):
    counts = {
        G: {G: cap - 2, G0: 2, X: cap - 1},
        G0: {G: cap - 2, G0: 2, X: cap - 1, Z: 1},
        X: {W: 1},
        W: {Y: 1},
        Y: {G: cap - 3, G0: 2, X: cap - 2, Z: 2},
        Z: {Y: 1},
    }
    return Counter(counts[state])


def compare_path_sum(word_pair, states, caps, j, level):
    total = sum(sum(word[j:level]) for word in word_pair)
    reference = sum(cap - 1 for cap in caps[j:level])
    correction = 0
    for pos, (lower, higher) in enumerate(zip(states, states[1:]), start=j):
        a, b, _ = lower
        a1, b1, _ = higher
        assert a1 == b
        assert word_pair[0][pos] + word_pair[1][pos] == a1 * caps[pos] + b1 - 1 - a
        correction += (a1 - 1) * caps[pos]
    assert total == reference + correction + sum(states[-1][:2]) - sum(states[0][:2])
    if states[-1][2] in (G, G0):
        if len(set(caps[j:level])) == 1:
            assert total == reference + caps[j] * sum(state[2] == Z for state in states)
        if not any(state[2] == Z for state in states):
            adjacent = sum((caps[pos] - caps[pos - 1]) * (higher[2] == Y)
                           for pos, higher in enumerate(states[1:], start=j))
            assert total == reference + adjacent


def check_true_partitions(caps, k):
    j, depth = 1, k + 2
    q, p = continuants(caps)
    alpha = irrational(caps, tail=3)
    error = errors(alpha, q, p)
    lock = (q[j] - 1, q[j - 1])
    target = q[depth] - 1 - sum(q[j:depth])
    cells = []
    labels = widths = 0
    for level in range(j, k + 1):
        table = {}
        for pair, (width, midpoint) in overlaps(alpha, q, error, level, target).items():
            words = [digits(label, q[:level + 1]) for label in pair]
            if tuple(cylinder_prefix(word, q, j) for word in words) != lock:
                continue
            state = verify_true_pair(alpha, q, error, j, level, depth, target, pair, width, midpoint)
            table[pair] = (state, width)
            labels += 1
        assert table
        if cells:
            parent_table = cells[-1]
            counts = defaultdict(Counter)
            widths_by_parent = defaultdict(lambda: alpha.lift(0))
            for pair, (state, width) in table.items():
                words = [digits(label, q[:level + 1]) for label in pair]
                parent = tuple(cylinder_prefix(word, q, level - 1) for word in words)
                assert parent in parent_table
                counts[parent][state[2]] += 1
                widths_by_parent[parent] += width
            for parent, (state, width) in parent_table.items():
                assert counts[parent] == exact_transition_counts(state[2], caps[level - 1])
                assert widths_by_parent[parent] == width
                widths += 1
        cells.append(table)
    good, exceptional = 0, 0
    for pair in cells[-1]:
        words = [digits(label, q[:k + 1]) for label in pair]
        states = [table[tuple(cylinder_prefix(word, q, level) for word in words)][0]
                  for level, table in enumerate(cells, start=j)]
        compare_path_sum(words, states, caps, j, k)
        if states[-1][2] in (G, G0) and all(state[2] != Z for state in states):
            good += 1
        else:
            exceptional += 1
    assert good and exceptional
    return labels, widths, good + exceptional


def check_integer_paths(caps, j, k):
    depth = k + 2
    q, p = continuants(caps)
    n_target = q[depth] - 1 - sum(q[j:depth])
    actual = 0
    for n in range(n_target + 1):
        pair = (n, n_target - n)
        words = [digits(label, q[:depth + 1]) for label in pair]
        if tuple(cylinder_prefix(word, q, j) for word in words) != (q[j] - 1, q[j - 1]):
            continue
        states = []
        for level in range(j, k + 1):
            prefix_pair = tuple(cylinder_prefix(word, q, level) for word in words)
            a, b = states_for_pair(prefix_pair, q, j, level)
            states.append((a, b, named_state((a, b), prefix_pair, q[level - 1])))
        compare_path_sum(words, states, caps, j, k)
        actual += 1
    assert actual
    return actual


def signed_pair_cube(order, start, branch, random):
    cap_min = 20_000 * (order + 1)**2
    active = [cap_min * factor + random.randrange(37) for factor in (3, 7, 4, 8, 5, 2, 11)]
    caps = [1, 2, 1][:start] + active + [1, cap_min, 2, 4]
    q, p = continuants(caps)
    alpha = irrational(caps, tail=3)
    error = errors(alpha, q, p)
    center, top = start + 4, start + 6
    depth = top + 3
    coefficients = [(-1)**branch * value for value in caps[:start]] + [-1] * 7 + [1, -cap_min]
    assert len(coefficients) == depth
    offsets = [q[start] - 1] * (order + 1) if branch % 2 else [
        random.randrange(q[start]) for _ in range(order + 1)]
    matrix = [[0] * 7 for _ in range(order + 1)]
    reverse = branch in (1, 3)
    for col, cap in enumerate(active):
        m = cap // (1000 * (order + 1)**2)
        base = random.randint(cap // 3, cap // 3 + m)
        steps = [random.randint(m, 2 * m) for _ in range(order)]
        if col == 2 and branch in (2, 3):
            base = cap - 1 if reverse else 0
            if reverse:
                steps = [-s for s in steps]
        if col == 3:
            base = 0 if reverse else cap - 1
            if not reverse:
                steps = [-s for s in steps]
        if col == 4:
            gain = 8 * order * m
            base = cap - gain if reverse else gain - 1
            move = gain if reverse else -gain
            steps = [(-1 if reverse else 1) * random.randint(4 * order * m, (4 * order + 1) * m)
                     for _ in range(order)]
        if col == 6:
            base = random.randint(m, 2 * m)
        for row, value in zip(matrix, (base, *steps)):
            row[col] = value
    independent = [offset + sum(digit * den for digit, den in zip(row, q[start:]))
                   for offset, row in zip(offsets, matrix)]
    for slot, (offset, row, label) in enumerate(zip(offsets, matrix, independent)):
        legal = row.copy()
        for col, value in enumerate(row):
            if value < 0:
                legal[col] += active[col]
                legal[col - 1] += 1
                legal[col + 1] -= 1
        assert digits(label, q[:top + 2]) == digits(offset, q[:start + 1]) + legal
        if slot == 0:
            adjusted = legal.copy()
            adjusted[4] += move
            if not reverse:
                adjusted[4] += active[4]
                adjusted[3] += 1
                adjusted[5] -= 1
                if branch == 0:
                    adjusted[3] -= active[3]
                    adjusted[2] -= 1
                    adjusted[4] += 1
            assert digits(label + move * q[center], q[:top + 2]) == digits(offset, q[:start + 1]) + adjusted

    orientation = (-1)**top
    e, prior, future = orientation * error[top], -orientation * error[top - 1], -orientation * error[top + 1]
    delta = orientation * (error[depth] + sum(c * f for c, f in zip(coefficients[top:], error[top:])))
    label_sum = q[top] + q[top - 1] - 1 + sum(c * den for c, den in zip(coefficients[:top], q))
    target = q[depth] - 1 + sum(c * den for c, den in zip(coefficients, q))
    assert ((target - label_sum) * alpha - orientation * (prior - e + delta)).fractional().sign() == 0
    change = [0, 0]
    for vertex in product((0, 1), repeat=order):
        selected = (1, *vertex)
        weight = sum(selected)
        guard = sum(on * row[-1] for on, row in zip(selected, matrix))
        label_left = sum(on * label for on, label in zip(selected, independent)) - guard * q[top]
        label_right = label_sum - label_left
        lo, hi = (guard - weight) * e + weight * future, guard * e + weight * future
        assert -e < lo < hi < prior - e
        assert -e < prior - e + delta - hi < prior - e + delta - lo < prior - e
        differences = []
        for leg, label in enumerate((label_left, label_right)):
            shift = (-1)**leg * move
            updated = label + shift * q[center]
            assert q[top - 1] <= label < q[top] and q[top - 1] <= updated < q[top]
            old, new = digits(label, q[:top + 1]), digits(updated, q[:top + 1])
            assert old[-1] > 0 and new[-1] > 0
            assert old[:center - 2] == new[:center - 2]
            assert sum((v - u) * e1 for u, v, e1 in zip(old, new, error)) == shift * error[center]
            digit_change = sum(new) - sum(old) - shift
            differences.append(digit_change)
            change[leg] += (-1)**sum(vertex) * digit_change
        if any(vertex):
            assert differences == [0, 0]
    gain = caps[center] - caps[center - 1] if branch <= 1 else caps[center]
    assert change == ([0, gain] if reverse else [gain, 0]), (order, start, branch, change)
    return 2**order


def main():
    schedules = ([4] * 8, [5, 6] * 4, [8] * 7)
    depths = (5, 4, 3)
    outcomes = [check_true_partitions(caps, k) for caps, k in zip(schedules, depths)]
    print('exact true overlaps, parent width/transition checks and phase paths: '
          + ', '.join(str(sum(values)) for values in zip(*outcomes)))
    integer = sum(check_integer_paths(caps, 1, k) for caps, k in zip(schedules, depths))
    print(f'{integer} exact integer paths in the same dense-minus-one locks')
    random = Random(86017)
    cases = list(product(range(2, 8), (1, 2, 3), range(4)))
    vertices = sum(signed_pair_cube(*case, random) for case in cases)
    print(f'{len(cases)} signed true-child pairs, {vertices} exact vertices and common full residuals')


if __name__ == '__main__':
    main()
