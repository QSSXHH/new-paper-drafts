"""Exact signed middle-offset cubes and greedy-target counting checks."""

from fractions import Fraction
from itertools import product
from math import ceil, floor
from pathlib import Path
from random import Random
from runpy import run_path


geometry = run_path(str(Path(__file__).with_name('check_chen_v083_varying_large_cap_haar.py')))
continuants, irrational, errors, digits = (geometry[k] for k in
                                         ('continuants', 'irrational', 'errors', 'digits'))


def middle_cube(order, start, family, trial, epsilon, random):
    min_cap = ceil(100_000 * (order + 1)**2 / epsilon)
    active = [min_cap * scale + random.randrange(67) for scale in (2, 3, 5, 1, 8, 4)]
    caps = [1, 2, 1][:start] + active + [1, min_cap, 2, 4]
    q, p = continuants(caps)
    alpha = irrational(caps, tail=4)
    error = errors(alpha, q, p)
    center, top = start + 3, start + 5
    depth = top + 3
    coefficients = [(-1)**trial * cap for cap in caps[:start]]
    for index, cap in enumerate(active):
        bound = floor((1 - epsilon) * cap)
        value = (-1)**(trial + index) * bound
        if index == 0:
            value = (-1)**trial * cap
        elif index == 3:
            magnitude = (ceil(epsilon * cap), bound, cap // 2)[trial]
            value = -magnitude if family < 2 else magnitude
        coefficients.append(value)
    coefficients.extend((-1, (-1)**trial * (min_cap // 2)))
    assert len(coefficients) == depth
    locked_sum = q[start + 2] + q[start + 1] - 1
    locked_sum += sum(c * den for c, den in zip(coefficients[:start + 2], q))
    offsets = [q[start] - 1] * (order + 1) if trial == 1 else [
        random.randrange(q[start]) for _ in range(order + 1)]
    matrix = [[0] * 6 for _ in range(order + 1)]
    moves = (0, 0)
    for column, cap in enumerate(active):
        width = floor(epsilon * cap / (1000 * (order + 1)**2))
        target_digit = coefficients[start + column]
        steps = [random.randint(width, 2 * width) for _ in range(order)]
        if column == 0:
            base = random.randint(cap // 3, cap // 3 + width)
        elif column == 1:
            midpoint = locked_sum // (2 * q[start + 1])
            base = random.randint(midpoint, midpoint + width)
        elif column in (2, 4):
            midpoint = (cap + target_digit) // 2
            base = random.randint(midpoint, midpoint + width)
        elif column == 5:
            guard = max(target_digit, 0) + floor(epsilon * cap / 4)
            base = random.randint(guard, guard + width)
        else:
            total = cap + target_digit
            steps = [random.randint(4 * width, 5 * width) for _ in range(order)]
            shift = 8 * order * width
            surplus = random.randint(width, 2 * width)
            bases = (shift - surplus, total + surplus - shift - sum(steps),
                     cap + surplus - shift - sum(steps), target_digit - surplus + shift)
            base = bases[family]
            move = -shift if family in (0, 3) else shift
            moves = (move, -move)
        for row, value in zip(matrix, (base, *steps)):
            row[column] = value
    independent_labels = [offset + sum(value * den for value, den in zip(row, q[start:]))
                          for offset, row in zip(offsets, matrix)]
    for offset, row, label in zip(offsets, matrix, independent_labels):
        assert digits(label, q[:top + 2]) == digits(offset, q[:start + 1]) + row
    expect_shift = matrix[0].copy()
    expect_shift[3] += moves[0]
    if expect_shift[3] < 0:
        assert family == 0
        expect_shift[2] += 1
        expect_shift[3] += active[3]
        expect_shift[4] -= 1
    assert digits(independent_labels[0] + moves[0] * q[center], q[:top + 2]) == (
        digits(offsets[0], q[:start + 1]) + expect_shift)

    label_sum = q[top] + q[top - 1] - 1 + sum(c * den for c, den in zip(coefficients[:top], q))
    target = q[depth] - 1 + sum(c * den for c, den in zip(coefficients, q))
    assert target >= 0
    orientation = (-1)**top
    e, prior, future = orientation * error[top], -orientation * error[top - 1], -orientation * error[top + 1]
    delta = orientation * (error[depth] + sum(c * e1 for c, e1 in zip(coefficients[top:], error[top:])))
    reflected_sum = prior - e + delta
    congruence = (target - label_sum) * alpha - orientation * reflected_sum
    assert congruence.fractional().sign() == 0
    assert max(-e, delta) < min(prior - e, prior + delta)

    changes = [0, 0]
    for vertex in product((0, 1), repeat=order):
        selected = (1, *vertex)
        weight = sum(selected)
        guard = sum(on * row[-1] for on, row in zip(selected, matrix))
        left = sum(on * label for on, label in zip(selected, independent_labels)) - guard * q[top]
        right = label_sum - left
        lower = sum(on * (offset + row[0] * q[start] + row[1] * q[start + 1])
                    for on, offset, row in zip(selected, offsets, matrix))
        assert epsilon * q[start + 2] / 4 <= lower <= (1 - epsilon / 4) * q[start + 2]
        assert q[start + 1] <= locked_sum - lower < q[start + 2]
        y_lo, y_hi = (guard - weight) * e + weight * future, guard * e + weight * future
        assert -e < y_lo < y_hi < prior - e
        assert -e < reflected_sum - y_hi < reflected_sum - y_lo < prior - e
        carry = []
        for leg, label in enumerate((left, right)):
            updated = label + moves[leg] * q[center]
            assert q[top - 1] <= label < q[top] and q[top - 1] <= updated < q[top]
            old, new = digits(label, q[:top + 1]), digits(updated, q[:top + 1])
            assert old[-1] > 0 and new[-1] > 0
            assert old[:center - 1] == new[:center - 1]
            error_move = sum((v - u) * e1 for u, v, e1 in zip(old, new, error))
            assert error_move == moves[leg] * error[center]
            carry.append(sum(new) - sum(old) - moves[leg])
            changes[leg] += (-1)**sum(vertex) * carry[-1]
        exception = all(vertex) if family in (1, 2) else not any(vertex)
        assert (carry != [0, 0]) == exception
    cap, sign = active[3], (-1)**order
    expected = ([cap, 0], [0, sign * cap], [-sign * cap, 0], [0, -cap])
    assert changes == expected[family]
    return 2**order


def interval_successes(caps, top):
    q, _ = continuants(caps)
    # A seven-position window ends at top and requires the six lower digits.
    moderate = [(ceil(Fraction(cap, 8)), floor(Fraction(7 * cap, 8))) for cap in caps]
    extent = q[top - 6]
    for r in range(top - 6, top):
        extent *= moderate[r][1] - moderate[r][0] + 1
    results = []
    for cutoff, multiplier in ((q[top + 1], caps[top]), (q[top], 1)):
        actual = 0
        for n in range(cutoff):
            word = digits(n, q[:top + 2])
            if word[top] < caps[top] and all(moderate[r][0] <= word[r] <= moderate[r][1]
                                             for r in range(top - 6, top)):
                actual += 1
        assert actual == multiplier * extent and actual > 0
        results.append((actual, cutoff))
    return results


def exact_target_locks(caps, depth):
    extended = caps * 3
    q, p = continuants(extended)
    alpha = irrational(extended, tail=3)
    error = errors(alpha, q, p)
    lock = depth - 2
    bad, observations = [0], 0
    checked_targets = 0
    for complement in range(q[depth]):
        word = digits(complement, q[:depth + 1])
        low = sum(m * den for m, den in zip(word[:lock], q))
        reject = (low > q[lock] - q[lock - 1] - 1 or word[lock] > caps[lock] - 5)
        bad.append(bad[-1] + reject)
        target = q[depth] - 1 - complement
        if reject or target < q[depth - 1] or target % 2:
            continue
        first, second = q[lock] - 1 - low, q[lock - 1]
        low_words = (digits(first, q[:lock + 1]), digits(second, q[:lock + 1]))
        first_floor, second_floor = [sum(m * pn for m, pn in zip(value, p)) for value in low_words]
        sums = [cap - m for cap, m in zip(caps[lock:depth], word[lock:])]
        sums[-1] -= 1
        orientation = (-1)**lock
        e, prior = orientation * error[lock], -orientation * error[lock - 1]
        delta = orientation * (error[depth] - sum(m * e1 for m, e1 in zip(word[lock:], error[lock:])))
        y_lo, y_hi = max(-e, delta), min(prior - e, prior + delta)
        assert e < y_hi - y_lo
        for sample in range(3):
            first_high = []
            for r, total in enumerate(sums, lock):
                assert total >= 0
                lo, hi = max(0, total - (caps[r] - 1)), min(total, caps[r] - 1)
                first_high.append((lo, (lo + hi) // 2, hi)[sample])
            second_high = [total - value for total, value in zip(sums, first_high)]
            integer_legs = (first + sum(m * den for m, den in zip(first_high, q[lock:])),
                            second + sum(m * den for m, den in zip(second_high, q[lock:])))
            assert sum(integer_legs) == target
            assert digits(integer_legs[0], q[:depth + 1]) == low_words[0] + first_high
            assert digits(integer_legs[1], q[:depth + 1]) == low_words[1] + second_high
            floor_sum = (p[depth] - sum(m * pn for m, pn in zip(word[lock:], p[lock:]))
                         - p[lock] - p[lock - 1] + first_floor + second_floor)
            for anchor in (depth + 3, depth + 4):
                assert sum((n + 1) * p[anchor] // q[anchor] for n in integer_legs) == floor_sum
            y = orientation * sum(m * e1 for m, e1 in zip(first_high, error[lock:]))
            y_ref = orientation * sum(m * e1 for m, e1 in zip(second_high, error[lock:]))
            assert y_lo < y < y_hi and -e < y_ref < prior - e
            assert y + y_ref == prior - e + delta
            observations += 1
        checked_targets += 1
    for first in range(0, q[depth], max(1, q[depth] // 25)):
        for last in (first + 1, min(q[depth], first + q[lock]), q[depth]):
            span = last - first
            bound = (Fraction(span, q[lock]) + 2) * q[lock - 1]
            bound += 5 * (Fraction(span, q[lock + 1]) + 2) * q[lock]
            assert bad[last] - bad[first] <= bound
    return checked_targets, observations


def check_driver_energy():
    tests = 0
    for count, start, denominator in product((4, 11, 23, 42), (2, 19, 101), (17, 33, 64, 121)):
        for numerator in range(denominator):
            theta = Fraction(numerator, denominator)
            x = min(theta, 1 - theta)
            energy = 0
            for r in range(start, start + count):
                distance = r * theta % 1
                energy += min(distance, 1 - distance)**2
            assert energy >= Fraction(count, 1024) * min(count**2 * x**2, 1)
            tests += 1
    return tests


if __name__ == '__main__':
    random = Random(87061)
    cases = list(product(range(2, 7), (1, 3), range(4), range(3), (Fraction(1, 8), Fraction(1, 19))))
    vertices = sum(middle_cube(*case, random) for case in cases)
    print(f'{len(cases)} signed whole-cylinder pairs and {vertices} exact cube vertices')
    entries = [interval_successes(caps, 7) for caps in ([3] * 8, [2, 4] * 4, [3, 2, 4, 2] * 2)]
    print(f'{2 * len(entries)} exact reset-state counts on {sum(total for rows in entries for _, total in rows)} words')
    targets = [exact_target_locks(caps, 4) for caps in ([6, 8, 9, 5, 8, 3], [7, 5, 8, 9, 6, 3])]
    print(f'{sum(x for x, _ in targets)} even targets and {sum(x for _, x in targets)} true integer lock witnesses')
    print(f'{check_driver_energy()} rational consecutive-cap energy checks')
