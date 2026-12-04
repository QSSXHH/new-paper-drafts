"""Exact low-word, virtual-top and whole-cylinder checks for v0.85."""

from collections import Counter
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path


previous = run_path(str(Path(__file__).with_name('check_chen_v083_varying_large_cap_haar.py')))
continuants, irrational, errors, digits = (previous[name] for name in
                                         ('continuants', 'irrational', 'errors', 'digits'))


def words_and_floors(caps, depth, last):
    extended = tuple(caps) * 3
    q, p = continuants(extended)
    words, floors = [], []
    for n in range(last + 1):
        word = digits(n, q[:depth + 2])
        floor_value = sum(digit * numerator for digit, numerator in zip(word, p))
        assert all((n + 1) * p[index] // q[index] == floor_value
                   for index in (depth + 3, depth + 4))
        words.append(word)
        floors.append(floor_value)
    return q, p, words, floors


def low_translation(q, lock, shift):
    old = (q[lock] - 1, q[lock - 1])
    moves = (min(shift, 0), max(shift, 0))
    new = tuple(label + move for label, move in zip(old, moves))
    assert all(q[lock - 1] <= label < q[lock] for label in new)
    return old, moves, new


def low_values(words, target, q, lock, labels):
    carriers = q[:lock]
    return [n for n in range(target + 1)
            if sum(digit * carrier for digit, carrier in zip(words[n], carriers)) == labels[0]
            and sum(digit * carrier for digit, carrier in zip(words[target - n], carriers)) == labels[1]]


def check_low_words():
    cases = pairs = sheet_ends = 0
    for caps in ((3, 4, 3, 5, 3, 6), (4, 3, 6, 4, 3, 5)):
        depth = 5
        q, _ = continuants(caps)
        base = q[depth] - 1
        q, p, words, floors = words_and_floors(caps, depth, base + q[3])
        alpha = irrational(tuple(caps) * 3, tail=4)
        error = errors(alpha, q, p)
        cover = min(caps)
        for lock in (1, 2, 3):
            orientation = (-1)**lock
            e, prior, delta = orientation * error[lock], -orientation * error[lock - 1], orientation * error[depth]
            endpoints = (max(-e, delta), min(prior - e, prior + delta))
            bound = q[lock] - q[lock - 1] - 1
            for shift in sorted({-bound, 0, bound, -1, 1}):
                old, moves, new = low_translation(q, lock, shift)
                old_pairs = low_values(words, base, q, lock, old)
                new_pairs = low_values(words, base + shift, q, lock, new)
                assert [n + moves[0] for n in old_pairs] == new_pairs
                floor_offsets = tuple(floors[b] - floors[a] for a, b in zip(old, new))
                sum_offsets = tuple(sum(words[b]) - sum(words[a]) for a, b in zip(old, new))
                assert old_pairs
                for label, updated, move, df in zip(old, new, moves, floor_offsets):
                    for sheet, y in product(range(cover), endpoints):
                        original = (sheet + (label + 1) * alpha - floors[label] + orientation * y) / cover
                        translated = ((sheet + df) % cover + (updated + 1) * alpha
                                      - floors[updated] + orientation * y) / cover
                        assert (original + move * alpha / cover).fractional() == translated.fractional()
                        sheet_ends += 1
                for n in old_pairs:
                    old_legs = (n, base - n)
                    new_legs = tuple(value + move for value, move in zip(old_legs, moves))
                    for old_leg, new_leg, df, ds in zip(old_legs, new_legs, floor_offsets, sum_offsets):
                        assert words[new_leg][lock:] == words[old_leg][lock:]
                        assert floors[new_leg] - floors[old_leg] == df
                        assert sum(words[new_leg]) - sum(words[old_leg]) == ds
                    assert sum(floors[x] for x in new_legs) == p[depth] - lock % 2 + sum(floor_offsets)
                    pairs += 1
                cases += 1
    print(f'{cases} low-word shifts, {pairs} exact translated integer pairs, {sheet_ends} physical sheet endpoints')


def check_virtual_top():
    targets = observations = 0
    for caps in ((3, 4, 3, 5, 3, 6), (4, 3, 6, 4, 5, 3)):
        depth = 5
        q, _ = continuants(caps)
        cutoff = q[depth]
        q_small, q_previous = q[depth - 1], q[depth - 2]
        cap = caps[depth - 1]
        q, p, words, floors = words_and_floors(caps, depth, 2 * cutoff - 1)
        for lock in (1, 2):
            original = (q[lock] - 1, q[lock - 1])
            low_sums = (q_small - 1, q_small + q_previous - 1, q_previous - 1)
            lower = [[n for n in low_values(words, total, q, lock, original)
                      if n < q_small and total - n < q_small] for total in low_sums]
            assert all(lower)
            for change in range(1 - cap, cap):
                top = cap + change
                for offset in (-1, 0, 1):
                    _, _, new = low_translation(q, lock, offset)
                    target = cutoff - 1 + change * q_small + offset
                    baseline = top - 1 + sum(caps[lock:depth - 1]) + sum(sum(words[v]) for v in new)
                    floor_sum = p[depth] + change * p[depth - 1] - lock % 2
                    floor_sum += sum(floors[b] - floors[a] for a, b in zip(original, new))
                    expected = Counter()
                    for branch, paired_sum, digit_cap in ((1, top - 1, cap - 1), (2, top, cap)):
                        for left_digit in range(digit_cap + 1):
                            right_digit = paired_sum - left_digit
                            if 0 <= right_digit <= digit_cap:
                                expected[branch, left_digit, right_digit] += len(lower[branch])
                    if change > 0:
                        for branch in (3, 4):
                            for left_digit in range(change):
                                expected[branch, left_digit, change - 1 - left_digit] = len(lower[0])
                    observed = Counter()
                    for n in low_values(words, target, q, lock, new):
                        m = target - n
                        first, second = words[n], words[m]
                        if first[depth] or second[depth]:
                            assert change > 0 and first[depth] + second[depth] == 1
                            branch = 3 if first[depth] else 4
                        elif first[depth - 1] + second[depth - 1] == top - 1:
                            branch = 1
                        else:
                            branch = 2
                        observed[branch, first[depth - 1], second[depth - 1]] += 1
                        skip_weight = sum(caps[index] for index in range(lock, depth - 1)
                                          if first[index] == second[index] == 0)
                        assert sum(first) + sum(second) == baseline - skip_weight - cap * (branch > 2)
                        assert floors[n] + floors[m] == floor_sum
                        observations += 1
                    assert observed == expected, (caps, lock, change, offset, observed - expected, expected - observed)
                    targets += 1
    print(f'{targets} signed top shifts, {observations} exact enumerated branch/colour pairs')


def check_cube(order, start, mode, branch, random):
    minimum = 20_000 * (order + 1)**2
    active = [minimum * factor + random.randrange(19) for factor in (11, 9, 2, 30, 50, 8)]
    caps = [1, 2, 1][:start] + active + [1, minimum, 2, 3]
    q, p = continuants(caps)
    alpha = irrational(caps, tail=4)
    error = errors(alpha, q, p)
    center, top = start + 3, start + 5
    depth = top + 3
    divisor = 100_000 * (order + 1)**2
    coefficients = [(-1)**mode * cap for cap in caps[:start]]
    if mode == 0:
        coefficients.extend([0] * 6)
    else:
        for index, cap in enumerate(active):
            bound = cap // divisor
            coefficients.append(-bound if mode == 3 or (mode == 2 and index != 3) else bound)
    coefficients.extend((1, -minimum))
    assert len(coefficients) == depth
    center_coefficient = coefficients[center]
    assert center_coefficient == 0 if mode == 0 else abs(center_coefficient) >= 2

    offsets = [q[start] - 1] * (order + 1) if mode == 0 else [
        random.randrange(q[start]) for _ in range(order + 1)]
    matrix = [[0] * 6 for _ in range(order + 1)]
    for index, cap in enumerate(active):
        width = cap // (1_000 * (order + 1)**2)
        if index == 3:
            steps = [random.randint(4 * order * width, (4 * order + 1) * width)
                     for _ in range(order)]
            move = 8 * order * width
            if branch == 0:
                bound = cap - (4 * order**2 + order) * width - move + (order + 2) * width
                base = random.randint(bound, bound + width)
            elif branch == 1:
                terminal = cap if center_coefficient >= 0 else cap + center_coefficient + 1
                base = terminal - move - sum(steps)
            else:
                base, move = move - int(center_coefficient < 0), -move
        elif index == 5:
            base, *steps = [random.randint(width, 2 * width) for _ in range(order + 1)]
        else:
            base = random.randint(cap // 3, cap // 3 + width)
            steps = [random.randint(width, 2 * width) for _ in range(order)]
        for row, value in zip(matrix, (base, *steps)):
            row[index] = value
    independent = [offset + sum(d * carrier for d, carrier in zip(row, q[start:]))
                   for offset, row in zip(offsets, matrix)]
    for offset, row, label in zip(offsets, matrix, independent):
        assert digits(label, q[:top + 2]) == digits(offset, q[:start + 1]) + row
    moved_base = matrix[0].copy()
    moved_base[3] += move
    if moved_base[3] == -1:
        assert branch == 2 and center_coefficient <= -2
        moved_base[2] += 1
        moved_base[3] += active[3]
        moved_base[4] -= 1
    assert digits(independent[0] + move * q[center], q[:top + 2]) == (
        digits(offsets[0], q[:start + 1]) + moved_base)

    orientation = (-1)**top
    e, prior, future = orientation * error[top], -orientation * error[top - 1], -orientation * error[top + 1]
    remainder = orientation * (error[depth] + sum(c * f for c, f in zip(coefficients[top:], error[top:])))
    label_sum = q[top] + q[top - 1] - 1 + sum(c * den for c, den in zip(coefficients[:top], q))
    target = q[depth] - 1 + sum(c * den for c, den in zip(coefficients, q))
    lifted_sum = prior - e + remainder
    assert ((target - label_sum) * alpha - orientation * lifted_sum).fractional().sign() == 0
    phase_change = [0, 0]
    for bits in product((0, 1), repeat=order):
        selected = (1, *bits)
        weight = sum(selected)
        guard = sum(on * row[-1] for on, row in zip(selected, matrix))
        left = sum(on * label for on, label in zip(selected, independent)) - guard * q[top]
        right = label_sum - left
        lo = (guard - weight) * e + weight * future
        hi = guard * e + weight * future
        assert -e < lo < hi < prior - e
        assert -e < lifted_sum - hi < lifted_sum - lo < prior - e
        for leg, label in enumerate((left, right)):
            shift = (-1)**leg * move
            updated = label + shift * q[center]
            assert q[top - 1] <= label < q[top] and q[top - 1] <= updated < q[top]
            old_digits, new_digits = digits(label, q[:top + 1]), digits(updated, q[:top + 1])
            assert old_digits[-1] > 0 and new_digits[-1] > 0
            assert old_digits[:center - 1] == new_digits[:center - 1]
            error_change = sum((new - old) * value for new, old, value in zip(new_digits, old_digits, error))
            assert error_change == shift * error[center]
            phase_change[leg] += (-1)**sum(bits) * (sum(new_digits) - sum(old_digits))
    cap, sign = caps[center], (-1)**order
    expected = ((-sign * cap, sign * cap), (-sign * cap, 0), (0, -cap))
    if center_coefficient < 0:
        expected = (expected[0], (0, sign * cap), (cap, 0))
    assert tuple(phase_change) == expected[branch]
    return 2**order


def check_shifted_cubes():
    random = Random(85031)
    cases = list(product(range(2, 8), range(1, 4), range(4), range(3)))
    vertices = sum(check_cube(*case, random) for case in cases)
    print(f'{len(cases)} whole-cylinder pairs, {vertices} exact shifted vertices and common residuals')


def check_minus_one_center():
    cases = 0
    for cap in (5, 11, 41, 257):
        for left in range(-2 * cap, 3 * cap):
            right = cap - 1 - left
            left_carry, left_digit = divmod(left, cap)
            right_carry, right_digit = divmod(right, cap)
            assert left_digit + right_digit == cap - 1
            assert left_carry + right_carry == 0
            cases += 1
    print(f'{cases} exact central carries at the exceptional shift digit -1')


if __name__ == '__main__':
    check_low_words()
    check_virtual_top()
    check_shifted_cubes()
    check_minus_one_center()
