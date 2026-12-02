"""Exact checks for the Fibonacci reflection-cube pairings.

Run from the repository root with python -I -B and this script's path.
Every rotation comparison is in Q(sqrt(5)); only exact endpoints are skipped.
"""

from itertools import product
from math import isqrt


def fibonacci_denominators(size):
    denominators = [1, 1]
    while len(denominators) < size:
        denominators.append(denominators[-2] + denominators[-1])
    return denominators


Q = fibonacci_denominators(112)
ZERO = (0, 0)
MASKS = tuple(product((0, 1), repeat=3))


# A pair (a, b) represents a + b*alpha, with alpha = (sqrt(5) - 1)/2.
def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def multiply(factor, pair):
    return factor * pair[0], factor * pair[1]


def subtract(left, right):
    return add(left, multiply(-1, right))


def sign(pair):
    rational = 2 * pair[0] - pair[1]
    radical = pair[1]
    if not radical:
        return (rational > 0) - (rational < 0)
    if not rational or (rational > 0) == (radical > 0):
        return 1 if radical > 0 else -1
    squares = rational * rational - 5 * radical * radical
    assert squares != 0
    return (1 if rational > 0 else -1) * (1 if squares > 0 else -1)


def compare(left, right):
    return sign(subtract(left, right))


def convergent_error(index):
    return -(Q[index - 1] if index else 0), Q[index]


def epsilon(index):
    if index == -1:
        return 1, 0
    return multiply((-1) ** index, convergent_error(index))


def floor_alpha(n):
    if n < 0:
        return -floor_alpha(-n) - 1
    return (isqrt(5 * n * n) - n) // 2


def rotation_digit_sum(n, cutoff):
    tail = -floor_alpha(n + 1), n
    previous = 1  # The first legal digit in the Fibonacci convention is zero.
    total = 0
    for index in range(cutoff):
        lower = multiply(-1, epsilon(index))
        upper = subtract(epsilon(index - 1), multiply(previous, epsilon(index)))
        split = epsilon(index + 1)
        at_lower = compare(tail, lower)
        at_upper = compare(tail, upper)
        at_split = compare(tail, split)
        if 0 in (at_lower, at_upper, at_split):
            return None
        assert at_lower > 0 and at_upper < 0
        digit = int(at_split > 0)
        assert not (previous and digit)
        total += digit
        tail = subtract(multiply(digit, epsilon(index)), tail)
        previous = digit
    return total


def zeckendorf_word(n):
    assert n >= 0
    indices = []
    for index in range(len(Q) - 1, 0, -1):
        if n >= Q[index]:
            n -= Q[index]
            indices.append(index)
    assert n == 0
    assert all(right <= left - 2 for left, right in zip(indices, indices[1:]))
    return indices


def coefficient_basis(first, last):
    basis = {first: (1, 0), first + 1: (0, 1)}
    for index in range(first + 2, last + 1):
        basis[index] = add(basis[index - 2], basis[index - 1])
    return basis


def coefficient_sum(indices, basis):
    total = ZERO
    for index in indices:
        total = add(total, basis[index])
    return total


def check_b_table():
    basis = coefficient_basis(-6, 3)
    table = (
        ((), (-4,), (3,), (2, 0, -2, -5)),
        ((-3,), (-2,), (2, 0, -2), (2, 0, -3)),
        ((-2, -5), (-1,), (2, 0, -4), (2, 0)),
        ((-1, -5), (-1, -3), (2, -1, -3, -6), (2, -1, -4)),
    )
    phase = [0, 0]
    for count, row in enumerate(table):
        first = multiply(count, basis[-3])
        second = add(first, basis[-4])
        expected = first, second, subtract(basis[3], first), subtract(basis[3], second)
        for word, value in zip(row, expected):
            assert all(right <= left - 2 for left, right in zip(word, word[1:]))
            assert coefficient_sum(word, basis) == value
        weight = (1, -3, 3, -1)[count]
        phase[0] += weight * (len(row[1]) - len(row[0]))
        phase[1] += weight * (len(row[3]) - len(row[2]))
    assert tuple(phase) == (-2, 1)


def check_zero_tables():
    h = 12
    basis = coefficient_basis(-2, 9)
    rows = tuple(product(range(2), range(3))) + ((0, 3),)
    for small, large in rows:
        adjusted = []
        for shift in (0, 2):
            value = Q[h + shift] + small * Q[h] + large * Q[h + 4]
            forward = zeckendorf_word(value)
            reflected = zeckendorf_word(Q[h + 9] - value)
            forward_offsets = [index - h for index in forward]
            reflected_offsets = [index - h for index in reflected]
            expected = add(basis[shift], add(multiply(small, basis[0]), multiply(large, basis[4])))
            assert coefficient_sum(forward_offsets, basis) == expected
            assert coefficient_sum(reflected_offsets, basis) == subtract(basis[9], expected)
            assert reflected_offsets[-1] in (-1, 1)
            assert forward_offsets[-1] >= -2 and forward_offsets[0] <= 8
            adjusted.append((len(forward), len(reflected) + (reflected_offsets[-1] - 1) // 2))
        difference = subtract(adjusted[1], adjusted[0])
        expected_difference = int((small, large) == (1, 2)), -small + int(large == 3)
        assert difference == expected_difference


def vertex(values, mask):
    return values[0] + sum(values[i] for i, use in enumerate(mask, 1) if use)


def phase_pair(cubes, target, cutoff):
    deltas = [0, 0]
    negative_reflections = 0
    for mask in MASKS:
        forward = tuple(vertex(cube, mask) for cube in cubes)
        arguments = (forward, tuple(target - value for value in forward))
        negative_reflections += int(any(value < 0 for value in arguments[1]))
        weight = (-1) ** sum(mask)
        for side, (first, second) in enumerate(arguments):
            z_first = rotation_digit_sum(first, cutoff)
            z_second = rotation_digit_sum(second, cutoff)
            if z_first is None or z_second is None:
                return None
            if side == 0:
                assert z_first == sum(index < cutoff for index in zeckendorf_word(first))
                assert z_second == sum(index < cutoff for index in zeckendorf_word(second))
            deltas[side] += weight * (z_second - z_first)
    return tuple(deltas), negative_reflections


def mid_words(mode, mu):
    j = mu + 18
    if mode in ("A", "B with A pairing"):
        increments = Q[j - 4], Q[j - 2], Q[j - 5]
        return (Q[j], *increments), (Q[j + 2], *increments)
    if mode == "B with replacement pairing":
        increments = (Q[j - 3],) * 3
        return (0, *increments), (Q[j - 4], *increments)
    h = mu + 16
    increments = (Q[h], Q[h + 4], Q[h + 4]) if mode == "Zero first pairing" else (Q[h + 4],) * 3
    return (Q[h], *increments), (Q[h + 2], *increments)


def tail_for_vertex(phases, mask):
    total = phases[0]
    for i, use in enumerate(mask, 1):
        if use:
            total = add(total, phases[i])
    return total


def check_guards(mode, depth, phases, target_phase):
    for mask in MASKS:
        tail = tail_for_vertex(phases, mask)
        difference = subtract(tail, target_phase)
        if mode.startswith("Zero"):
            for value in (tail, difference):
                oriented = multiply((-1) ** depth, value)
                assert sign(oriented) > 0
                assert compare(oriented, epsilon(depth - 1)) < 0
        else:
            for value in (tail, difference):
                assert compare(multiply(-1, epsilon(depth)), value) < 0
                assert compare(value, epsilon(depth)) < 0


def target_parameter(mode, pattern, mu, end, low, has_high_tail):
    high = Q[end + 4] if has_high_tail else 0
    phase = convergent_error(end + 4) if has_high_tail else ZERO
    if not mode.startswith("Zero"):
        j = mu + 18
        target = Q[mu + 8] + Q[j + 3] + low + high
        if mode == "A":
            target += Q[j + 1]
        return target, phase

    if pattern == "zero block":
        coefficient = low
        target = low + high
    elif pattern.startswith("alternating"):
        first = mu + int(pattern.endswith("1"))
        last = end - 2 + int(pattern.endswith("1"))
        alternating = sum(Q[index] for index in range(first, last + 1, 2))
        assert alternating == Q[last + 1] - Q[first - 1]
        coefficient = low - Q[first - 1]
        phase = add(phase, convergent_error(last + 1))
        target = low + alternating + high
        actual_block = [index for index in zeckendorf_word(target) if mu <= index < end]
        assert actual_block == list(range(last, first - 1, -2))
    else:
        direction = 1 if pattern.endswith("+") else -1
        coefficient = direction * Q[mu]
        phase = multiply(2 * direction, convergent_error(end - 1))
        target = coefficient + 2 * direction * Q[end - 1]
    assert abs(coefficient) <= Q[mu]
    radius = multiply(2, epsilon(end - 1))
    assert compare(multiply(-1, radius), phase) <= 0 and compare(phase, radius) <= 0
    return target, phase


def check_cubes(mode, pattern, expected_phase):
    accepted = boundaries = negatives = 0
    zero_pair = mode.startswith("Zero")
    for mu in (2, 5, 9, 16):
        end = mu + (40 if zero_pair else 32)
        depth = mu + (26 if zero_pair else 25)
        bound = Q[mu] - 1
        parents = (0, 0, 0, 0), (bound,) * 4, (bound, bound // 2, 0, bound)
        middle = mid_words(mode, mu)
        for seed, (parent, low) in enumerate(zip(parents, (0, bound, 1))):
            if pattern == "alternating 0":
                low = min(low, Q[mu - 1] - 1)
            target, target_phase = target_parameter(mode, pattern, mu, end, low, seed > 0)
            for terminal in product((0, 1), repeat=4):
                tails = []
                phases = []
                for index, digit in enumerate(terminal):
                    positions = [end + 2]
                    if zero_pair:
                        positions.append(depth + 4)
                    if digit:
                        positions.append(end - 1)
                    if index % 2:
                        positions.append(end + 4)
                    tails.append(sum(Q[position] for position in positions))
                    phase = ZERO
                    for position in positions:
                        phase = add(phase, convergent_error(position))
                    phases.append(phase)
                check_guards(mode, depth, phases, target_phase)
                common = Q[mu + 4] if zero_pair else 0
                cubes = []
                for variant in middle:
                    values = [parent[i] + variant[i] + tails[i] for i in range(4)]
                    values[0] += common
                    cubes.append(values)
                for cutoff in (end, end + 3):
                    result = phase_pair(cubes, target, cutoff)
                    if result is None:
                        boundaries += 1
                        continue
                    deltas, negative_reflections = result
                    assert deltas == expected_phase
                    accepted += 1
                    negatives += negative_reflections
    assert accepted > 0
    return accepted, boundaries, negatives


def main():
    check_b_table()
    check_zero_tables()
    print("Fibonacci rotation comparison by exact integer pairs in Q(sqrt(5)).")
    print("B table: 16 words checked; zero tables: 28 words checked.")
    print("Counts per case: accepted cubes, exact-endpoint cubes, vertices with a negative reflection.")
    cases = (
        ("A", "A block", (-1, 0)),
        ("B with A pairing", "B block", (-1, -1)),
        ("B with replacement pairing", "B block", (-2, 1)),
    )
    zero_patterns = ("zero block", "alternating 0", "alternating 1", "signed radius +", "signed radius -")
    cases += tuple(
        (mode, pattern, expected)
        for mode, expected in (("Zero first pairing", (-1, 0)), ("Zero second pairing", (0, -1)))
        for pattern in zero_patterns
    )
    for mode, pattern, expected in cases:
        counts = check_cubes(mode, pattern, expected)
        print(f"{mode} | {pattern} | phase {expected} | counts {counts}")
    print("All exact checks passed.")


if __name__ == "__main__":
    main()
