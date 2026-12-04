"""Exact [2,4] audit of locked words in prescribed subarcs and high-word fibres."""

from collections import Counter
from fractions import Fraction
from functools import cmp_to_key

from check_even_tail_renormalization import Parameter, multiply, plus, scale, sign


ZERO = (Fraction(0), Fraction(0))
ONE = (Fraction(1), Fraction(0))


def difference(left, right):
    return plus(left, scale(right, -1))


def compare(alpha, left, right):
    return sign(difference(left, right), alpha.rad)


def modulo_one(alpha, value):
    while compare(alpha, value, ZERO) < 0:
        value = plus(value, ONE)
    while compare(alpha, value, ONE) >= 0:
        value = difference(value, ONE)
    return value


def embedded_angle(alpha, n, modulus):
    label = (Fraction(alpha.floor_label(n) % modulus), Fraction(0))
    return scale(plus(label, alpha.multiple_fraction(n)), Fraction(1, modulus))


def small_error(alpha, index):
    return scale(alpha.error(index), (-1) ** index)


def cylinders(alpha, depth):
    error = small_error(alpha, depth)
    previous = small_error(alpha, depth - 1)
    direction = (-1) ** depth
    result = []
    for word in range(alpha.q[depth]):
        terminal_positive = word >= alpha.q[depth - 1]
        center = alpha.multiple_fraction(word)
        low = plus(center, scale(error, -direction))
        high = plus(center, scale(difference(previous, scale(error, terminal_positive)), direction))
        if direction < 0:
            low, high = high, low
        result.append((low, high, word))
    result.sort(key=cmp_to_key(lambda left, right: compare(alpha, left[0], right[0])))
    assert result[0][0] == ZERO and result[-1][1] == ONE
    assert all(left[1] == right[0] for left, right in zip(result, result[1:]))
    return result


def open_contains(alpha, low, point, high):
    return compare(alpha, low, point) < 0 and compare(alpha, point, high) < 0


def partition_arcs(alpha, target, depth, modulus, arcs):
    low_words = cylinders(alpha, depth)
    target_angle = embedded_angle(alpha, target + 1, modulus)
    endpoints = {ZERO, ONE}
    for lower, _, _ in low_words:
        for sheet in range(modulus):
            endpoint = scale(plus(lower, (Fraction(sheet), Fraction(0))), Fraction(1, modulus))
            endpoints.add(endpoint)
            endpoints.add(modulo_one(alpha, difference(target_angle, endpoint)))
    pieces = []
    for left, right in arcs:
        cuts = {left, right} | {x for x in endpoints if open_contains(alpha, left, x, right)}
        cuts = sorted(cuts, key=cmp_to_key(lambda a, b: compare(alpha, a, b)))
        for lo, hi in zip(cuts, cuts[1:]):
            midpoint = scale(plus(lo, hi), Fraction(1, 2))
            reflected = modulo_one(alpha, difference(target_angle, midpoint))
            two_angles = [modulo_one(alpha, scale(a, modulus)) for a in (midpoint, reflected)]
            words = []
            for angle in two_angles:
                labels = [value for low, high, value in low_words if open_contains(alpha, low, angle, high)]
                assert len(labels) == 1
                words.append(labels[0])
            pieces.append((lo, hi, tuple(words)))
    return pieces


def audit_samples(alpha, target, depth, modulus, arithmetic_class, pieces, native=False):
    top_depth = next(i for i, q in enumerate(alpha.q) if q > target)
    sample_counts = Counter()
    locked_first_sums = Counter()
    fibre_counts = Counter()
    high_start = min(depth + 2, top_depth - 1)
    fibre_data = {}
    active_piece = {}
    for index, (_, _, words) in enumerate(pieces):
        active_piece[index] = tuple(sum(alpha.digits(value, depth)) for value in words)
    for n in range(target + 1):
        words = tuple(alpha.digits(value, top_depth) for value in (n, target - n))
        high_fibre = tuple(tuple(word[high_start:]) for word in words)
        if high_fibre in fibre_data:
            start, end = fibre_data[high_fibre]
            assert end + 1 == n
            fibre_data[high_fibre] = start, n
        else:
            fibre_data[high_fibre] = n, n
        if n % modulus != arithmetic_class:
            continue
        angle = embedded_angle(alpha, n, modulus)
        for index, (lo, hi, locked_labels) in enumerate(pieces):
            if not open_contains(alpha, lo, angle, hi):
                continue
            decoded = tuple(sum(digit * alpha.q[i] for i, digit in enumerate(word[:depth])) for word in words)
            assert decoded == locked_labels
            full = tuple(sum(word) for word in words)
            tail = tuple(sum(word[depth:]) for word in words)
            assert full == tuple(a + b for a, b in zip(active_piece[index], tail))
            if native:
                assert tuple(value % modulus for value in full) == (1, 1)
            sample_counts[index] += 1
            locked_first_sums[active_piece[index][0]] += 1
            fibre_counts[index, high_fibre] += 1
            break
    for index, (lo, hi, _) in enumerate(pieces):
        length = difference(hi, lo)
        for fibre, (start, end) in fibre_data.items():
            expected = scale(length, Fraction(end - start + 1, modulus))
            error = difference((Fraction(fibre_counts[index, fibre]), Fraction(0)), expected)
            bound = (Fraction(8 * (max(alpha.period) + 1) * (high_start + 1)), Fraction(0))
            assert compare(alpha, error, bound) < 0 and compare(alpha, error, scale(bound, -1)) > 0
    return sample_counts, locked_first_sums


def native_fixture(alpha, target_depth, native_depth, additional_depth):
    depth = native_depth + 2 + additional_depth
    target = alpha.q[target_depth] + alpha.q[native_depth] - 2
    kappa = small_error(alpha, native_depth - 1)
    native_width = plus(small_error(alpha, target_depth), small_error(alpha, native_depth))
    assert compare(alpha, small_error(alpha, native_depth + 1), native_width) < 0
    assert compare(alpha, native_width, kappa) < 0
    center = scale(multiply(kappa, small_error(alpha, 1), alpha.rad), Fraction(1, 2))
    right_cylinder = scale(small_error(alpha, depth - 1), Fraction(1, 2))
    left_cylinder = plus(right_cylinder, scale(small_error(alpha, depth), Fraction(1, 2)))
    total_width = (Fraction(1, alpha.q[depth]), Fraction(0))
    capacity = plus(left_cylinder, right_cylinder)
    assert compare(alpha, capacity, total_width) > 0
    # Remove half of the excess capacity from each side in the exact field.
    excess = scale(difference(capacity, total_width), Fraction(1, 2))
    left = difference(center, difference(left_cylinder, excess))
    right = plus(center, difference(right_cylinder, excess))
    assert difference(right, left) == total_width
    assert compare(alpha, left, ZERO) > 0
    assert compare(alpha, right, scale(native_width, Fraction(1, 2))) < 0
    pieces = partition_arcs(alpha, target, depth, 2, [(left, right)])
    counts, centres = audit_samples(alpha, target, depth, 2, 1, pieces, native=True)
    expected_centres = (2 * native_depth + additional_depth + 3,
                        2 * native_depth + 2 * additional_depth + 3)
    assert tuple(sorted(centres)) == expected_centres
    return target, depth, len(pieces), sum(counts.values()), tuple(sorted(centres.items()))


def arbitrary_fixture(alpha, target_depth, depth):
    target = 2 * alpha.q[target_depth] - 2
    half_width = (Fraction(1, 2 * alpha.q[depth]), Fraction(0))
    arcs = [(ZERO, half_width), (difference(ONE, half_width), ONE)]
    pieces = partition_arcs(alpha, target, depth, 2, arcs)
    counts, centres = audit_samples(alpha, target, depth, 2, 1, pieces)
    assert {2 * depth, depth - 1}.issubset(centres)
    return target, depth, len(pieces), sum(counts.values()), tuple(sorted(centres.items()))


if __name__ == "__main__":
    parameter = Parameter((2, 4), depth=14)
    print("Fields: target, cut, pieces, exact samples, (first locked sum, samples)")
    print("arbitrary wrapped arc:", arbitrary_fixture(parameter, 8, 4))
    print("odd–odd native subarc:", native_fixture(parameter, 8, 2, 2))
    print("odd–odd native subarc:", native_fixture(parameter, 10, 2, 4))
