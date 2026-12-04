"""Exact finite checks for the mixed-base local limit transfer."""

from itertools import product
from math import isqrt


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def multiply(left, right):
    return left[0] * right[0] - left[1] * right[1], left[0] * right[1] + left[1] * right[0]


def conjugate(value):
    return value[0], -value[1]


def convolve(left, right):
    result = [(0, 0)] * (len(left) + len(right) - 1)
    for n, left_value in enumerate(left):
        for k, right_value in enumerate(right):
            result[n + k] = add(result[n + k], multiply(left_value, right_value))
    return result


def alternating_correlation(values, offsets):
    result = (0, 0)
    for n in range(len(values)):
        term = (1, 0)
        for track, offset in enumerate(offsets):
            index = n + offset
            if not 0 <= index < len(values):
                term = (0, 0)
                break
            value = values[index]
            term = multiply(term, conjugate(value) if track % 2 else value)
        result = add(result, term)
    return result


def check_target_moment_identity():
    left = [(2, -1), (-1, 1), (0, 2), (1, 0)]
    right = [(1, -1), (1, 0), (-2, -1), (0, 1)]
    convolution = convolve(left, right)
    results = []
    for moment in (2, 4, 6):
        direct = sum((real**2 + imaginary**2) ** (moment // 2) for real, imaginary in convolution)
        shift_total = (0, 0)
        for differences in product(range(1 - len(left), len(left)), repeat=moment - 1):
            offsets = (0,) + differences
            opposite = tuple(-offset for offset in offsets)
            shift_total = add(
                shift_total,
                multiply(alternating_correlation(left, offsets), alternating_correlation(right, opposite)),
            )
        assert shift_total == (direct, 0), (moment, shift_total, direct)
        results.append((moment, direct))
    return results


def output_carries(block, offsets, incoming, period):
    return tuple((block + offset + carry) // period for offset, carry in zip(offsets, incoming))


def check_block_coupling():
    count = 0
    for period, offsets in ((2**5, (0, 3, 7, 19)), (3**4, (0, 18, 79, 80)), (5**3, (27, 86, 124))):
        states = list(product((0, 1), repeat=len(offsets)))
        for left, right in product(states, repeat=2):
            different = sum(
                output_carries(block, offsets, left, period) != output_carries(block, offsets, right, period)
                for block in range(period)
            )
            assert different <= sum(first != second for first, second in zip(left, right))
            count += 1
    return count


def final_block_state(block, offsets, incoming, period, suffix_period):
    state = []
    for offset, carry in zip(offsets, incoming):
        outgoing, word = divmod(block + offset + carry, period)
        state.append((outgoing, word // suffix_period))
    return tuple(state)


def check_block_memory():
    count = 0
    for base, places, memory, offsets in (
        (2, 7, 2, (0, 31, 127)), (3, 5, 2, (0, 80, 241)), (5, 4, 1, (12, 298, 623))
    ):
        period = base**places
        suffix_period = base ** (places - memory)
        states = list(product((0, 1), repeat=len(offsets)))
        for left, right in product(states, repeat=2):
            different = sum(
                final_block_state(block, offsets, left, period, suffix_period)
                != final_block_state(block, offsets, right, period, suffix_period)
                for block in range(period)
            )
            assert different <= base**memory * sum(first != second for first, second in zip(left, right))
            count += 1
    return count


def double_centered_digit(word, base, position):
    return 2 * (word // base**position % base) - (base - 1)


def check_off_position_covariance():
    count = 0
    for base, length in ((2, 5), (3, 4), (5, 3)):
        period = base**length
        for offset in range(period):
            for left, right in product(range(length), repeat=2):
                if left == right:
                    continue
                cross_moment = sum(
                    double_centered_digit(word, base, left)
                    * double_centered_digit((word + offset) % period, base, right)
                    for word in range(period)
                )
                assert cross_moment == 0
                count += 1
    return count


def check_disjoint_window_covariance():
    count = 0
    for base, length in ((2, 6), (3, 4)):
        period = base**length
        windows = [
            [word // base**position % base * (word // base**(position + 1) % base) for word in range(period)]
            for position in range(length - 1)
        ]
        for shift in range(period):
            for i, j in product(range(length - 1), repeat=2):
                if abs(i - j) <= 1:
                    continue
                pair_sum = sum(value * windows[j][(word + shift) % period] for word, value in enumerate(windows[i]))
                assert period * pair_sum == sum(windows[i]) * sum(windows[j])
                count += 1
    return count


def check_cover_inclusion_exclusion():
    size = 4
    full = (1 << size) - 1
    supports = [mask for mask in range(full + 1) if mask.bit_count() >= 2]
    count = 0
    for order in range(1, 5):
        for collection in product(supports, repeat=order):
            union = 0
            for support in collection:
                union |= support
            included = sum(
                (-1) ** (size - mask.bit_count())
                for mask in range(full + 1)
                if all(mask & support == support for support in collection)
            )
            assert included == (union == full)
            if included:
                assert sum(support.bit_count() for support in collection) >= size
            count += 1
    return count


def digit_sum(word, base, length):
    return sum(word // base**position % base for position in range(length))


def word_length(scale, base):
    length = 0
    while base**length < scale:
        length += 1
    return length


def check_prime_pair():
    scale = 3**25
    primes = (423644304739, 508373165803)
    bases = (2, 3)
    shifts = (17, 43)
    signs = (1, -1)
    widths = tuple(word_length(scale, base) for base in bases)
    assert widths == (40, 25)
    assert all(all(prime % divisor for divisor in range(2, isqrt(prime) + 1)) for prime in primes)
    values = []
    wraps = []
    for prime, base, shift, sign, width in zip(primes, bases, shifts, signs, widths):
        wrap, word = divmod(shift + sign * prime, base**width)
        value = digit_sum(word, base, width)
        assert (value - (shift + sign * prime - wrap)) % (base - 1) == 0
        values.append(value)
        wraps.append(wrap)
    assert tuple(wraps) == (0, -1)
    return sum(primes), widths, tuple(values), tuple(wraps)


if __name__ == '__main__':
    print('Gaussian-integer target moments:', check_target_moment_identity())
    print('Exact carry-block coupling checks:', check_block_coupling())
    print('Carry-block checks with remembered digits:', check_block_memory())
    print('Zero covariance at distinct digit positions:', check_off_position_covariance())
    print('Zero covariance for disjoint local windows:', check_disjoint_window_covariance())
    print('Support-cover inclusion-exclusion checks:', check_cover_inclusion_exclusion())
    print('Prime target, full widths, exact digit sums and wraps:', check_prime_pair())
