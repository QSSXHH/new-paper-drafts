"""Exact finite checks of the upper digit block used in rare-color inversion."""

from collections import Counter
from itertools import groupby


def denominators(caps):
    values = [1]
    previous = 0
    for cap in caps:
        previous, current = values[-1], cap * values[-1] + previous
        values.append(current)
    return values


def expansion(value, caps, q):
    digits = [0] * len(caps)
    for j in reversed(range(len(caps))):
        digits[j], value = divmod(value, q[j])
        assert digits[j] <= caps[j] - (j == 0)
    assert value == 0
    return tuple(digits)


def top_histogram(caps, first_weighted_position):
    empty_word = Counter({0: 1})
    first_position_is_weighted = first_weighted_position == 0
    one_digit_words = Counter(
        digit if first_position_is_weighted else 0 for digit in range(caps[0])
    )

    previous, current = empty_word, one_digit_words
    for j, cap in enumerate(caps[1:], start=1):
        weighted = j >= first_weighted_position
        next_histogram = Counter()
        for digit in range(cap):
            shift = digit if weighted else 0
            for total, number in current.items():
                next_histogram[shift + total] += number
        shift = cap if weighted else 0
        for total, number in previous.items():
            next_histogram[shift + total] += number
        previous, current = current, next_histogram
    return current


def check_fibers(words, target, cut, q):
    ordered_pairs = (
        (words[n][cut:], words[target - n][cut:]) for n in range(target + 1)
    )
    intervals = set()
    for pair, run in groupby(ordered_pairs):
        size = sum(1 for _ in run)
        assert pair not in intervals
        assert 1 <= size <= q[cut]
        intervals.add(pair)
    lower_denominator = q[cut - 1] if cut else 1
    assert len(intervals) <= 2 * (target // lower_denominator + 2)
    return len(intervals)


def main():
    cap_words = [
        (1,) * 13,
        (2,) * 9,
        (1, 2) * 5,
        (2, 3) * 4,
        (3, 2, 1, 4, 2, 6, 2, 4),
        (3, 3, 6, 3, 3, 3, 6),
    ]
    checked_words = checked_histograms = checked_targets = checked_fibers = 0
    for caps in cap_words:
        q = denominators(caps)
        words = [expansion(n, caps, q) for n in range(q[-1])]
        checked_words += len(words)
        for cut in range(len(caps) + 1):
            expected = Counter(sum(word[cut:]) for word in words)
            assert top_histogram(caps, cut) == expected
            checked_histograms += 1
            for target in {q[-2] - 1, q[-2], (q[-2] + q[-1]) // 2, q[-1] - 1}:
                checked_fibers += check_fibers(words, target, cut, q)
                checked_targets += 1
    print(
        f"PASS: {checked_words:,} complete words; "
        f"{checked_histograms:,} exact top histograms; "
        f"{checked_targets:,} cut/target pairs; "
        f"{checked_fibers:,} reflected high-word intervals"
    )


if __name__ == "__main__":
    main()
