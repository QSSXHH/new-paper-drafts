"""Replay the finite checks for the critical-modulus transfer.

The word counts and martingale oscillations are exact. The last check
uses a floating-point recurrence to illustrate the first-shell limit.
"""

import cmath
import math
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product


def denominators(caps):
    """Return q_0,...,q_k with q_{-1}=0."""
    result = [1]
    previous = 0
    for cap in caps:
        current = result[-1]
        result.append(cap * current + previous)
        previous = current
    return result


def greedy_word(value, places):
    digits = []
    for place in reversed(places):
        digit, value = divmod(value, place)
        digits.append(digit)
    assert value == 0
    return tuple(reversed(digits))


def expected_digit_counts(caps, places, position, higher_digits):
    if higher_digits and higher_digits[0] == caps[position + 1]:
        return {0: places[position]}
    if position == 0:
        return dict.fromkeys(range(caps[0]), 1)
    counts = dict.fromkeys(range(caps[position]), places[position])
    counts[caps[position]] = places[position - 1]
    assert 2 * counts[caps[position]] <= places[position + 1]
    return counts


def check_conditional_words():
    word_count = row_count = oscillation_count = 0
    subsets = ({0, 4}, {1, 3}, {0, 1, 2, 3, 4})
    for caps in product(range(1, 4), repeat=5):
        places = denominators(caps)
        words = [greedy_word(value, places[:-1]) for value in range(places[-1])]
        word_count += len(words)
        for position in range(len(caps) - 1, -1, -1):
            histories = defaultdict(list)
            for word in words:
                histories[word[position + 1 :]].append(word)
            for history, extensions in histories.items():
                counts = Counter(word[position] for word in extensions)
                expected = expected_digit_counts(caps, places, position, history)
                assert counts == expected, (caps, position, history, counts, expected)
                row_count += 1
                for selected in subsets:
                    totals = Counter()
                    for word in extensions:
                        totals[word[position]] += sum(word[i] for i in selected)
                    means = [
                        Fraction(totals[digit], count) for digit, count in counts.items()
                    ]
                    bound = caps[position] * int(position in selected) + sum(
                        Fraction(caps[i], 2 ** (position - 1 - i))
                        for i in selected
                        if i < position
                    )
                    assert max(means) - min(means) <= bound, (
                        caps,
                        position,
                        history,
                        selected,
                    )
                    oscillation_count += 1

    assert (word_count, row_count, oscillation_count) == (17010, 16767, 50301)
    print(
        f"PASS: {word_count} legal words, {row_count} exact conditional digit counts, "
        f"{oscillation_count} rational conditional oscillation bounds."
    )


def check_cutoff_parameters():
    gamma = Fraction(1, 5)
    depth_exponent = Fraction(1, 2)
    linear_scale = Fraction(1, 100)
    fejer_scale = Fraction(1, 100000)
    assert 2 * gamma < depth_exponent < 1 - 2 * gamma
    assert (1 - depth_exponent - 2 * gamma) / 2 == Fraction(1, 20)
    # log(2) > 2/3 by the positive series for 2 arctanh(1/3).
    assert fejer_scale + 12 * linear_scale < Fraction(1, 3)
    assert 2 * fejer_scale < linear_scale / 128

    gamma = Fraction(3, 10)
    run_exponent = Fraction(9, 10)
    assert 2 - 4 * gamma < run_exponent < 1
    assert run_exponent + 2 * gamma - 1 == Fraction(1, 2)
    assert 1 - 2 * gamma == Fraction(2, 5)
    print(
        "PASS: four exact cutoff margins and the incompatible run exponents 1/2 > 2/5."
    )


def zeckendorf_first_shell(depth, modulus):
    """Return the first coefficient modulus for the complete word range."""
    phase = cmath.exp(1j * math.tau / modulus)
    previous = current = 1 + 0j
    ratio = 1.0  # q_0/q_1
    for _ in range(1, depth):
        next_ratio = 1 / (1 + ratio)
        next_value = next_ratio * current + (1 - next_ratio) * phase * previous
        previous, current = current, next_value
        ratio = next_ratio
    return abs(current)


def check_first_shell():
    # These square roots are multiples of six. The targets q_k-1 are even
    # and each of the tested moduli is exactly T times the square root.
    roots = (72, 144, 312)
    depths = tuple(root**2 for root in roots)
    for scale in (Fraction(1, 2), Fraction(1), Fraction(2)):
        expected = math.exp(-2 * math.pi**2 / (5**1.5 * float(scale**2)))
        values = [
            zeckendorf_first_shell(depth, int(scale * root))
            for depth, root in zip(depths, roots)
        ]
        assert abs(values[-1] - expected) < 5e-6
        numbers = ", ".join(f"{value:.9f}" for value in values)
        print(
            f"T={float(scale):g}: k={','.join(map(str, depths))} -> {numbers}; "
            f"analytic limit {expected:.9f}."
        )


if __name__ == "__main__":
    check_conditional_words()
    check_cutoff_parameters()
    check_first_shell()
