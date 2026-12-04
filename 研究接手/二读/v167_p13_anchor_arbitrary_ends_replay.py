"""Exact checks for the auxiliary scale margins and for frozen-word subtraction."""

from fractions import Fraction
from math import gcd
from random import Random


def base_digits(value, base, width):
    digits = []
    for _ in range(width):
        value, digit = divmod(value, base)
        digits.append(digit)
    return digits


def mixing_count(word, base):
    return sum(
        0 < current < base - 1 or {previous, current} == {0, base - 1}
        for previous, current in zip(word, word[1:])
    )


def check_scale_margins():
    delta = Fraction(1, 200)
    count = 0
    for power in range(10):
        for base_divisor in (100, 113, 167, 239, 401):
            exponent = delta / (base_divisor * 10**power)
            lower_guard = 4 * exponent
            separation = 8 * exponent
            top_guard = 5 * exponent
            low_type_one = min(lower_guard, separation) / 16
            prime_leg = Fraction(1, 3) - delta / 2
            switch_leg = Fraction(1, 3) - delta
            assert (1 - 3 * exponent) ** 2 > 1 - 2 * delta
            assert 2 * prime_leg - 10 * exponent > Fraction(1, 2)
            assert prime_leg - 5 * exponent > switch_leg
            assert switch_leg > Fraction(1, 4) + 2 * exponent
            assert (1 - 3 * exponent) * (Fraction(1, 2) - 3 * exponent / 2) > Fraction(1, 2) - 2 * delta
            assert delta - top_guard > separation
            assert delta / 2 - top_guard > separation
            assert top_guard - 3 * exponent > exponent
            assert separation - 4 * low_type_one > 0
            assert separation / 2 - low_type_one > low_type_one
            assert lower_guard > 3 * exponent
            assert switch_leg - 7 * exponent > 15 * exponent
            count += 12
    return count


def check_frozen_word_subtraction():
    rng = Random(16713)
    checks = terminal = exit_one = empty_threshold = mixing = 0
    for base in (2, 3, 4, 5, 6):
        for width in (4, 5):
            lower = base ** (width - 1)
            upper = base**width
            targets = {lower, lower + 2, upper - 1, upper - 2}
            targets.update(rng.randrange(lower, upper) for _ in range(10))
            for target in sorted(targets):
                clips = ((1, target), (max(1, target // 3), 2 * target // 3))
                for low_positions, high_cut in ((1, width), (1, width - 1), (2, width - 1)):
                    low_scale = base**low_positions
                    high_scale = base**high_cut
                    period = high_scale // low_scale
                    target_high, target_remainder = divmod(target, high_scale)
                    middle_target, target_low = divmod(target_remainder, low_scale)
                    original_mixing = mixing_count(
                        base_digits(middle_target, base, high_cut - low_positions), base
                    )
                    for carry in (0, 1):
                        shifted_word = base_digits(
                            (middle_target - carry) % period, base, high_cut - low_positions
                        )
                        assert mixing_count(shifted_word, base) >= original_mixing - 2
                        mixing += 1
                    for left, right in clips:
                        for first in range(left, right):
                            first_high, first_remainder = divmod(first, high_scale)
                            middle_first, first_low = divmod(first_remainder, low_scale)
                            entering = int(first_low > target_low)
                            outgoing = int(middle_first > middle_target - entering)
                            second_high, second_remainder = divmod(target - first, high_scale)
                            middle_second, second_low = divmod(second_remainder, low_scale)
                            assert outgoing == int(first_remainder > target_remainder)
                            assert second_high == target_high - first_high - outgoing
                            assert middle_second == (middle_target - entering - middle_first) % period
                            assert second_low == (target_low - first_low) % low_scale
                            assert gcd(first * (target - first), base) == gcd(
                                first_low * (target_low - first_low), base
                            )
                            checks += 1
                            terminal += int(first_high == target_high)
                            exit_one += outgoing
                            empty_threshold += int(middle_target == 0 and entering == 1)
    return checks, terminal, exit_one, empty_threshold, mixing


def check_high_tail_stripping():
    checks = 0
    for base in (2, 3, 4, 5, 6):
        for width in (1, 2, 3):
            size = base**width
            for target in range(size):
                for entry in (0, 1):
                    for outgoing in (0, 1):
                        complemented_target = size - 1 - target if outgoing else target
                        complemented_entry = 1 - entry if outgoing else entry
                        leading_scale = 1
                        while leading_scale <= complemented_target:
                            leading_scale *= base
                        for first in range(size):
                            complemented_first = size - 1 - first if outgoing else first
                            original = int(first + entry > target) == outgoing
                            stripped = (
                                complemented_first < leading_scale
                                and complemented_first + complemented_entry <= complemented_target
                            )
                            assert original == stripped
                            checks += 1
    return checks


def main():
    print("Exact exponent inequalities:", check_scale_margins())
    checks, terminal, exit_one, empty_threshold, mixing = check_frozen_word_subtraction()
    print("Exact frozen-word subtractions:", checks)
    print("Terminal-cell hits:", terminal, "outgoing-one hits:", exit_one)
    print("Negative middle threshold hits:", empty_threshold, "mixing checks:", mixing)
    print("Exact high-tail stripping decisions:", check_high_tail_stripping())


if __name__ == "__main__":
    main()
