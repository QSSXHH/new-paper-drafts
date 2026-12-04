"""Exact checks for the carry masks and the factorable-modulus budget."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd


def base_word(n, base, length):
    word = []
    for _ in range(length):
        n, digit = divmod(n, base)
        word.append(digit)
    return word


def integer(word, base):
    result = 0
    for digit in reversed(word):
        result = base * result + digit
    return result


def direct_borrows(word, x_word):
    borrow = 0
    count = 0
    for target_digit, input_digit in zip(word, x_word):
        borrow = int(input_digit + borrow > target_digit)
        count += borrow
    return count, borrow


def inspected_borrow(word, x_word, pieces, bottom, delay, base):
    borrow = 1
    count = bottom
    for start, end, run in pieces:
        if run:
            stop = min(start + delay, end)
            stable = int(word[start] == 0)
        else:
            stop = end
        for j in range(start, stop):
            borrow = int(x_word[j] + borrow > word[j])
            count += borrow
        if stop < end:
            if borrow != stable:
                return None
            count += stable * (end - stop)
    assert borrow == 0
    return count


def make_case(base, bottom, central, top):
    word = [0] * bottom
    pieces = []
    for digits, run in central:
        start = len(word)
        word.extend(digits)
        pieces.append((start, len(word), run))
    high = len(word)
    word.extend([base - 1] * top)
    pieces.append((high, len(word), True))
    return word, pieces, high


def positive_divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def check_case(base, bottom, word, pieces, high, delay):
    length = len(word)
    target = integer(word, base)
    assert length > high + delay
    period = base ** (high + delay)
    masks = [inspected_borrow(word, base_word(x, base, length),
                              pieces, bottom, delay, base)
             for x in range(period)]
    # Exact vanishing at every reduced conductor dividing base**bottom.
    # Uniform residue counts imply all nonconstant characters vanish.
    conductor_tests = 0
    for conductor in positive_divisors(base ** bottom):
        by_residue = [Counter(masks[i::conductor])
                      for i in range(conductor)]
        assert all(counts == by_residue[0] for counts in by_residue)
        conductor_tests += 1

    retained = 0
    discarded = 0
    for x in range(1, target):
        if gcd(x * (target - x), base) != 1:
            continue
        guess = masks[x % period]
        if guess is None:
            discarded += 1
            continue
        x_word = base_word(x, base, length)
        actual, final = direct_borrows(word, x_word)
        assert final == 0 and guess == actual
        other_word = base_word(target - x, base, length)
        assert sum(x_word) + sum(other_word) == sum(word) + (base - 1) * actual
        retained += 1
    assert discarded <= len(pieces) * base ** (length - delay)
    return retained, discarded, conductor_tests


def check_one_change(base, length, change):
    target = base**length - base**change
    target_word = base_word(target, base, length)
    count = 0
    for x in range(1, target):
        if gcd(x, base) != 1:
            continue
        x_word = base_word(x, base, length)
        delay = 0
        while x_word[change + delay] == base - 1:
            delay += 1
        carry, final = direct_borrows(target_word, x_word)
        assert final == 0 and carry == change + delay
        low_slot = (x % base ** (change + delay + 1)) // base**change
        last_digit = low_slot // base**delay
        assert 0 <= last_digit < base - 1
        assert low_slot % base**delay == base**delay - 1
        count += 1
    return count


def check_factor_budget():
    delta = Fraction(1, 200)
    stage_parameters = ((Fraction(1, 2) - delta, Fraction(1, 3) - delta,
                         Fraction(1) - delta / 10, Fraction(2, 3)),
                        (Fraction(1, 2) - 2*delta, 0, Fraction(1),
                         Fraction(2, 3) + delta))
    smallest_gap = Fraction(1)
    checks = 0
    for d, y, least_scale, max_long_ratio in stage_parameters:
        for i, j in product(range(101), repeat=2):
            scale = least_scale + (1 - least_scale) * Fraction(i, 100)
            lower = scale / 2
            upper = scale * max_long_ratio
            long_leg = lower + (upper - lower) * Fraction(j, 100)
            short_leg = scale - long_leg
            d1 = max(y, d + scale / 2 - long_leg)
            d2 = d - d1
            assert 0 <= d1 <= d and 0 <= d2 <= d
            gaps = (scale - d1 - long_leg,
                    scale - d1 - 2*d2 - short_leg,
                    scale - d2 - long_leg,
                    scale - 2*d)
            assert min(gaps) > 0
            smallest_gap = min(smallest_gap, *gaps)
            checks += 1
    return checks, smallest_gap


def main():
    retained = discarded = conductor_tests = one_change = 0
    for base in range(2, 7):
        largest = base - 1
        constructions = (
            (1, [([largest] * 2, True), ([0], True)], 2, 1),
            (1, [([1, 0], False), ([0] * 2, True)], 2, 1),
            (2, [([0], True), ([largest, 0], False)], 3, 2),
        )
        for bottom, central, top, delay in constructions:
            word, pieces, high = make_case(base, bottom, central, top)
            a, b, c = check_case(base, bottom, word, pieces, high, delay)
            retained += a
            discarded += b
            conductor_tests += c
        for length in range(4, 7):
            for change in range(1, length - 1):
                one_change += check_one_change(base, length, change)
    budget_checks, least_gap = check_factor_budget()
    print(f"{retained} retained integer splits verified; {discarded} truncated")
    print(f"{conductor_tests} exact uniform-residue checks at excluded conductors")
    print(f"{one_change} single-change evaluations agree with the interval formula")
    print(f"{budget_checks} exact budget mesh points; least exponent gap {least_gap}")


if __name__ == "__main__":
    main()
