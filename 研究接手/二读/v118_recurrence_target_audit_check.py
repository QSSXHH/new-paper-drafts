"""Check the finite identities and target examples in the v118 audit."""

from fractions import Fraction
from itertools import product
from math import ceil, floor


def convergent_denominators(partial_quotients):
    denominators = [1, partial_quotients[0]]
    for quotient in partial_quotients[1:]:
        denominators.append(quotient * denominators[-1] + denominators[-2])
    return denominators


def check_ostrowski_block_gaps():
    checked = 0
    for partial_quotients in product(range(1, 4), repeat=6):
        denominators = convergent_denominators(partial_quotients)
        for start in range(1, len(partial_quotients)):
            for stop in range(start, len(partial_quotients) + 1):
                bounds = partial_quotients[start:stop]
                maximum = 0
                for digits in product(*(range(bound + 1) for bound in bounds)):
                    if any(
                        digit == bound and previous != 0
                        for previous, digit, bound in zip(digits, digits[1:], bounds[1:])
                    ):
                        continue
                    value = sum(
                        digit * denominators[start + offset]
                        for offset, digit in enumerate(digits)
                    )
                    maximum = max(maximum, value)
                expected = denominators[start - (stop - start) % 2]
                assert denominators[stop] - maximum == expected, (
                    partial_quotients,
                    start,
                    stop,
                )
                checked += 1
    return checked


def imposed_hit_measure(frequencies, hits, threshold):
    intervals = [(Fraction(0), Fraction(1))]
    for frequency, hit in zip(frequencies, hits):
        if not hit:
            continue
        intersections = []
        for lower, upper in intervals:
            first = ceil(frequency * lower - threshold)
            last = floor(frequency * upper + threshold)
            for nearest in range(first, last + 1):
                left = max(lower, (nearest - threshold) / frequency)
                right = min(upper, (nearest + threshold) / frequency)
                if left < right:
                    intersections.append((left, right))
        intervals = intersections
    return sum(right - left for left, right in intervals)


def check_coverings():
    ratio_bound = 3
    threshold = Fraction(1, 4 * (ratio_bound + 1))
    sequences = (
        (1, 2, 3, 5, 8, 13, 21, 34),
        (2, 4, 7, 12, 21, 37, 64),
        (3, 9, 13, 23, 61, 99),
    )
    checked = 0
    for frequencies in sequences:
        assert all(
            old <= new <= ratio_bound * old
            for old, new in zip(frequencies, frequencies[1:])
        )
        for hits in product((False, True), repeat=len(frequencies)):
            skipped = len(frequencies) - sum(hits)
            expected_bound = Fraction(
                frequencies[0] * (2 * ratio_bound) ** skipped, frequencies[-1]
            )
            assert imposed_hit_measure(frequencies, hits, threshold) <= expected_bound, (
                frequencies,
                hits,
            )
            checked += 1
    return checked


def check_zeckendorf_targets():
    fibonacci = [0, 1]
    for _ in range(30):
        fibonacci.append(fibonacci[-1] + fibonacci[-2])

    for index in range(8):
        scale = fibonacci[3 * index + 3]
        values = set()
        for lower_digits in product(range(2), repeat=index):
            digits = lower_digits + (1,)
            if any(left and right for left, right in zip(digits, digits[1:])):
                continue
            value = sum(digit * fibonacci[3 * j + 3] for j, digit in enumerate(digits))
            assert value % 2 == 0 and scale <= value < 2 * scale
            values.add(value)
        assert len(values) == fibonacci[index + 1]


def check_even_ostrowski_family(partial_quotients, stride):
    denominators = convergent_denominators(partial_quotients)
    for length in range(stride, len(partial_quotients) + 1, stride):
        allowed = range(stride - 1, length, stride)
        assert all(denominators[position] % 2 == 0 for position in allowed)

        values = set()
        for coefficients in product(range(2), repeat=len(allowed) - 1):
            digits = [0] * length
            for position, digit in zip(allowed, coefficients + (1,)):
                digits[position] = digit
            assert digits[0] < partial_quotients[0]
            assert all(
                digit < bound or (digit == bound and previous == 0)
                for previous, digit, bound in zip(
                    digits, digits[1:], partial_quotients[1:]
                )
            )
            value = sum(digit * denominator for digit, denominator in zip(digits, denominators))
            assert value % 2 == 0 and denominators[length - 1] <= value < denominators[length]
            values.add(value)
        assert len(values) == 2 ** (len(allowed) - 1)


def check_recurrence_examples():
    for partial_quotients in product((1, 3), repeat=9):
        check_even_ostrowski_family(partial_quotients, stride=3)
    check_even_ostrowski_family((1, 2) * 6, stride=4)

    expanding = [1, 3, 9, 25]
    for index in range(8):
        expanding.append(2 * (expanding[index + 3] + expanding[index + 2] + expanding[index]))
    assert all(current > sum(expanding[:index]) for index, current in enumerate(expanding))
    assert all(weight % 2 == 0 for weight in expanding[4:])

    for number_of_blocks in range(1, 9):
        weights = [3**index + 2**index for index in range(2 * number_of_blocks)]
        translation = sum(weights[1::2])
        values = set()
        for choices in product(range(2), repeat=number_of_blocks):
            value = sum(
                3 * weights[2 * index] if change else weights[2 * index + 1]
                for index, change in enumerate(choices)
            )
            assert value == translation + sum(
                change * 4**index for index, change in enumerate(choices)
            )
            values.add(value)
        assert len(values) == 2**number_of_blocks


if __name__ == "__main__":
    print(f"Ostrowski exact block gaps: {check_ostrowski_block_gaps():,} cases")
    print(f"Non-integral-ratio coverings: {check_coverings():,} cases")
    check_zeckendorf_targets()
    print("Native even Zeckendorf targets: 8 layers")
    check_recurrence_examples()
    print("Even Ostrowski families and both matrix examples: passed")
