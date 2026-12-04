"""Finite checks for the central-band digit transfer and its exception count."""

from collections import Counter
from fractions import Fraction
from math import ceil, comb, floor


def digits(value, base, width):
    word = []
    for _ in range(width):
        value, digit = divmod(value, base)
        word.append(digit)
    return word


def digit_sum(value, base):
    total = 0
    while value:
        value, digit = divmod(value, base)
        total += digit
    return total


def is_mixed(previous, current, base):
    return (0 < current < base - 1) or {previous, current} == {0, base - 1}


def mixed_positions(word, base):
    return {
        index
        for index in range(1, len(word))
        if is_mixed(word[index - 1], word[index], base)
    }


def check_affine_splitting():
    cases = 0
    all_carry_pairs = set()
    for base in (2, 3, 4):
        height = base**3
        slopes = (1, base, base + 1)
        for power in (base**exponent for exponent in range(4)):
            for shift in {0, 1, power - 1, power, power + 1, height - 1, height + 5}:
                shift_high, shift_low = divmod(shift, power)
                for left_slope, right_slope in zip(slopes, reversed(slopes)):
                    for intercept in range(2 * base):
                        for index in range(2 * height):
                            top_index, residue = divmod(index, power)
                            carries = []
                            for slope, offset in ((left_slope, intercept), (right_slope, 2 * intercept + 1)):
                                value = slope * index + offset
                                head, low = divmod(value, power)
                                assert head == slope * top_index + (slope * residue + offset) // power
                                carry, shifted_low = divmod(low + shift_low, power)
                                carries.append(carry)
                                assert digit_sum(value, base) == digit_sum(low, base) + digit_sum(head, base)
                                expected = digit_sum(shifted_low, base) + digit_sum(head + shift_high + carry, base)
                                assert digit_sum(value + shift, base) == expected
                                assert value // height == head // (height // power)
                                for cutoff in (power, height):
                                    if value // cutoff == (value + slope) // cutoff:
                                        assert value // height == (value + slope) // height
                            all_carry_pairs.add(tuple(carries))
                            cases += 1
    assert all_carry_pairs == {(0, 0), (0, 1), (1, 0), (1, 1)}
    return cases


def check_window_reflection():
    cases = 0
    for base in (2, 3, 5):
        length = 4
        scale = base**length
        for target in range(scale):
            complement = scale - 1 - target
            for removed in range(length):
                for start in range(length - removed):
                    for width in range(1, length + 1 - removed - start):
                        block = base**width
                        place = base ** (removed + start)
                        cutoff = place * block
                        raw = (target // place) % block
                        unshifted_mix = mixed_positions(digits(raw, base, width), base)
                        for low_carry in (0, 1):
                            for window_carry in (0, 1):
                                top = complement // base**removed
                                top_shifted = (top + low_carry) // base**start
                                shift_increment = top_shifted - top // base**start
                                reflected = (block - 1 - top_shifted - window_carry) % block
                                assert shift_increment in (0, 1)
                                assert reflected == (raw - shift_increment - window_carry) % block
                                truncated_top = (complement % cutoff) // base**removed
                                truncated = (block - 1 - (truncated_top + low_carry) // base**start - window_carry) % block
                                assert reflected == truncated
                                reflected_mix = mixed_positions(digits(reflected, base, width), base)
                                assert len(unshifted_mix ^ reflected_mix) <= shift_increment + window_carry
                                cases += 1
    return cases


def check_entropy_bound():
    cases = 0
    for base in (2, 3, 5, 7):
        for preceding in range(base):
            counts = {(preceding, 0): 1}
            for width in range(1, 25):
                next_counts = Counter()
                for (previous, mixed), count in counts.items():
                    for current in range(base):
                        next_counts[current, mixed + is_mixed(previous, current, base)] += count
                counts = next_counts
                assert sum(counts.values()) == base**width
                for mixed in range(width + 1):
                    count = sum(counts.get((digit, mixed), 0) for digit in range(base))
                    assert count <= 2 * base * (2 * base)**mixed * comb(width, mixed)
                    cases += 1
    return cases


def check_exponent_margins_and_binary_family():
    delta = Fraction(1, 200)
    cases = (
        (delta / 2, delta / 4),
        (delta - delta / 100, delta / 100),
        (delta - delta / 10_000, delta / 10_000),
    )
    for upper_depth, lower_depth in cases:
        epsilon = min(lower_depth, delta - upper_depth) / 1024
        first_endpoint, last_endpoint = 1 - upper_depth, 1 - lower_depth
        height = 1 - lower_depth / 2
        moduli = 1 - (delta + upper_depth) / 2
        assert moduli < first_endpoint and 1 - delta < first_endpoint
        assert lower_depth - 3 * epsilon > epsilon
        assert last_endpoint + upper_depth * epsilon / 400 < height
        for endpoint in (first_endpoint, last_endpoint):
            assert endpoint + (height - endpoint) / 18 < height

    length = 250_000
    sigma = delta / 50
    band_left = floor((1 - delta / 2) * length)
    band_right = ceil((1 - delta / 4) * length)
    start = floor((1 - 3 * delta / 8) * length)
    cluster = ceil(sigma * length) + 2
    assert band_left < start < start + cluster < band_right
    target = [0] * length
    target[-1] = 1
    for index in range(cluster):
        target[start + index] = index % 2
    mix = mixed_positions(target, 2)
    assert not target[0]
    assert len(mix & set(range(band_left, band_right))) >= sigma * length
    assert not mix & set(range(ceil(length / 8), floor(length / 4)))
    top_left = floor((1 - 6 * delta / 100) * length)
    top_right = ceil((1 - delta / 100) * length)
    assert band_right < top_left < top_right < length - 1
    assert not mix & set(range(top_left, top_right))
    return len(cases), length, len(mix & set(range(band_left, band_right)))


if __name__ == '__main__':
    print(f'Affine split and mask cells: {check_affine_splitting()} cases, all four carry pairs.')
    print(f'Window reflection and at-most-two changes: {check_window_reflection()} cases.')
    print(f'Low-mixing word-count bound: {check_entropy_bound()} dynamic-programming cells.')
    margins, length, mixing_count = check_exponent_margins_and_binary_family()
    print(f'Exponent margins: {margins} choices. Binary witness: {length} digits, {mixing_count} band positions.')
