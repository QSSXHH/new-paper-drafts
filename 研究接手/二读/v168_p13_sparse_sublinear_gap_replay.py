"""Exact finite checks of the sublinear-gap transfer identities."""

from fractions import Fraction
from math import gcd
from random import Random


def interval_mask(x, start, width, radius, period):
    local = (x - start) % period
    if local > width:
        return Fraction(0)
    overlap = max(0, min(local + radius, width - radius) - max(local - radius, radius))
    return Fraction(overlap, 2 * radius)


def check_sampled_smoothing():
    identity_count = grid_count = 0
    for base in (2, 3, 4, 6):
        for exponent in (4, 5):
            width = base**exponent
            radius = base ** (exponent - 4)
            period = base * width
            start = (base - 1) * width
            for x in range(period):
                sampled = sum(
                    start + radius <= (x - shift) % period < start + width - radius
                    for shift in range(-radius + 1, radius + 1)
                )
                value = interval_mask(x, start, width, radius, period)
                assert value == Fraction(sampled, 2 * radius)
                if value:
                    assert start <= x < start + width
                identity_count += 1
            for point in range(0, period, radius):
                left = interval_mask(point, start, width, radius, period)
                right = interval_mask(point + radius, start, width, radius, period)
                middle = interval_mask(Fraction(2 * point + radius, 2), start, width, radius, period)
                assert middle == (left + right) / 2
                grid_count += 1
    return identity_count, grid_count


def multiply_by_affine(coefficients, left, right):
    product = [Fraction(0)] * (len(coefficients) + 1)
    for index, coefficient in enumerate(coefficients):
        product[index] += coefficient * left
        product[index + 1] += coefficient * (right - left)
    return product


def check_positive_product():
    rng = Random(16837)
    count = 0
    for size in (1, 2, 3, 5, 8, 13):
        for _ in range(80):
            factors = [(Fraction(rng.randrange(17), 16), Fraction(rng.randrange(17), 16)) for _ in range(size)]
            coefficients = [Fraction(1)]
            for left, right in factors:
                coefficients = multiply_by_affine(coefficients, left, right)
            integral = sum(coefficient / (index + 1) for index, coefficient in enumerate(coefficients))
            sampled = []
            for numerator in range(25):
                point = Fraction(numerator, 24)
                value = Fraction(1)
                for left, right in factors:
                    value *= left + point * (right - left)
                sampled.append(value)
            variation = sum(abs(right - left) for left, right in zip(sampled, sampled[1:]))
            assert max(sampled) <= 3 * (size + 1) * integral
            assert variation <= 2 * max(sampled)
            count += 1
    return count


def convergent_under(value, limit):
    numerator, denominator = value.numerator, value.denominator
    old_p, p = 0, 1
    old_q, q = 1, 0
    while denominator:
        quotient, residue = divmod(numerator, denominator)
        next_p, next_q = quotient * p + old_p, quotient * q + old_q
        if next_q > limit:
            break
        old_p, p, old_q, q = p, next_p, q, next_q
        numerator, denominator = denominator, residue
    return Fraction(p, q)


def check_real_phase():
    rng = Random(16823)
    count = 0
    for base in (2, 3, 4, 6):
        for width in (128, 224, 360):
            main_scale = base**width
            cut = 3 * width // 4
            candidates = (8, 12, 16)
            for gap in candidates:
                cutoff = main_scale // base ** (gap // 4)
                for power in (cut, cut - 7, cut - 13):
                    denominator = base**power
                    for _ in range(15):
                        numerator = rng.randrange(1, denominator)
                        if gcd(numerator, denominator) != 1:
                            numerator = 1
                        beta = Fraction(rng.randrange(-9, 10), base ** (cut + gap // 2 + 5))
                        phase = Fraction(numerator, denominator) + beta
                        approximant = convergent_under(phase, cutoff)
                        error = abs(phase - approximant)
                        measure = approximant.denominator * (1 + main_scale * error)
                        assert error < Fraction(1, approximant.denominator**2)
                        assert base ** (gap // 4) <= measure <= 2 * cutoff
                        count += 1
    return count


def digits(value, base, width):
    word = []
    for _ in range(width):
        value, digit = divmod(value, base)
        word.append(digit)
    return word


def carries(target_word, first_word):
    states = [0]
    for target_digit, first_digit in zip(target_word, first_word):
        states.append(int(first_digit + states[-1] > target_digit))
    return states


def runs(target_word, base, start, end):
    first = start
    while first < end:
        value = target_word[first]
        last = first + 1
        if value in (0, base - 1):
            while last < end and target_word[last] == value:
                last += 1
        else:
            while last < end and target_word[last] not in (0, base - 1):
                last += 1
        yield first, last, value
        first = last


def check_one_global_path():
    rng = Random(16879)
    count = gap_count = 0
    for base in (2, 3, 4, 6):
        width, lower, upper = 35, 4, 31
        gap_start, gap_end = 21, 28
        for _ in range(160):
            target = rng.randrange(base ** (width - 1), base**width)
            target_word = digits(target, base, width)
            extreme = rng.choice((0, base - 1))
            target_word[gap_start:gap_end] = [extreme] * (gap_end - gap_start)
            target = sum(digit * base**index for index, digit in enumerate(target_word))
            witness = rng.randrange(1, target)
            witness_digits = digits(witness, base, width)
            original = carries(target_word, witness_digits)
            modulus = rng.choice((1, 2, 3, 4))
            forced = {position: witness_digits[position] for position in range(width) if position < lower or position >= upper}
            segments = []
            for start, end in ((lower, gap_start), (gap_start, gap_end), (gap_end, upper)):
                segments.extend(runs(target_word, base, start, end))
            for start, end, target_digit in segments:
                if target_digit not in (0, base - 1):
                    for position in range(start, end):
                        forced[position] = witness_digits[position]
                    continue
                stable = int(target_digit == 0)
                if original[start] == stable:
                    continue
                for position in range(start, end):
                    if witness_digits[position] != target_digit:
                        delay = (position - start) % modulus
                        for fixed_position in range(start, start + delay):
                            forced[fixed_position] = target_digit
                        forced[start + delay] = 1 if target_digit == 0 else 0
                        break
                else:
                    for position in range(start, end):
                        forced[position] = target_digit
            for _ in range(10):
                first_word = [forced.get(index, rng.randrange(base)) for index in range(width)]
                actual = carries(target_word, first_word)
                assert actual[-1] == 0
                assert (sum(actual) - sum(original)) % modulus == 0
                assert all(actual[start] == original[start] and actual[end] == original[end] for start, end, _ in segments)
                if gap_end - 1 not in forced:
                    assert all(position not in forced for position in range(gap_start + modulus, gap_end))
                    gap_count += 1
                count += 1
    return count, gap_count


def main():
    samples, grid = check_sampled_smoothing()
    print("Exact sampled convolutions:", samples, "affine grid checks:", grid)
    print("Exact positive product integral/variation checks:", check_positive_product())
    print("Exact Dirichlet phase-scale checks:", check_real_phase())
    paths, retained = check_one_global_path()
    print("Exact global compressed paths:", paths, "free chosen interval hits:", retained)


if __name__ == "__main__":
    main()
