from fractions import Fraction
from itertools import product
from math import gcd, isqrt


def factor_powers(value):
    powers = []
    divisor = 2
    while divisor * divisor <= value:
        exponent = 0
        while value % divisor == 0:
            value //= divisor
            exponent += 1
        if exponent:
            powers.append((divisor, exponent))
        divisor += 1
    if value > 1:
        powers.append((value, 1))
    return powers


def squarefree_lift_weight(denominator):
    factors = factor_powers(denominator)
    if any(exponent > 1 for _, exponent in factors):
        return Fraction(0)
    weight = Fraction(1)
    for prime, _ in factors:
        weight /= prime - 1
    return weight


def check_folded_principal_lifts():
    count = 0
    moduli = (1, 2, 8, 27, 125, 36, 72, 300, 441)
    for modulus, denominator in product(moduli, range(1, 45)):
        for numerator in range(denominator):
            if gcd(numerator, denominator) != 1:
                continue
            unreduced = modulus * denominator
            lift_weight = sum(
                squarefree_lift_weight(unreduced // gcd(unreduced, numerator + h * denominator))
                for h in range(modulus)
            )
            expected = Fraction(0)
            if gcd(modulus, denominator) == 1:
                expected = 2 ** len(factor_powers(modulus)) * squarefree_lift_weight(denominator)
            assert lift_weight == expected, (modulus, denominator, numerator)
            count += 1
    return count


def torus_distance(value):
    remainder = value % 1
    return min(remainder, 1 - remainder)


def check_close_pair_matching():
    count = 0
    for left_size, right_size in ((8, 27), (16, 81), (25, 49), (27, 16)):
        tolerance = Fraction(1, 3 * max(left_size, right_size))
        for center in (Fraction(0), Fraction(1, 7), Fraction(6, 7), Fraction(-2, 13)):
            pairs = [
                (left, right)
                for left, right in product(range(left_size), range(right_size))
                if torus_distance(
                    Fraction(left, left_size) - Fraction(right, right_size) - center
                ) <= tolerance
            ]
            assert len({left for left, _ in pairs}) == len(pairs)
            assert len({right for _, right in pairs}) == len(pairs)
            count += len(pairs)
    return count


def check_numerator_weight():
    left_period, right_period = 2**23, 3**15
    left = pow(right_period, -1, left_period)
    right = (right_period * left - 1) // left_period
    assert Fraction(left, left_period) - Fraction(right, right_period) == Fraction(
        1, left_period * right_period
    )
    assert min(left, left_period - left, right, right_period - right) > 100
    nearby = min(
        (abs(Fraction(h, left_period) - Fraction(j, right_period)), h, j)
        for h, j in product(range(1, 101), repeat=2)
    )
    return (left, right), nearby


def low_word_length(scale, base):
    length = 0
    while base ** (2 * (length + 1)) <= scale:
        length += 1
    return length


def adjacent_product(value, base, length):
    digits = [value // base**place % base for place in range(length)]
    return sum(left * right for left, right in zip(digits, digits[1:]))


def check_resonant_progressions():
    count = 0
    for base, length, dropped in ((3, 12, 4), (5, 7, 3), (6, 6, 2)):
        period = base**length
        coarse_step = base**dropped
        coarse_period = period // coarse_step
        for peak in range(1, base - 1):
            numerator_peak = Fraction(peak * period, base - 1)
            assert all(
                torus_distance((numerator_peak - numerator) / period)
                >= Fraction(coarse_step, (base - 1) * period)
                for numerator in range(0, period, coarse_step)
            )
            count += coarse_period
        for numerator in (1, coarse_step - 1, coarse_step + 1, period - 1):
            for coarse_numerator in (0, 1, coarse_period // 2, coarse_period - 1):
                assert (Fraction(numerator, period) + Fraction(coarse_numerator, coarse_period)).denominator > 1
                assert coarse_period % (
                    Fraction(numerator, period) + Fraction(coarse_numerator, coarse_period)
                ).denominator != 0
    return count


def check_exact_prime_pair():
    scale = 3**25
    first, second = 423644304739, 508373165803
    for prime in (first, second):
        assert prime >= 2 and all(prime % divisor for divisor in range(2, isqrt(prime) + 1))
    assert 49 * scale <= 100 * first < 51 * scale
    assert 59 * scale <= 100 * second < 61 * scale
    target = first + second
    cells = first % 20, second % 28
    assert gcd(cells[0], 20) == gcd(cells[1], 28) == 1
    binary_length = low_word_length(scale, 2)
    ternary_length = low_word_length(scale, 3)
    assert (binary_length, ternary_length) == (19, 12)
    values = (
        adjacent_product(first + 17, 2, binary_length),
        adjacent_product(43 - second, 3, ternary_length),
    )
    assert values == (3, 6), values
    return target, cells, values


if __name__ == '__main__':
    print('Exact squarefree principal-lift checks:', check_folded_principal_lifts())
    print('Exact close pairs covered by partial matchings:', check_close_pair_matching())
    print('Full-grid collision and closest positive numerator pair through 100:', check_numerator_weight())
    print('Nonzero digit-sum resonance grid checks:', check_resonant_progressions())
    print('Half-word prime pair, progression residues and exact values:', check_exact_prime_pair())
