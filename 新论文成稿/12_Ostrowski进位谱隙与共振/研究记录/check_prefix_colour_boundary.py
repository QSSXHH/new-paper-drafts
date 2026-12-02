"""Exact low-word geometry for a finite prefix and a constant cap tail."""

from dataclasses import dataclass
from functools import cmp_to_key
from itertools import product
from math import gcd


Affine = tuple[int, int]
Interval = tuple[Affine, Affine]
ZERO = (0, 0)
ONE = (1, 0)


def add(first: Affine, second: Affine) -> Affine:
    return first[0] + second[0], first[1] + second[1]


def subtract(first: Affine, second: Affine) -> Affine:
    return first[0] - second[0], first[1] - second[1]


def sign(value: int) -> int:
    return (value > 0) - (value < 0)


@dataclass(frozen=True)
class QuadraticAlpha:
    rational: int
    radical: int
    denominator: int
    radicand: int

    def compare(self, first: Affine, second: Affine) -> int:
        constant, coefficient = subtract(first, second)
        rational = self.denominator * constant + self.rational * coefficient
        radical = self.radical * coefficient
        if rational == 0:
            return sign(radical)
        if radical == 0 or sign(rational) == sign(radical):
            return sign(rational)
        return sign(rational) * sign(rational**2 - self.radicand * radical**2)

    def wrap(self, value: Affine, modulus: int) -> Affine:
        constant, coefficient = value
        lower = (constant + min(0, coefficient)) // modulus
        upper = (constant + max(0, coefficient)) // modulus + 1
        while upper - lower > 1:
            middle = (lower + upper) // 2
            if self.compare((middle * modulus, 0), value) <= 0:
                lower = middle
            else:
                upper = middle
        return subtract(value, (lower * modulus, 0))


def convergents(caps: tuple[int, ...]) -> tuple[list[int], list[int]]:
    numerators = [0]
    denominators = [1]
    older_numerator, older_denominator = 1, 0
    for cap in caps:
        numerator = cap * numerators[-1] + older_numerator
        denominator = cap * denominators[-1] + older_denominator
        older_numerator, older_denominator = numerators[-1], denominators[-1]
        numerators.append(numerator)
        denominators.append(denominator)
    return numerators, denominators


def with_constant_tail(prefix: tuple[int, ...], cap: int) -> QuadraticAlpha:
    numerators, denominators = convergents(prefix)
    radicand = cap**2 + 4
    numerator_rational = 2 * numerators[-1] - cap * numerators[-2]
    numerator_radical = numerators[-2]
    denominator_rational = 2 * denominators[-1] - cap * denominators[-2]
    denominator_radical = denominators[-2]
    rational = (
        numerator_rational * denominator_rational
        - numerator_radical * denominator_radical * radicand
    )
    radical = numerator_radical * denominator_rational - numerator_rational * denominator_radical
    denominator = denominator_rational**2 - radicand * denominator_radical**2
    common = sign(denominator) * gcd(rational, radical, denominator)
    return QuadraticAlpha(rational // common, radical // common, denominator // common, radicand)


def digits(number: int, denominators: list[int], caps: tuple[int, ...]) -> list[int]:
    assert 0 <= number < denominators[len(caps)]
    word = [0] * len(caps)
    for index in range(len(caps) - 1, -1, -1):
        word[index], number = divmod(number, denominators[index])
    assert word[0] < caps[0]
    for index in range(1, len(word)):
        assert word[index] <= caps[index]
        assert word[index] < caps[index] or word[index - 1] == 0
    return word


def true_colours(
    prefix: tuple[int, ...], tail_cap: int, modulus: int, residue: int
) -> tuple[QuadraticAlpha, list[list[Interval]], set[int], tuple[int, int]]:
    depth = len(prefix)
    numerators, denominators = convergents(prefix + (tail_cap,))
    alpha = with_constant_tail(prefix, tail_cap)
    determinant = (
        denominators[depth] * numerators[depth + 1]
        - denominators[depth + 1] * numerators[depth]
    )
    assert abs(determinant) == 1
    linear = determinant * (numerators[depth + 1] - numerators[depth]) % modulus
    floor = determinant * (denominators[depth] - denominators[depth + 1]) % modulus
    orientation = (-1) ** depth
    error = (-orientation * numerators[depth], orientation * denominators[depth])
    preceding_error = (
        orientation * numerators[depth - 1], -orientation * denominators[depth - 1]
    )
    residuals = set()
    partition = []
    for low in range(denominators[depth]):
        low_digits = digits(low, denominators, prefix)
        local_colour = sum(
            digit * (1 - linear * denominators[index] - floor * numerators[index])
            for index, digit in enumerate(low_digits)
        ) % modulus
        residuals.add(local_colour)
        terminal = int(low_digits[-1] > 0)
        width = preceding_error if terminal else add(preceding_error, error)
        left_index = low + 1
        if orientation > 0:
            left_index -= denominators[depth]
        else:
            left_index -= denominators[depth - 1] + terminal * denominators[depth]
        left = alpha.wrap((0, left_index), 1)
        right = add(left, width)
        pieces = [(left, right)]
        if alpha.compare(right, ONE) > 0:
            pieces = [(left, ONE), (ZERO, subtract(right, ONE))]
        for sheet in range(modulus):
            colour = (linear * residue + floor * sheet + local_colour) % modulus
            for first, last in pieces:
                offset = (sheet, 0)
                partition.append((add(first, offset), add(last, offset), colour))

    key = cmp_to_key(alpha.compare)
    partition.sort(key=lambda part: key(part[0]))
    intervals: list[list[Interval]] = [[] for _ in range(modulus)]
    expected = ZERO
    for left, right, colour in partition:
        assert left == expected
        assert alpha.compare(left, right) < 0
        expected = right
        old_intervals = intervals[colour]
        if old_intervals and old_intervals[-1][1] == left:
            old_intervals[-1] = old_intervals[-1][0], right
        else:
            old_intervals.append((left, right))
    assert expected == (modulus, 0)
    return alpha, intervals, residuals, (linear, floor)


def overlap(
    alpha: QuadraticAlpha, first: list[Interval], second: list[Interval],
    target: Affine, modulus: int,
) -> Affine:
    key = cmp_to_key(alpha.compare)
    result = ZERO
    for start, stop in first:
        for other_start, other_stop in second:
            for wrap_index in (0, 1):
                lifted_target = add(target, (wrap_index * modulus, 0))
                left = max(start, subtract(lifted_target, other_stop), key=key)
                right = min(stop, subtract(lifted_target, other_start), key=key)
                if alpha.compare(left, right) < 0:
                    result = add(result, subtract(right, left))
    return result


def knots(
    alpha: QuadraticAlpha, first: list[Interval], second: list[Interval], modulus: int
) -> list[Affine]:
    points = {ZERO}
    for first_interval in first:
        for second_interval in second:
            for first_end, second_end in product(first_interval, second_interval):
                points.add(alpha.wrap(add(first_end, second_end), modulus))
    return sorted(points, key=cmp_to_key(alpha.compare))


def zero_targets(
    alpha: QuadraticAlpha, first: list[Interval], second: list[Interval], modulus: int
) -> list[Affine]:
    return [
        target for target in knots(alpha, first, second, modulus)
        if overlap(alpha, first, second, target, modulus) == ZERO
    ]


def search_short_prefixes() -> list[tuple[int, ...]]:
    witnesses = []
    for depth in (1, 2):
        for prefix in product(range(1, 5), repeat=depth):
            if prefix[-1] == 2:
                continue
            alpha, colours, residuals, _ = true_colours(prefix, 2, 2, 1)
            if len(residuals) < 2 or len(colours[0]) < 2:
                continue
            components = len(colours[0])
            if colours[0][0][0] == ZERO and colours[0][-1][1] == (2, 0):
                components -= 1
            if components < 2:
                continue
            zeros = zero_targets(alpha, colours[0], colours[1], 2)
            if len(zeros) == 1:
                witnesses.append(prefix)
    return witnesses


def check_exact_targets() -> None:
    prefix = (3, 1)
    alpha, colours, residuals, coefficients = true_colours(prefix, 2, 2, 1)
    assert residuals == {0, 1}
    assert coefficients == (0, 1)
    assert colours[0] == [
        ((0, 0), (1, -2)), ((1, -1), (1, 0)), ((2, -2), (2, -1))
    ]
    assert true_colours(prefix, 2, 2, 0)[1] == colours
    for first, second in product(range(2), repeat=2):
        zero = (2, -2) if first == second else (1, -2)
        assert zero_targets(alpha, colours[first], colours[second], 2) == [zero]
    print("The three-arc profile has one isolated zero for each colour pair.")

    caps = prefix + (2,) * 11
    numerators, denominators = convergents(caps)
    for index in (4, 6, 8, 10, 12):
        denominator, numerator = denominators[index], numerators[index]
        assert denominator % 2 == 0 and numerator % 2 == 1
        error = (-numerator, denominator)
        first_target = denominator - 4
        second_target = 2 * denominator - 4
        first_rotation = alpha.wrap((0, first_target + 2), 2)
        second_rotation = alpha.wrap((0, second_target + 2), 2)
        assert overlap(alpha, colours[0], colours[1], first_rotation, 2) == (
            3 * error[0], 3 * error[1]
        )
        for colour in (0, 1):
            assert overlap(alpha, colours[colour], colours[colour], second_rotation, 2) == (
                6 * error[0], 6 * error[1]
            )
        sums = [sum(digits(n, denominators, caps[:index + 1])) for n in range(second_target + 1)]
        for first, second in ((0, 1), (1, 0)):
            assert not [
                n for n in range(first_target + 1)
                if (sums[n] % 2, sums[first_target - n] % 2) == (first, second)
            ]
        for colour, expected in ((0, [denominator - 2]), (1, [denominator - 3, denominator - 1])):
            actual = [
                n for n in range(second_target + 1)
                if (sums[n] % 2, sums[second_target - n] % 2) == (colour, colour)
            ]
            assert actual == expected
        assert sums[denominator - 2] == index
        assert sums[denominator - 3] == sums[denominator - 1] == index - 1
        for first_modulus, second_modulus in ((4, 6), (8, 10)):
            expected_residues = (index - 1) % first_modulus, (index - 1) % second_modulus
            pairs = [
                n for n in range(second_target + 1)
                if (sums[n] % first_modulus, sums[second_target - n] % second_modulus)
                == expected_residues
            ]
            assert pairs == [denominator - 3, denominator - 1]
        if index == 10:
            mod_eight = [
                n for n in range(second_target + 1)
                if (sums[n] % 8, sums[second_target - n] % 8) == (1, 1)
            ]
            assert mod_eight == [5161, 5163]
            assert all(n % 2 == 1 for n in mod_eight)
            assert mod_eight[0] % 13 == mod_eight[1] % 3 == 0
            print("Modulo 8 the only (1,1) first summands at N'=10324 are 5161 and 5163.")
        print(f"j={index}: exact near-zero overlap, empty mixed class and exact same-colour lifts.")

    assert denominators[10] == 5164
    start = denominators[10] % 39, denominators[9] % 39
    assert start == (16, 33)
    state = start
    seen = set()
    while state not in seen:
        seen.add(state)
        state = (2 * state[0] + state[1]) % 39, state[0]
    assert state == start and len(seen) == 56
    assert (start[0] - 1) % 3 == (start[0] - 3) % 13 == 0
    print("Modulo 39 the state has period 56. Both odd candidates are composite at j=10 mod 56.")


if __name__ == "__main__":
    found = search_short_prefixes()
    assert found == [(3, 1), (3, 3), (4, 1), (4, 3)]
    print(f"Nonconstant low-colour witnesses with an isolated zero: {found}")
    check_exact_targets()
