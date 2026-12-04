"""Replay the exact colour and CRT checks for Section 15."""

from dataclasses import dataclass
from fractions import Fraction
from math import gcd, lcm


WINDOW_LOWER = Fraction(1, 12)
WINDOW_UPPER = Fraction(3, 7)
DIGIT_MODULI = (2, 3, 4, 5, 7, 8, 10)


@dataclass(frozen=True)
class Case:
    resonance: int
    fold: int
    physical_modulus: int
    caps: tuple[int, ...]
    lock_depth: int
    end_length: int
    expected: tuple[int, int, int, int, int]


CASES = (
    Case(2, 3, 3, (2, 1, 1, 3, 2, 4, 2, 4, 1, 3), 2, 2,
         (2242, 259, 213, 130, 3626)),
    Case(3, 2, 4, (2, 1, 1, 2, 3, 6, 3, 6, 1, 2), 2, 2,
         (6438, 558, 232, 186, 7812)),
    Case(2, 1, 1, (2, 4, 2, 4, 2, 4, 2, 4), 2, 0,
         (1996, 690, 28, 344, 9660)),
)


def convergents(caps: tuple[int, ...]) -> tuple[list[int], list[int]]:
    numerators = [0]
    denominators = [1]
    previous_numerator, previous_denominator = 1, 0
    for cap in caps:
        numerator, denominator = numerators[-1], denominators[-1]
        numerators.append(cap * numerator + previous_numerator)
        denominators.append(cap * denominator + previous_denominator)
        previous_numerator, previous_denominator = numerator, denominator
    return numerators, denominators


def greedy_digits(value: int, denominators: list[int], depth: int) -> tuple[int, ...]:
    digits = [0] * depth
    for index in range(depth - 1, -1, -1):
        digits[index], value = divmod(value, denominators[index])
    assert value == 0
    return tuple(digits)


def numerator_label(digits: tuple[int, ...], numerators: list[int]) -> int:
    return sum(digit * numerator for digit, numerator in zip(digits, numerators))


def check_case(case: Case) -> tuple[int, int, int]:
    resonance = case.resonance
    physical = case.physical_modulus
    fold_cover = lcm(resonance, case.fold)
    joined_modulus = lcm(resonance, physical)
    depth = len(case.caps)
    low_cut = case.lock_depth + case.end_length
    high_cut = depth - case.end_length
    assert all(cap % resonance == 0 for cap in case.caps[low_cut:high_cut - 1])

    numerators, denominators = convergents(case.caps + (2, 4) * 15)
    target = min(denominators[depth] - 2, denominators[depth - 1] + 36)
    target -= target % 2
    assert denominators[depth - 1] <= target < denominators[depth]
    physical_class = next(
        residue for residue in range(physical)
        if gcd(residue * (target - residue), physical) == 1
    )
    alpha_bounds = sorted((
        Fraction(numerators[-2], denominators[-2]),
        Fraction(numerators[-1], denominators[-1]),
    ))

    # The row takes value one on the two columns at the lower edge.
    determinant = (
        denominators[low_cut - 1] * numerators[low_cut]
        - denominators[low_cut] * numerators[low_cut - 1]
    )
    assert abs(determinant) == 1
    denominator_coefficient = determinant * (numerators[low_cut] - numerators[low_cut - 1])
    numerator_coefficient = determinant * (denominators[low_cut - 1] - denominators[low_cut])
    defects = [
        1 - denominator_coefficient * denominators[index]
        - numerator_coefficient * numerators[index]
        for index in range(depth)
    ]
    assert all(defect % resonance == 0 for defect in defects[low_cut - 1:high_cut])

    colours = {}
    samples = 0
    nonunit_refinements = 0
    crt_checks = 0
    for first in range(physical_class, target + 1, physical):
        second = target - first
        first_digits = greedy_digits(first, denominators, depth)
        second_digits = greedy_digits(second, denominators, depth)
        first_floor = numerator_label(first_digits, numerators)
        second_floor = numerator_label(second_digits, numerators)
        for alpha in alpha_bounds:
            assert int((first + 1) * alpha) == first_floor
            assert int((second + 1) * alpha) == second_floor

        # Consecutive convergents enclose the true angle, including its fold.
        membership = []
        for alpha in alpha_bounds:
            angle = ((first + 1) * alpha - first_floor + first_floor % case.fold) / case.fold
            membership.append(WINDOW_LOWER < angle < WINDOW_UPPER)
        assert membership[0] == membership[1]
        if not membership[0]:
            continue

        first_sum, second_sum = sum(first_digits), sum(second_digits)
        colour = (first_sum % resonance, second_sum % resonance)
        residue = first % joined_modulus
        cell = (
            residue, first_digits[:low_cut], second_digits[:low_cut],
            first_floor % fold_cover, second_floor % fold_cover,
            first_floor + second_floor,
            first_digits[high_cut:], second_digits[high_cut:],
        )
        assert colours.setdefault(cell, colour) == colour

        for value, floor, digits, expected_colour in (
            (first, first_floor, first_digits, colour[0]),
            (second, second_floor, second_digits, colour[1]),
        ):
            correction = sum(
                defects[index] * digit for index, digit in enumerate(digits)
                if index < low_cut - 1 or index >= high_cut
            )
            row = denominator_coefficient * value + numerator_coefficient * floor
            assert (row + correction) % resonance == expected_colour

        samples += 1
        if gcd(residue * (target - residue), joined_modulus) != 1:
            nonunit_refinements += 1
        for digit_modulus in DIGIT_MODULI:
            common_divisor = gcd(digit_modulus, resonance)
            joint_modulus = lcm(digit_modulus, resonance)
            for value, expected_colour in zip((first_sum, second_sum), colour):
                digit_residue = value % digit_modulus
                assert (digit_residue - expected_colour) % common_divisor == 0
                lifts = [
                    lift for lift in range(digit_residue, joint_modulus, digit_modulus)
                    if lift % resonance == expected_colour
                ]
                assert lifts == [value % joint_modulus]
                crt_checks += 1

    result = target, samples, len(colours), nonunit_refinements, crt_checks
    assert result == case.expected, (case, result)
    print(
        f"g={resonance}, h0={case.fold}, G={physical}, D={joined_modulus}, N={target}: "
        f"{samples} samples, {len(colours)} exact colour cells, "
        f"{nonunit_refinements} nonunit refinements, {crt_checks} CRT checks"
    )
    return samples, len(colours), crt_checks


def check_pell_obstruction() -> None:
    lower, upper = Fraction(7, 5), Fraction(3, 2)
    assert lower**2 < 2 < upper**2
    assert Fraction(1, 4) < Fraction(3, 2) * (lower - 1)
    assert Fraction(3, 2) * (upper - 1) < 1
    print("Pell folded obstruction interval certified")


def main() -> None:
    counts = [check_case(case) for case in CASES]
    samples, cells, crt_checks = (sum(column) for column in zip(*counts))
    assert (samples, cells, crt_checks) == (1507, 473, 21098)
    print(f"Total: {samples} samples, {cells} exact colour cells, {crt_checks} CRT checks")
    check_pell_obstruction()


if __name__ == "__main__":
    main()

