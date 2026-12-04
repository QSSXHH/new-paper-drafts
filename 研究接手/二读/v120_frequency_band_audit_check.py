"""Reproduce the rational band optima and finite v120 checks."""

from fractions import Fraction
from itertools import combinations, product
from math import ceil, comb, floor, gcd


def union_length(intervals):
    merged = []
    for left, right in sorted(intervals):
        if merged and left <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], right))
        else:
            merged.append((left, right))
    return sum(right - left for left, right in merged)


def chain_union(rates, times):
    return union_length(
        (rate * times[index], rate * times[index + 1])
        for index, rate in enumerate(rates)
    )


def evaluation_row(index, size, scale=1):
    if index == 0:
        return (0,) * size
    return tuple(scale if slot == index - 1 else 0 for slot in range(size))


def solve_vertex(equations):
    matrix = [[Fraction(value) for value in row] for row in equations]
    for column in range(len(equations)):
        pivot = next((j for j in range(column, len(matrix)) if matrix[j][column]), None)
        if pivot is None:
            return None
        matrix[column], matrix[pivot] = matrix[pivot], matrix[column]
        divisor = matrix[column][column]
        matrix[column] = [value / divisor for value in matrix[column]]
        for index, row in enumerate(matrix):
            if index != column and row[column]:
                factor = row[column]
                matrix[index] = [value - factor * slot for value, slot in zip(row, matrix[column])]
    return tuple(-row[-1] for row in matrix)


def optimum_by_endpoints(rates):
    size = len(rates)
    endpoints = {
        evaluation_row(position, size, rate)
        for index, rate in enumerate(rates)
        for position in (index, index + 1)
    }
    equations = set()
    for left, right in combinations(endpoints, 2):
        coefficients = tuple(x - y for x, y in zip(left, right))
        nonzero = next((value for value in coefficients[:-1] if value), 0)
        if not nonzero:
            continue
        divisor = gcd(*coefficients) * (1 if nonzero > 0 else -1)
        equations.add(tuple(value // divisor for value in coefficients))

    best = None
    for intersection in combinations(sorted(equations), size - 1):
        point = solve_vertex(intersection)
        if point is None:
            continue
        times = (Fraction(0), *point, Fraction(1))
        if any(left > right for left, right in zip(times, times[1:])):
            continue
        measure = chain_union(rates, times)
        best = measure if best is None else min(best, measure)
    return best


def geometric_times(larger_rate, smaller_rate, high_runs):
    ratio = Fraction(larger_rate, smaller_rate)
    internal = tuple(ratio ** (-power) for power in range(2 * high_runs, 0, -1))
    return (Fraction(0), *internal, Fraction(1))


def check_optima():
    assert optimum_by_endpoints((1, 2)) == optimum_by_endpoints((2, 1)) == 1
    for low, high, runs, expected in (
        (1, 2, 1, Fraction(3, 4)),
        (1, 2, 2, Fraction(11, 16)),
        (2, 3, 2, Fraction(110, 81)),
    ):
        rates = (low, high) * runs + (low,)
        assert optimum_by_endpoints(rates) == expected
        assert chain_union(rates, geometric_times(high, low, runs)) == expected
        print(f"Exact arrangement minimum for {rates}: {expected}")
    seven = (1, 2) * 3 + (1,)
    assert chain_union(seven, geometric_times(2, 1, 3)) == Fraction(43, 64)
    print("Exact seven-stage optimizer verifies 43/64")


def hit_measure(exponents, hits, threshold):
    intervals = [(Fraction(0), Fraction(1))]
    for exponent, hit in zip(exponents, hits):
        if not hit:
            continue
        frequency = 2**exponent
        intersections = []
        for left, right in intervals:
            first = ceil(left * frequency - threshold)
            last = floor(right * frequency + threshold)
            for nearest in range(first, last + 1):
                inner_left = max(left, (nearest - threshold) / frequency)
                inner_right = min(right, (nearest + threshold) / frequency)
                if inner_left < inner_right:
                    intersections.append((inner_left, inner_right))
        intervals = intersections
    return sum(right - left for left, right in intervals)


def check_sorted_covering():
    checked = 0
    for bands in (
        (range(0, 5, 2), range(3, 7, 3), range(9, 11)),
        (range(1, 8, 3), range(2, 7, 2), range(8, 9)),
        (range(0, 1), range(3, 6, 2), range(5, 10, 2)),
    ):
        exponents = sorted({exponent for band in bands for exponent in band})
        length = union_length((band[0], band[-1]) for band in bands)
        step = max(band.step for band in bands)
        threshold = Fraction(1, 4 * (1 + 2**step))
        for hits in product((False, True), repeat=len(exponents)):
            missed = len(exponents) - sum(hits)
            bound = Fraction(2 ** (2 * step * missed), 2**length)
            assert hit_measure(exponents, hits, threshold) <= bound
            checked += 1
    return checked


def injected_family(choices, first_cut, second_cut):
    base, block_length = 4, 16
    digits = [0, 0, 0]
    for index, change in enumerate(choices):
        if index == first_cut:
            digits.extend([2] + [0] * (block_length - 1))
        if index == second_cut:
            digits.extend([3] + [0] * (block_length - 1))
        digit = base if first_cut <= index < second_cut else base**2
        digits.extend([0, 1] if change else [digit, 0])
        digits.extend([0] * (block_length - 2))
    if first_cut == len(choices):
        digits.extend([2] + [0] * (block_length - 1))
    if second_cut == len(choices):
        digits.extend([3] + [0] * (block_length - 1))

    value = sum(digit * (base**i + base ** (2 * i)) for i, digit in enumerate(digits))
    assert value % 2 == 0 and base ** (2 * (len(digits) - block_length)) <= value
    return value


def check_injective_example():
    checked = 0
    for count in range(7):
        values = {
            injected_family(choices, first_cut, second_cut)
            for first_cut in range(count + 1)
            for second_cut in range(first_cut, count + 1)
            for choices in product((0, 1), repeat=count)
        }
        expected = comb(count + 2, 2) * 2**count
        assert len(values) == expected
        checked += expected
    return checked


if __name__ == "__main__":
    check_optima()
    print(f"Exact rational hit-set covers: {check_sorted_covering()}")
    print(f"Distinct even values checked in fully injective layers: {check_injective_example()}")
