"""Exact conditional-fibre, dual, and phase checks for finitely many caps."""

from fractions import Fraction
from math import gcd, prod
from random import Random


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def add_scaled(left, a, right, b):
    return [a * x + b * y for x, y in zip(left, right, strict=True)]


def bezout(a, b):
    if not b:
        return a, 1, 0
    divisor, x, y = bezout(b, a % b)
    return divisor, y, x - (a // b) * y


def kernel_basis(caps):
    size = len(caps)
    columns = [[int(i == j) for i in range(size)] for j in range(size)]
    divisor = caps[0]
    for i, cap in enumerate(caps[1:], 1):
        new_divisor, x, y = bezout(divisor, cap)
        first, column = columns[0], columns[i]
        columns[0] = add_scaled(first, x, column, y)
        columns[i] = add_scaled(first, -cap // new_divisor, column, divisor // new_divisor)
        divisor = new_divisor
    return divisor, columns[0], columns[1:]


def determinant_and_solve(matrix, values):
    size = len(matrix)
    rows = [[Fraction(x) for x in row] + [Fraction(y)] for row, y in zip(matrix, values, strict=True)]
    determinant = Fraction(1)
    for i in range(size):
        row = next(j for j in range(i, size) if rows[j][i])
        if row != i:
            rows[i], rows[row] = rows[row], rows[i]
            determinant = -determinant
        diagonal = rows[i][i]
        determinant *= diagonal
        rows[i] = [x / diagonal for x in rows[i]]
        for j in range(size):
            if i != j:
                multiple = rows[j][i]
                rows[j] = add_scaled(rows[j], 1, rows[i], -multiple)
    return determinant, [row[-1] for row in rows]


def weighted_norm(vector, denominators):
    return sum(x * x / d for x, d in zip(vector, denominators, strict=True))


def validate_fibres():
    rng = Random(84079)
    cases = 0
    completions = 0
    for size in range(2, 8):
        for _ in range(22):
            common = rng.randint(1, 8)
            caps = [common * a for a in rng.sample(range(31, 64), size)]
            variances = [Fraction(rng.randint(15, 110), rng.randint(1, 12)) for _ in caps]
            mean = [Fraction(rng.randint(-20, 20), rng.randint(1, 10)) for _ in caps]
            divisor, complement, basis = kernel_basis(caps)
            assert divisor == gcd(*caps)
            full = [complement, *basis]
            determinant, _ = determinant_and_solve(full, [0] * size)
            assert abs(determinant) == 1
            assert dot(caps, complement) == divisor
            assert all(dot(caps, column) == 0 for column in basis)
            gram = [[sum(Fraction(x * y, var) for x, y, var in zip(u, v, variances, strict=True))
                     for v in basis] for u in basis]
            var_sum = sum(a * a * var for a, var in zip(caps, variances, strict=True))
            determinant, _ = determinant_and_solve(gram, [0] * (size - 1))
            assert determinant == var_sum / (divisor**2 * prod(variances))
            for _ in range(15):
                labels = [rng.randint(-100, 100) for _ in caps]
                delta = dot(caps, labels) - dot(caps, mean)
                centre = [x + v * a * delta / var_sum
                          for x, v, a in zip(mean, variances, caps, strict=True)]
                assert dot(caps, centre) == dot(caps, labels)
                wide = add_scaled(labels, 1, mean, -1)
                narrow = add_scaled(labels, 1, centre, -1)
                assert weighted_norm(wide, variances) == delta**2 / var_sum + weighted_norm(narrow, variances)
                character = [rng.randint(-9, 9) for _ in caps]
                pairings = [dot(character, col) for col in basis]
                _, local_dual = determinant_and_solve(gram, pairings)
                slope = sum(a * v * x for a, v, x in zip(caps, variances, character, strict=True)) / var_sum
                transverse = add_scaled(character, 1, caps, -slope)
                dual_norm = sum(x * x * var for x, var in zip(transverse, variances, strict=True))
                assert dot(pairings, local_dual) == dual_norm
                completions += 1
            cases += 1
    return cases, completions


def base_coordinates(labels, radix):
    result = [sum(labels)]
    for k in labels[1:-1]:
        result.append(radix * result[-1] + k)
    return result


def reconstruct(radix, total, coordinates):
    tail = [next_value - radix * value for value, next_value
            in zip(coordinates[:-1], coordinates[1:], strict=True)]
    tail.append(total - radix * coordinates[-1])
    return [coordinates[0] - sum(tail), *tail]


def validate_radix_phases():
    rng = Random(315318)
    phases_checked = 0
    lifts_checked = 0
    for rank in range(2, 8):
        for radix in (11, 49, 107, 257):
            cap = radix**rank
            alphabet = [cap] + [cap + radix**j for j in reversed(range(rank))]
            _, complement, _ = kernel_basis(alphabet)
            basis = [reconstruct(radix, 0, [int(i == j) for i in range(rank)]) for j in range(rank)]
            for column in basis:
                assert dot(alphabet, column) == 0
            assert abs(determinant_and_solve([complement, *basis], [0] * (rank + 1))[0]) == 1
            length = cap * radix**2
            variances = [Fraction(length, (rank + 1) * a) for a in alphabet]
            means = [v + Fraction(k + 4, 8) for k, v in enumerate(variances)]
            var_sum = sum(a * a * v for a, v in zip(alphabet, variances, strict=True))
            slopes = base_coordinates([a * v / var_sum for a, v in zip(alphabet, variances, strict=True)], radix)
            initial = base_coordinates(means, radix)
            centre = dot(alphabet, means)
            for _ in range(33):
                targets = [Fraction(rng.randrange(4096), 4096) for _ in range(rank)]
                total = round(centre)
                for goal, intercept, slope in zip(targets, initial, slopes, strict=True):
                    offset = (goal - (intercept + slope * (total - centre))) % 1
                    total += round(offset / slope)
                residues = [((value + slope * (total - centre) - goal + Fraction(1, 2)) % 1) - Fraction(1, 2)
                            for value, slope, goal in zip(initial, slopes, targets, strict=True)]
                assert max(map(abs, residues)) < Fraction(3, radix)
                assert abs(Fraction(total) - centre) < 3 * cap
                integers = [rng.randint(-45, 99) for _ in range(rank)]
                labels = reconstruct(radix, total, integers)
                assert base_coordinates(labels, radix) == integers
                assert dot(alphabet, labels) == total
                phases_checked += 1
                lifts_checked += 1
    return phases_checked, lifts_checked


if __name__ == "__main__":
    bases, completions = validate_fibres()
    phases, lifts = validate_radix_phases()
    print(f"{bases} exact unimodular decompositions, {completions} fibre and dual Gaussian identities")
    print(f"{phases} phase targets in ranks 2 through 7, {lifts} exact radix fibre lifts")
