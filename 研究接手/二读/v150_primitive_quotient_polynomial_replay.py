"""Exact algebra checks for the polynomial filter and the reflection model."""

from fractions import Fraction
from itertools import product
from math import comb, factorial, isqrt
from random import Random


def tm(word):
    return (-1) ** word.bit_count()


def differences(row, order):
    for _ in range(order):
        row = [right - left for left, right in zip(row, row[1:])]
    return row


def solve(matrix, values):
    system = [
        [Fraction(term) for term in row + [value]]
        for row, value in zip(matrix, values)
    ]
    dimension = len(values)
    for column in range(dimension):
        pivot = next(row for row in range(column, dimension) if system[row][column])
        system[pivot], system[column] = system[column], system[pivot]
        divisor = system[column][column]
        system[column] = [term / divisor for term in system[column]]
        for row in range(dimension):
            if row == column:
                continue
            factor = system[row][column]
            system[row] = [
                term - factor * reference
                for term, reference in zip(system[row], system[column])
            ]
    return [row[-1] for row in system]


def project(row, rank):
    grid = range(len(row))
    gram = [
        [sum(j ** (k + l) for j in grid) for l in range(rank)]
        for k in range(rank)
    ]
    moments = [sum(j**k * value for j, value in zip(grid, row)) for k in range(rank)]
    polynomial = solve(gram, moments)
    return [sum(coefficient * j**k for k, coefficient in enumerate(polynomial)) for j in grid]


def project_blocks(row, width, rank):
    result = []
    for start in range(0, len(row), width):
        result.extend(project(row[start : start + width], rank))
    return result


def discrete_checks():
    rng = Random(20261204)
    count = 0
    for width, rank in product((16, 32), range(1, 8)):
        for _ in range(3):
            row = [rng.randrange(-45, 46) for _ in range(width)]
            delta = differences(row, rank)
            first = [differences(row, order)[0] for order in range(rank)]
            for j, value in enumerate(row):
                polynomial = sum(comb(j, order) * term for order, term in enumerate(first))
                remainder = sum(
                    comb(j - 1 - i, rank - 1) * delta[i] for i in range(j - rank + 1)
                )
                assert value == polynomial + remainder
            residual = [value - expected for value, expected in zip(row, project(row, rank))]
            assert all(sum(j**k * value for j, value in enumerate(residual)) == 0 for k in range(rank))
            assert sum(value**2 for value in residual) <= comb(width, rank) ** 2 * sum(
                value**2 for value in delta
            )
            count += 1
    return count


def compositions(total, length):
    if length == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in compositions(total - first, length - 1):
            yield (first, *rest)


def power_integral(lower, upper, exponent):
    return (upper ** (exponent + 1) - lower ** (exponent + 1)) / (exponent + 1)


def translated_derivative_checks():
    count = 0
    shifts = ((Fraction(-1, 4), Fraction(1, 4)), (Fraction(1, 3), Fraction(3, 4)))
    for modulus, rank, surplus, first in product((2, 3, 5), range(1, 5), range(4), (1, 3, 5)):
        degree = rank + surplus
        row = []
        for j in range(first, first + rank + 1):
            row.append(
                sum(
                    weight * power_integral(modulus * j + shift, modulus * (j + 1) + shift, degree)
                    for shift, weight in shifts
                )
            )
        expected = 0
        for shift, weight in shifts:
            lower, upper = modulus * first + shift, modulus * (first + 1) + shift
            for x_order, *w_orders in compositions(surplus, rank + 1):
                divisor = factorial(x_order)
                term = power_integral(lower, upper, x_order)
                for w_order in w_orders:
                    term *= Fraction(modulus ** (w_order + 1), w_order + 1)
                    divisor *= factorial(w_order)
                expected += weight * term * Fraction(factorial(degree), divisor)
        assert differences(row, rank)[0] == expected
        count += 1
    return count


def profiles(modulus, reflection):
    rng = Random(20261204)
    profile = {}
    half = modulus // 2
    for word in range(1, modulus, 2):
        if word in profile:
            continue
        seed = rng.choice((-1, 1))
        opposite = -word % modulus
        orbit = {word, opposite, (word + half) % modulus, (opposite + half) % modulus}
        assert len(orbit) == 4
        profile[word] = seed
        profile[opposite] = reflection * seed
        profile[(word + half) % modulus] = -seed
        profile[(opposite + half) % modulus] = -reflection * seed
    return profile


def progression_checks():
    count = 0
    quotient = 64
    for modulus, reflection in product((32, 64), (-1, 1)):
        profile = profiles(modulus, reflection)
        for lower, upper in ((13, modulus * 31 + 9), (modulus * 17, modulus * quotient)):
            for step in (1, 3, 7, modulus // 2, modulus, 2 * modulus, modulus * 3, modulus + 1, 103):
                for residue in sorted({0, min(1, step - 1), min(3, step - 1), step - 1}):
                    start = lower + (residue - lower) % step
                    direct = sum(
                        profile.get(n % modulus, 0) * tm(n // modulus)
                        for n in range(start, upper, step)
                    )
                    folded = 0
                    for word, sign in profile.items():
                        first = max(0, (lower - word + modulus - 1) // modulus)
                        past = min(quotient, (upper - word + modulus - 1) // modulus)
                        folded += sign * sum(
                            tm(j) for j in range(first, past) if (word + modulus * j) % step == residue
                        )
                    assert direct == folded
                    count += 1
    return count


def model_checks():
    quotient = 64
    intervals = ((8, 3), (16, 4), (32, 5))
    t = [tm(j) for j in range(quotient)]
    assert all(not any(project_blocks(t, width, rank)) for width, rank in intervals)
    checked = 0
    delta = Fraction(1, 3)
    for modulus, reflection, lower in product((32, 64), (-1, 1), (4, 8, 16)):
        profile = profiles(modulus, reflection)
        factor = modulus // 2
        units = tuple(range(1, modulus, 2))
        for n in (quotient - 1, quotient + 5, quotient * 3 // 2 - 1):
            active = [(j, n - j) for j in range(quotient) if 0 <= n - j < quotient]
            cells = []
            for j, k in active:
                left = {a: 1 + delta * profile[a] * t[j] for a in units}
                right = {a: 1 + delta * profile[a] * t[k] for a in units}
                top = sum(left[a] * right[-a % modulus] for a in units)
                bottom = sum(
                    left[a] * right[b]
                    for a, b in product(units, repeat=2)
                    if (a + b) % lower == 0
                )
                entry = factor * top - lower // 2 * bottom
                assert entry == reflection * delta**2 * factor**2 * t[j] * t[k]
                cells.append(entry)
            average = sum(cells) / (n + 1)
            residual_energy = sum((value - average) ** 2 for value in cells)
            residual_energy += (n + 1 - len(cells)) * average**2
            assert residual_energy == sum(value**2 for value in cells) - sum(cells) ** 2 / (n + 1)
            assert (residual_energy == 0) == (n == quotient - 1)
            checked += 1
    return checked


def odd_primes(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit - 1) + 1):
        if sieve[p]:
            start = p * p
            sieve[start:limit:p] = b"\x00" * ((limit - 1 - start) // p + 1)
    return tuple(p for p in range(3, limit, 2) if sieve[p])


def true_prime_checks():
    count = 0
    for modulus, lower in ((64, 8), (128, 16)):
        cells = 8
        primes = odd_primes(modulus * cells)
        present = set(primes)
        rows = [tuple(prime for prime in primes if prime // modulus == j) for j in range(cells)]
        pairs = {
            d: [[sum((p + q) % d == 0 for p, q in product(a, b)) for b in rows] for a in rows]
            for d in (modulus, lower)
        }
        high, low = modulus // 2, lower // 2
        full = [
            [high * pairs[modulus][j][k] - low * pairs[lower][j][k] for k in range(cells)]
            for j in range(cells)
        ]
        first = [list(row) for row in zip(*(project_blocks(col, 4, 2) for col in zip(*full)))]
        remainder = [
            [full[j][k] - first[j][k] for k in range(cells)] for j in range(cells)
        ]
        second = [project_blocks(row, 4, 2) for row in remainder]
        filtered = [
            [remainder[j][k] - second[j][k] for k in range(cells)] for j in range(cells)
        ]
        for n in range(3, 8):
            recovered = sum(
                tm(j) * tm(n - j)
                * (first[j][n - j] + second[j][n - j] + filtered[j][n - j]
                   + low * pairs[lower][j][n - j])
                for j in range(n + 1)
            ) / high
            target = modulus * (n + 1)
            true_parity = sum(tm(p) * tm(target - p) for p in primes if target - p in present)
            assert (-1) ** modulus.bit_length() * recovered == true_parity
            count += 1
    return count


def density_checks():
    for kappa in (Fraction(1, 100), Fraction(1, 25), Fraction(1, 10)):
        scores = []
        for step in range(50, 101):
            sigma = Fraction(step, 100)
            density = min(Fraction(30, 13), 3 / (2 - sigma), 3 / (3 * sigma - 1))
            scores.append((1 - sigma) * ((1 - kappa) * density - 2))
        assert max(scores) == Fraction(6, 65) - Fraction(9, 13) * kappa
    assert Fraction(2, 25) - Fraction(6, 65) + Fraction(9, 13 * 25) > Fraction(2, 300)


if __name__ == "__main__":
    print("Exact discrete projection and Newton checks:", discrete_checks())
    print("Exact translated derivative integrals:", translated_derivative_checks())
    print("Progression decompositions:", progression_checks())
    print("Reflected model and centered energy checks:", model_checks())
    print("True-prime filtered row and carry identities:", true_prime_checks())
    density_checks()
    print("Density maximum and sample first-order power margin passed.")
