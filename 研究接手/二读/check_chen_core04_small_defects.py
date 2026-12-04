"""Exact replay of the cut coordinates and end-strip counts in Proposition 4.3."""

from fractions import Fraction
from random import Random

from check_sparse_cap_integer_resonance import continuants, legal_digits


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def functional(left, right, value_left, value_right):
    q0, p0 = left
    q1, p1 = right
    determinant = q0 * p1 - q1 * p0
    assert abs(determinant) == 1
    return (
        determinant * (p1 * value_left - p0 * value_right),
        determinant * (q0 * value_right - q1 * value_left),
    )


def check_cuts():
    random = Random(241203)
    coordinate_checks = 0
    phase_checks = 0
    for _ in range(160):
        depth = random.randrange(4, 25)
        modulus = random.choice((2, 6, 127, 65537))
        caps = [random.choice((1, 2, 3, 5, 10**21 + 9)) for _ in range(depth)]
        q, p = continuants(caps)
        vectors = [(0, 1), *zip(q, p)]
        weights = [random.randrange(modulus), random.randrange(modulus)]
        for cap in caps[:-1]:
            defect = random.choice((0, 0, 1, -1, random.randrange(modulus)))
            weights.append((cap * weights[-1] + weights[-2] + defect) % modulus)

        lambdas = [
            functional(left, right, a, b)
            for left, right, a, b in zip(vectors, vectors[1:], weights, weights[1:])
        ]
        cuts = []
        for t in range(1, depth):
            left, right = lambdas[t - 1:t + 1]
            cut = tuple(a - b for a, b in zip(left, right))
            basis = (vectors[t], vectors[t + 1])
            coordinates = tuple(dot(cut, vector) % modulus for vector in basis)
            defect = (weights[t + 1] - caps[t - 1] * weights[t] - weights[t - 1]) % modulus
            assert coordinates == (0, -defect % modulus)
            cuts.append(cut)
            coordinate_checks += 1

        for label in (0, 1, q[-1] - 1, *(random.randrange(q[-1]) for _ in range(12))):
            digits = legal_digits(label, q, caps)
            partial_sum = (0, 0)
            combined = 0
            for t, digit in enumerate(digits, start=1):
                partial_sum = tuple(
                    x + digit * v for x, v in zip(partial_sum, vectors[t])
                )
                if t < depth:
                    combined += dot(cuts[t - 1], partial_sum)
            combined += dot(lambdas[-1], partial_sum)
            assert (combined - dot(weights[1:], digits)) % modulus == 0
            phase_checks += 1
    return coordinate_checks, phase_checks


def check_midpoints():
    cases = 0
    for width in range(1, 161):
        midpoints = [Fraction(2 * i + 1, 2 * width) for i in range(width)]
        first = midpoints[0]
        for epsilon in (first / 2, first, first * 3 / 2, Fraction(1, 13), Fraction(1, 5)):
            near_end = sum(min(point, 1 - point) <= epsilon for point in midpoints)
            assert near_end <= 4 * epsilon * width
            cases += 1
    return cases


if __name__ == "__main__":
    cuts, phases = check_cuts()
    print(f"{cuts} exact local defect coordinates and {phases} telescoping phase checks.")
    print(f"{check_midpoints()} exact midpoint end-strip checks.")
