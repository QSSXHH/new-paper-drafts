"""Finite checks for the reflected mixed-base Type II reduction."""

from collections import Counter, defaultdict
from cmath import exp, pi
from fractions import Fraction
from itertools import product
from math import gcd
from random import Random


def digit_sum(number, base):
    total = 0
    while number:
        number, digit = divmod(number, base)
        total += digit
    return total


def phase(turns):
    return exp(2j * pi * turns)


def cube_witnesses():
    count = 0
    for base in range(2, 21):
        steps = [base**i for i in range(4)]
        origin = base**4 - sum(steps)
        corners = product((0, 1), repeat=4)
        alternating_sum = sum(
            (-1) ** sum(vertex)
            * digit_sum(origin + sum(bit * step for bit, step in zip(vertex, steps)), base)
            for vertex in corners
        )
        assert alternating_sum == -(base - 1)
        count += 1
    return count


def shifted_windows():
    rng = Random(175)
    count = 0
    for base, s, other_s in [(2, 16, 27), (3, 27, 16), (4, 16, 25), (5, 25, 16)]:
        period = s * base**3
        for d in [7, 11]:
            assert gcd(d, base) == 1
            for _ in range(120):
                m, n = rng.randrange(31, 900), rng.randrange(101, 1200)
                q0 = d * rng.randrange(1, 13)
                own = d * s * rng.randrange(1, 19)
                other = d * other_s * rng.randrange(1, 19)
                vertices = [
                    (sum(bits), (m + bits[1] * own + bits[2] * other) * (n + bits[0] * q0))
                    for bits in product((0, 1), repeat=3)
                ]
                target = max(value for _, value in vertices) + 118
                word = 1
                while word <= target:
                    word *= base
                reflection_offset = word - 1 - target
                positive = sum((-1) ** (3 - j) * digit_sum(target - x, base) for j, x in vertices)
                reflected = -sum(
                    (-1) ** (3 - j) * digit_sum(x + reflection_offset, base)
                    for j, x in vertices
                )
                assert positive == reflected

                def window_difference(n_value, offset):
                    ell = own * n_value // s
                    first = (m * n_value + offset) // s
                    shifted = ((m + other) * n_value + offset) // s
                    quotient = period // s
                    return (
                        digit_sum((shifted + ell) % quotient, base)
                        - digit_sum(shifted % quotient, base)
                        - digit_sum((first + ell) % quotient, base)
                        + digit_sum(first % quotient, base)
                    )

                for offset in [0, reflection_offset]:
                    direct = sum(
                        (-1) ** (3 - j) * digit_sum((x + offset) % period, base)
                        for j, x in vertices
                    )
                    assert direct == window_difference(n + q0, offset) - window_difference(n, offset)
                    count += 1
    return count


def conditional_grids():
    count = 0
    for periods in [(128, 8, 27), (243, 9, 16), (256, 16, 25), (625, 25, 16)]:
        period, low, other_low = periods
        quotient = period // low
        for d, ri, rj in product([7, 11], range(1, 12), range(1, 12)):
            ell_to_grid = defaultdict(Counter)
            for h in range(period):
                n = 2 + d * h
                ell_to_grid[(d * ri * n) % quotient][(d * other_low * rj * n) % period] += 1
            gi = gcd(ri, quotient)
            assert sorted(ell_to_grid) == list(range(0, quotient, gi))
            assert all(sum(counts.values()) == low * gi for counts in ell_to_grid.values())
            for grid in ell_to_grid.values():
                expected = low * gi // gcd(rj, low * gi)
                assert len(grid) == expected
                assert len(set(grid.values())) == 1
                step = period // expected
                assert len({point % step for point in grid}) == 1
                count += 1
    return count


def cube_density(base, low, quotient, ell, ell_star, t, t_star):
    def difference(u, shift):
        index = u // low
        digits = digit_sum((index + shift) % quotient, base) - digit_sum(index % quotient, base)
        return phase(Fraction(2, 9) * digits)

    def evaluate(v, w):
        return (
            difference(v + t, ell).conjugate()
            * difference(v, ell)
            * difference(w + t + t_star, ell + ell_star)
            * difference(w, ell + ell_star).conjugate()
        )

    return evaluate


def projected_value(base, low, quotient, ell, ell_star, t, t_star, y):
    period = low * quotient
    phi = cube_density(base, low, quotient, ell, ell_star, t, t_star)
    direct = sum(phi(v, v + y) for v in range(period)) / period
    spectral = 0j
    for h in range(period):
        coeff = sum(
            phi(v, w) * phase(Fraction(h * (v - w), period))
            for v, w in product(range(period), repeat=2)
        ) / period**2
        spectral += coeff * phase(Fraction(h * y, period))
    assert abs(direct - spectral) < 1e-10
    return abs(direct - spectral)


def joint_projection():
    periods = 16, 27
    left = cube_density(2, 2, 8, 2, 1, 3, 7)
    right = cube_density(3, 3, 9, 4, 2, 6, 10)
    errors = []
    for reflection in [1, -1]:
        samples_left = [left(5 + j, 8 + j) for j in range(periods[0])]
        samples_right = [
            right(11 + reflection * j, 13 + reflection * j) for j in range(periods[1])
        ]
        direct = sum(
            samples_left[j % periods[0]] * samples_right[j % periods[1]]
            for j in range(periods[0] * periods[1])
        ) / (periods[0] * periods[1])
        factored = (
            sum(samples_left) * sum(samples_right) / (periods[0] * periods[1])
        )
        errors.append(abs(direct - factored))
    assert max(errors) < 1e-11
    return max(errors)


def diagonal_check():
    cases = [
        projected_value(base, low, quotient, 2, 1, t, 5, y)
        for base, low, quotient in [(2, 2, 8), (3, 3, 9)]
        for t, y in [(1, 2), (5, 8), (7, 3)]
    ]
    denominator_count = 0
    for h10, h11, h20, h21 in product(range(-3, 4), repeat=4):
        frequency = Fraction(h10 + h11, 16) + Fraction(h20 + h21, 27)
        assert bool(frequency) == bool((h10 + h11) or (h20 + h21))
        if frequency:
            assert abs(frequency) >= Fraction(1, 16 * 27)
        denominator_count += 1
    return len(cases), max(cases), denominator_count


def main():
    print(f"zero-ended cube witnesses: {cube_witnesses()}")
    print(f"truncated windows including reflected orientation: {shifted_windows()}")
    print(f"conditional sparse grids: {conditional_grids()}")
    cases, error, tuples = diagonal_check()
    print(f"common-translation projections: {cases}, maximum difference {error:.2e}")
    print(f"two-base joint projection with both signs: {joint_projection():.2e}")
    print(f"two-base frequency tuples: {tuples}")


if __name__ == "__main__":
    main()
