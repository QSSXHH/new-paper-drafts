"""Exact identities and exponent checks for the thin Bohr-window proof."""
from fractions import Fraction as F
from itertools import pairwise

def check_box_energy(residues, modulus, coefficients, width):
    points = [F(n, modulus) for n in residues]
    cuts = {F(0), F(1), *points, *((x + width) % 1 for x in points)}
    integral = F(0)
    for a, b in pairwise(sorted(cuts)):
        centre = (a + b) / 2
        mass = sum(c for x, c in zip(points, coefficients) if (centre - x) % 1 < width)
        integral += (b - a) * (mass / width)**2
    pair_sum = F(0)
    for x, a in zip(points, coefficients):
        for y, b in zip(points, coefficients):
            distance = min((x - y) % 1, (y - x) % 1)
            pair_sum += a * b * max(F(0), 1 - distance / width) / width
    assert pair_sum == integral
    assert pair_sum >= sum(coefficients)**2
    return pair_sum

fixtures = [
    ([0, 5, 13, 23, 31], 32, [1, -2, 3, -1, 4], F(1, 8)),
    ([1, 6, 9, 21, 24, 31], 32, [3, 1, -4, 2, -5, 2], F(7, 32)),
    ([2, 12, 18, 22, 44, 52], 53, [-1, 5, 4, -6, 1, -2], F(3, 11)),
]
for fixture in fixtures:
    print("Exact triangular box energy:", check_box_energy(*fixture))

for k in range(2, 9):
    cutoff = F(1, 2*k - 1)
    exponent = F(k, 2*k - 1)
    assert 1 - cutoff * (k - 1) == (1 + cutoff) / 2 == exponent

for beta in (F(1, 8), F(1, 4), F(2, 7), F(33, 100)):
    epsilon = (1 - 2 * beta) / 20
    eta = F(1, 100)
    assert F(2, 3) < 1 - beta
    assert 1 + beta + epsilon < 2 - beta
    assert 1 + (1 - beta - eta) < 2 - beta

for beta in (F(1, 4), F(3, 4), F(99, 100)):
    assert 4 * (1 - beta) / 8 < 1 - beta
print("Square-tail, diagonal, short-shift and upper-sieve margins verified.")
