"""Exact replay of the residue design, reserve spacing, and fixed-system parity."""

from fractions import Fraction
from math import gcd


def distance_numerator(value, modulus):
    r = value % modulus
    return min(r, modulus - r)


def greedy_residues(g):
    hits = [tuple(u - 1 for u in range(1, g)
                  if 8 * distance_numerator(u * r, g) >= g)
            for r in range(1, g)]
    for i in range(g - 1):
        assert 2 * sum(i in row for row in hits) >= g - 1

    length = 1
    while g * 81**length >= 128**length:
        length += 1
    m = 4 * length
    weights = [1] * (g - 1)
    counts = [0] * (g - 1)
    residues = []
    for _ in range(m):
        chosen = max(range(g - 1),
                     key=lambda i: sum(weights[j] for j in hits[i]))
        hit_weight = sum(weights[j] for j in hits[chosen])
        assert 2 * hit_weight >= sum(weights)
        next_weights = [2 * value for value in weights]
        for j in hits[chosen]:
            next_weights[j] = weights[j]
            counts[j] += 1
        assert 2 * sum(next_weights) <= 3 * sum(weights)
        weights = next_weights
        residues.append(chosen + 1)
    assert 4 * min(counts) > m
    assert g * 81**(length - 1) >= 128**(length - 1)
    return tuple(residues), min(counts)


def check_mark_design():
    designs = (2, 3, 8, 12, 16, 32, 64, 90, 128, 256, 512)
    total_characters = 0
    for g in designs:
        residues, minimum = greedy_residues(g)
        m = len(residues)
        total_characters += g - 1
        assert all(0 < r < g for r in residues)
        for u in range(1, g):
            exact_energy = sum(distance_numerator(u * r, g)**2 for r in residues)
            assert 64 * exact_energy >= minimum * g**2
        print(f"g={g}: {m} deterministic marks, least hit count {minimum}")
    print(f"all nonzero characters verified in {len(designs)} designs: {total_characters}")


def check_dyadic_and_unit_bounds():
    dyadic_characters = 0
    for k in range(1, 13):
        g = 1 << k
        for u in range(1, g):
            valuation = (u & -u).bit_length() - 1
            assert distance_numerator(u << (k - 1 - valuation), g) == g // 2
            dyadic_characters += 1
    unit_cases = 0
    for g in (6, 8, 9, 10, 12, 15, 16, 20, 21):
        units = [r for r in range(1, g) if gcd(r, g) == 1]
        for offset in range(len(units)):
            factors = (1, units[offset], units[(offset + 1) % len(units)], g - 1)
            m = len(factors)
            cap = m * (g // 2)**2
            lhs = [
                sum(distance_numerator(u * a, g)**2 for a in factors)
                for u in range(1, g)
            ]
            rhs = [m * distance_numerator(u, g)**2 for u in range(1, g)]
            weight = lambda e: (g - 1)**e * g**(cap - e)
            assert sum(map(weight, lhs)) <= sum(map(weight, rhs))
            unit_cases += 1
    print(f"dyadic character witnesses: {dyadic_characters}")
    print(f"unit-permutation Holder tests over composite moduli: {unit_cases}")


def check_reserve_lags():
    tested = 0
    for count in (8, 9, 16, 31, 80):
        for denominator in range(2, 66):
            for numerator in range(1, denominator // 2 + 1):
                y = Fraction(numerator, denominator)
                if count * y <= Fraction(1, 8):
                    lag = count // 2
                else:
                    need = Fraction(1, 8) / y
                    ceiling = (need.numerator + need.denominator - 1) // need.denominator
                    lag = min(count // 2, ceiling)
                lag_distance = Fraction(distance_numerator(
                    lag * y.numerator, y.denominator), y.denominator)
                assert lag_distance >= Fraction(1, 64) * min(count * y, 1)
                adequate = sum(
                    2 * distance_numerator(k * y.numerator, y.denominator)
                    >= lag_distance * y.denominator
                    for k in range(4 * count, 5 * count)
                )
                assert 2 * adequate >= count - lag
                tested += 1
    print(f"consecutive quotient lag certificates: {tested}")


def check_two_epoch_parity():
    stages = ((2048, 4), (131072, 8))
    last = 0
    q_before, q = 0, 1
    checks = 0
    for D, g in stages:
        lock = D // 48
        assert last < lock
        residues, _ = greedy_residues(g)
        first = ((D // 3) | 1)
        marked = {first + 14 * i: r for i, r in enumerate(residues)}
        assert all(i % 2 and lock < i < D - 10 for i in marked)
        for i in range(last, D):
            cap = 2 * (i + 2) if i < lock else g * ((i + 2) // g)
            cap += marked.get(i, 0)
            if i >= D - 8:
                cap += 2
            assert cap > 0
            assert q == (1 - i % 2)
            assert (q - q_before) % 2 == 1
            q_before, q = q, (cap * q + q_before) % 2
            checks += 1
        last = D
    print(f"fixed-system denominator parity across separated epochs: {checks} caps")


if __name__ == "__main__":
    check_mark_design()
    check_dyadic_and_unit_bounds()
    check_reserve_lags()
    check_two_epoch_parity()
    print("PASS exact growth and residue geometry checks")
