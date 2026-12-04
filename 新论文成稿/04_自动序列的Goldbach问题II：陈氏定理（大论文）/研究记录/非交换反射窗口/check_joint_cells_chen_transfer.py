"""Exact replay of the cell, CRT, and product-cut identities in the joint transfer."""

from bisect import bisect_right
from itertools import combinations_with_replacement
from math import gcd, isqrt, lcm
from random import Random


def reflected_intersections(target, first_points, second_points):
    reflected = [target + 1 - b for b in reversed(second_points)]
    first = second = 0
    while first + 1 < len(first_points) and second + 1 < len(reflected):
        a, a_end = first_points[first : first + 2]
        b, b_end = reflected[second : second + 2]
        left, right = max(a, b), min(a_end, b_end)
        if left < right:
            yield left, right, first, len(second_points) - 2 - second
        if a_end <= b_end:
            first += 1
        if b_end <= a_end:
            second += 1


def class_size(left, right, residue, modulus):
    return (right - 1 - residue) // modulus - (left - 1 - residue) // modulus


def check_joint_mass(rng, target, first_mod, second_mod):
    ncuts = min(target - 2, rng.randrange(1, 12))
    first_points = [1, *sorted(rng.sample(range(2, target), ncuts)), target]
    second_points = [1, *sorted(rng.sample(range(2, target), ncuts)), target]
    first = [[rng.randrange(4) for _ in range(first_mod)] for _ in range(ncuts + 1)]
    second = [[rng.randrange(4) for _ in range(second_mod)] for _ in range(ncuts + 1)]
    modulus = lcm(first_mod, second_mod)
    classes = [a for a in range(modulus) if gcd(a * (target - a), modulus) == 1]

    seen = []
    partition_mass = 0
    for left, right, a, b in reflected_intersections(target, first_points, second_points):
        seen.extend(range(left, right))
        for residue in classes:
            value = first[a][residue % first_mod] * second[b][(target - residue) % second_mod]
            partition_mass += value * class_size(left, right, residue, modulus)

    assert seen == list(range(1, target))
    integer_mass = 0
    for p in range(1, target):
        m = target - p
        if gcd(p * m, modulus) != 1:
            continue
        left_cell = bisect_right(first_points, p) - 1
        right_cell = bisect_right(second_points, m) - 1
        integer_mass += first[left_cell][p % first_mod] * second[right_cell][m % second_mod]
    assert partition_mass == integer_mass
    return len(seen)


def sieve_primes(limit):
    prime = [True] * limit
    prime[0] = prime[1] = False
    for value in range(2, isqrt(limit - 1) + 1):
        if prime[value]:
            for multiple in range(value * value, limit, value):
                prime[multiple] = False
    return [p for p in range(limit) if prime[p]]


def check_switches():
    target = 1600
    z, y = 3, 7
    primes = [p for p in sieve_primes(target // (z * y) + 1) if p >= z]
    ordered_products = {0: set(), 1: set()}
    grouped_products = {0: set(), 1: set()}
    diagonal_products = {0: set(), 1: set()}
    for p, q, r in combinations_with_replacement(primes, 3):
        product = p * q * r
        if q >= y and product < target:
            ordered_products[int(p >= y)].add(product)
    for p, q in combinations_with_replacement(primes, 2):
        if q < y:
            continue
        cutoff = 3 * (q // 3 + 1)
        for r in primes:
            if p * q * r >= target:
                break
            if r >= cutoff:
                grouped_products[int(p >= y)].add(p * q * r)
            elif q <= r < cutoff:
                diagonal_products[int(p >= y)].add(p * q * r)
    for j, products in ordered_products.items():
        assert grouped_products[j].isdisjoint(diagonal_products[j])
        assert grouped_products[j] | diagonal_products[j] == products
        for low, high in ((1, 2), (200, 666), (599, 1200), (1598, 1600)):
            for a in range(12):
                if gcd(a * (target - a), 12) != 1:
                    continue
                for d in (1, 7, 11, 13):
                    if gcd(d, target * 12) != 1:
                        continue
                    c = next(
                        m for m in range(12 * d)
                        if m % 12 == (target - a) % 12 and m % d == target % d
                    )
                    assert gcd(c, 12 * d) == 1
                    physical = [m for m in products if low <= target - m < high
                                and (target - m) % 12 == a and (target - m) % d == 0]
                    switched = [m for m in products if target - high + 1 <= m < target - low + 1
                                and m % (12 * d) == c]
                    assert physical == switched
    return len(ordered_products[0]), len(ordered_products[1])


def main():
    rng = Random(20261203)
    targets = range(4, 310, 2)
    moduli = ((4, 6), (1, 2), (8, 27), (9, 25), (5, 5))
    checked = sum(check_joint_mass(rng, n, a, b) for n in targets for a, b in moduli)
    first, second = check_switches()
    print(f"{len(targets) * len(moduli)} partitions and {checked} integer splittings")
    print(f"Exact reflected cut, CRT, and ordered-product checks for {first} + {second} switch products.")


if __name__ == "__main__":
    main()
