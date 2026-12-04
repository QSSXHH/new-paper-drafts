"""Exact checks of the progression projection and the two switches."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, lcm
from random import Random


def prime_list(limit):
    composite = bytearray(limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if not composite[p]:
            for n in range(p * p, limit + 1, p):
                composite[n] = 1
    return [p for p in range(2, limit + 1) if not composite[p]]


def squarefree_mu(n, primes):
    sign = 1
    for p in primes:
        if p * p > n:
            break
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            sign = -sign
    return -sign if n > 1 else sign


def actual_switches(limit, primes, z, y):
    switches = [Counter(), Counter()]
    for i, first in enumerate(primes):
        if first < z or first**3 >= limit:
            continue
        index = int(first >= y)
        for j, middle in enumerate(primes[i:], start=i):
            if middle < y:
                continue
            smallest_pair = first * middle
            if smallest_pair * middle >= limit:
                break
            assert smallest_pair**3 < limit**2
            for last in primes[j:]:
                product = smallest_pair * last
                if product >= limit:
                    break
                switches[index][product] += 1
    assert all(set(region.values()) == {1} for region in switches)
    assert switches[0].keys().isdisjoint(switches[1])
    return [set(region) for region in switches]


def check_projection(values, m, d, a, cutoff, divisors, phi, mu):
    retained = [n for n in values if gcd(n, m * d) == 1]
    local = Counter()
    for n in retained:
        for e in divisors[d]:
            if n % (m * e) == a % (m * e):
                local[e] += 1
    primitive_parts = {}
    for r in divisors[d]:
        primitive_parts[r] = Fraction(sum(
            mu[r // e] * (
                phi[m] * phi[e] * local[e] - len(retained)
            )
            for e in divisors[r]
        ), phi[m] * phi[d])
    actual = Fraction(local[d]) - Fraction(len(retained), phi[m * d])
    assert actual == sum(primitive_parts.values())

    # Independent evaluation as a kernel on residue classes modulo d.
    cutoff_kernel = [
        sum(mu[r // e] * phi[e] for r in divisors[d] if r <= cutoff
            for e in divisors[r] if delta % e == 0)
        for delta in range(d)
    ]
    low = Fraction(
        phi[m] * sum(cutoff_kernel[(n - a) % d] for n in retained
                     if (n - a) % m == 0) - len(retained),
        phi[m] * phi[d],
    )
    assert low == sum(piece for r, piece in primitive_parts.items() if r <= cutoff)


def check_piece_budget():
    checked = 0
    for base, length in ((2, 12), (3, 9), (4, 8), (6, 6)):
        for middle in product(range(base), repeat=length):
            target = (0, *middle, base - 1)
            internal = sum(0 < digit < base - 1 for digit in middle)
            switches = sum(
                {left, right} == {0, base - 1}
                for left, right in zip(target, target[1:])
            )
            labels = [digit if digit in (0, base - 1) else None for digit in middle]
            pieces = 2 + sum(left != right for left, right in zip(labels, labels[1:]))
            count = internal + switches
            assert internal + pieces <= 3 * count + 2
            assert internal + 4 * pieces <= 13 * count + 8
            checked += 1
    return checked


def main():
    limit = 1970
    primes = prime_list(limit)
    switches = actual_switches(limit, primes, 5, 11)
    rng = Random(163)
    max_modulus = 108 * 95
    phi = list(range(max_modulus + 1))
    for p in prime_list(max_modulus):
        for n in range(p, max_modulus + 1, p):
            phi[n] -= phi[n] // p
    divisors = {n: [e for e in range(1, n + 1) if n % e == 0] for n in range(1, 96)}
    mu = {n: squarefree_mu(n, primes) for n in divisors}
    trials = 0
    for m in (8, 18, 25, 32, 54, 64, 81, 108):
        for d in divisors:
            if gcd(m, d) != 1:
                continue
            for region in switches:
                for _ in range(6):
                    x, y = sorted((rng.randrange(1, limit), rng.randrange(2, limit)))
                    a = rng.randrange(m * d)
                    while gcd(a, m * d) != 1:
                        a = rng.randrange(m * d)
                    if phi[m] * phi[d] != phi[m * d]:
                        raise AssertionError("CRT normalization")
                    check_projection(sorted(n for n in region if x <= n < y),
                                     m, d, a, rng.randrange(1, 10),
                                     divisors, phi, mu)
                    trials += 1
    for u in range(1, 90):
        for v in range(1, 90):
            g = gcd(u, v)
            assert lcm(u, v)**2 * u * v == g**4 * (u // g)**3 * (v // g)**3
    alpha = Fraction(1, 1000)
    log_level_a, log_level_b = Fraction(99, 200), Fraction(49, 100)
    high_bounds = (1 - Fraction(1, 100), 1 - Fraction(1, 21), log_level_b + Fraction(1, 2))
    assert max(high_bounds) < 1 - alpha
    assert log_level_a + alpha < Fraction(1, 2)
    assert alpha + Fraction(1, 100) < Fraction(1, 6)
    assert Fraction(1, 100) < Fraction(2, 21)
    print(f"{trials:,} exact primitive projection checks for two actual switched sets")
    print(f"{len(switches[0])} and {len(switches[1])} distinct triple products")
    print("7,921 lcm parameter pairs and the exact sieve exponents verified")
    print(f"{check_piece_budget():,} arbitrary central words satisfy the piece budget")


if __name__ == "__main__":
    main()
