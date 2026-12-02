"""Verify two finite digit-class obstructions in the short Chen paper."""

from itertools import product
from math import isqrt


def digit_residues(limit, modulus):
    residues = bytearray(limit + 1)
    fibonacci, successor = 1, 2
    while fibonacci <= limit:
        for value in range(fibonacci, min(successor, limit + 1)):
            residues[value] = (1 + residues[value - fibonacci]) % modulus
        fibonacci, successor = successor, fibonacci + successor
    return residues


def missing_integer_pairs(target, modulus, residues):
    seen = set()
    for value in range(target // 2 + 1):
        left = residues[value]
        right = residues[target - value]
        seen.add((left, right))
        seen.add((right, left))
    return sorted(set(product(range(modulus), repeat=2)) - seen)


def missing_prime_almost_prime_pairs(target, modulus, residues):
    is_prime = bytearray(b"\1") * (target + 1)
    is_prime[:2] = b"\0\0"
    for prime in range(2, isqrt(target) + 1):
        if is_prime[prime]:
            start = prime * prime
            is_prime[start::prime] = bytes((target - start) // prime + 1)
    factor_count = bytearray(target + 1)
    for prime in range(2, target + 1):
        if is_prime[prime]:
            power = prime
            while power <= target:
                for multiple in range(power, target + 1, power):
                    factor_count[multiple] += 1
                power *= prime
    seen = {
        (residues[prime], residues[target - prime])
        for prime in range(2, target - 1)
        if is_prime[prime] and factor_count[target - prime] <= 2
    }
    return sorted(set(product(range(modulus), repeat=2)) - seen)


def main():
    first = digit_residues(121392, 5)
    empty_chen = missing_prime_almost_prime_pairs(121392, 5, first)
    assert empty_chen == missing_integer_pairs(121392, 5, first) == [(0, 1), (1, 0)]
    print(f"N=121392, m=5, missing Chen and integer pairs {empty_chen}")
    second = digit_residues(9227464, 6)
    empty_integer = missing_integer_pairs(9227464, 6, second)
    assert empty_integer == [(1, 3), (2, 2), (3, 1)]
    print(f"N=9227464, m=6, missing integer pairs {empty_integer}")


if __name__ == "__main__":
    main()
