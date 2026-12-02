"""Exact finite checks for the complementary Rosser factorization."""

from itertools import combinations
from math import prod


def subsets(primes):
    for length in range(len(primes) + 1):
        yield from combinations(primes, length)


def tail_test(primes, parity):
    tests = (prod(primes[:i]) * prime**3
             for i, prime in enumerate(primes) if (i + parity) % 2 == 0)
    return max(tests, default=1)


def check_suffixes():
    examples = odd_examples = dense_examples = 0
    small = (13, 11, 7, 5, 3, 2)
    for q in (17, 19, 23, 29, 31):
        for primes in subsets(small):
            k = q * prod(primes)
            for level in (10_000, 50_000, 100_000, 1_000_000):
                if k >= level or q * tail_test(primes, 0) >= level:
                    continue
                factors = sorted(prod(part) for part in subsets(primes))
                for a, b in zip(factors, factors[1:]):
                    assert b * k <= a * level
                dense_examples += 1
                for inner in (1, 2, 3, 5, 11, 31, 73, 191, 419, 997):
                    v = k * inner
                    if not q**2 < v < k**2 or v > level**2:
                        continue
                    assert any(b**2 * v * level >= k**3 and b**2 * v <= k * level
                               for b in factors)
                    suffix = 1
                    for i in reversed(range(len(primes))):
                        next_suffix = suffix * primes[i]
                        if next_suffix**2 * v >= k**2:
                            break
                        suffix = next_suffix
                    assert next_suffix**2 * v >= k**2 > suffix**2 * v
                    assert k * primes[i] < suffix * level

                    b = suffix if suffix**3 * v * level >= k**3 else next_suffix
                    shorter = min(k // b, b * inner)
                    assert shorter**3 * level >= v**2
                    examples += 1
                    if i % 2 == 0:
                        assert k * primes[i]**2 < suffix * level
                        b = suffix if suffix**5 * v**2 * level >= k**5 else next_suffix
                        assert min(k // b, b * inner)**5 * level >= v**3
                        odd_examples += 1
    return examples, odd_examples, dense_examples


if __name__ == "__main__":
    general, odd, dense = check_suffixes()
    print(f"Ordinary suffix comparisons: {general}.")
    print(f"Odd-position cubic refinements: {odd}.")
    print(f"Exact dense divisor families: {dense}.")
