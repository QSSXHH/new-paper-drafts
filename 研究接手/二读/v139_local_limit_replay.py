# Exact checks for covariance and bulk frequency separation.
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, lcm, sqrt
from random import Random


def digits(n, q, length):
    word = []
    for _ in range(length):
        n, digit = divmod(n, q)
        word.append(digit)
    return word


def new_moments(size):
    return [0, [0] * size, [[0] * size for _ in range(size)]]


def update(target, source, change):
    mass, first, second = source
    target[0] += mass
    for i, gi in enumerate(change):
        target[1][i] += first[i] + mass * gi
        for j, gj in enumerate(change):
            target[2][i][j] += second[i][j] + first[i] * gj + gi * first[j] + mass * gi * gj


def normalize(moments):
    mass, first, second = moments
    mean = tuple(Fraction(x, mass) for x in first)
    covariance = tuple(
        tuple(Fraction(x, mass) - mean[i] * mean[j] for j, x in enumerate(row))
        for i, row in enumerate(second)
    )
    return mean, covariance


def via_carries(q, length, offsets, rules, reflected, memory, start, end):
    size = len(offsets)
    initial = ((0,) * size, ((),) * size)
    states = {initial: new_moments(size)}
    states[initial][0] = 1
    offset_words = [digits(a, q, length) for a in offsets]
    for j in range(length):
        after = defaultdict(lambda: new_moments(size))
        for (carry, recent), moments in states.items():
            for raw in range(q):
                nc, nw, change = [], [], []
                for i in range(size):
                    c, digit = divmod(raw + carry[i] + offset_words[i][j], q)
                    word = recent[i] + (q - 1 - digit if reflected[i] else digit,)
                    nc.append(c)
                    nw.append(word[-memory:] if memory else ())
                    active = start <= j - memory and j < end
                    change.append(rules[i][word] if active else 0)
                update(after[(tuple(nc), tuple(nw))], moments, change)
        states = after
    total = new_moments(size)
    for moments in states.values():
        update(total, moments, (0,) * size)
    assert total[0] == q**length
    return normalize(total)


def via_enumeration(q, length, offsets, rules, reflected, memory, start, end):
    period = q**length
    total = new_moments(len(offsets))
    one = new_moments(len(offsets))
    one[0] = 1
    for n in range(period):
        values = []
        for a, table, reflect in zip(offsets, rules, reflected, strict=True):
            word = digits((n + a) % period, q, length)
            if reflect:
                word = [q - 1 - digit for digit in word]
            values.append(sum(table[tuple(word[j : j + memory + 1])] for j in range(start, end - memory)))
        update(total, one, values)
    return normalize(total)


def alternating_offset(length):
    return sum(1 << bit for bit in range(0, length, 2))


def covariance_checks():
    rng = Random(139)
    cases = 0
    configurations = ((2, 6, 0), (2, 6, 1), (2, 6, 2), (3, 5, 0), (3, 5, 1), (3, 5, 2))
    for q, length, memory in configurations:
        for sample in range(8):
            size = 2 + sample % 2
            offsets = [rng.randrange(q**length) for _ in range(size)]
            words = list(product(range(q), repeat=memory + 1))
            rules = [{word: rng.randrange(-2, 6) for word in words} for _ in offsets]
            reflected = [bool(rng.randrange(2)) for _ in offsets]
            for start, end in ((0, length), (1, length - 1)):
                args = q, length, offsets, rules, reflected, memory, start, end
                assert via_carries(*args) == via_enumeration(*args)
                cases += 1
    print(f"Covariance recursion and exhaustive enumeration agree in {cases} cases.")

    binary = {(0,): 0, (1,): 1}
    for length in (8, 16, 32, 64, 128, 256):
        a = alternating_offset(length)
        mean, cov = via_carries(2, length, [0, a], [binary] * 2, [False] * 2, 0, 0, length)
        diagonal = Fraction(length, 4)
        expected = sum(
            Fraction((-1) ** ((a >> j) & 1), 4)
            * (1 - 2 * Fraction(a % (1 << j), 1 << j))
            for j in range(length)
        )
        assert mean == (Fraction(length, 2),) * 2
        assert cov[0][0] == cov[1][1] == diagonal
        assert cov[0][1] == expected and abs(expected + Fraction(length, 12)) < 1
        print(f"Alternating offset L={length}, exact integer-carrier correlation {float(expected / diagonal):.8f}.")


def grid_checks():
    rng = Random(431)
    cell_count = frequency_count = 0
    for q in (2, 3, 4, 6):
        for a in (2, 3):
            period, grid = q ** (a + 2), q ** (a - 1)
            for _ in range(8):
                masks = [(j, rng.randrange(q), rng.randrange(period)) for j in (a, a + 1)]
                product_mask = [
                    all(((n + offset) // q**j) % q == digit for j, digit, offset in masks)
                    for n in range(period)
                ]
                cuts = sum(product_mask[n] != product_mask[n - 1] for n in range(period))
                assert cuts <= sum(2 * period // q ** (j + 1) for j, _, _ in masks)
                mass = sum(product_mask)
                for r in range(grid):
                    assert abs(sum(product_mask[r::grid]) * grid - mass) <= max(1, cuts) * grid
                    cell_count += 1

    for q in (2, 3, 4, 6, 10, 12):
        for a, b in ((3, 4), (4, 6), (5, 6)):
            denominator = q**b
            grid = q ** (a - 1)
            for _ in range(48):
                high = Fraction(rng.randrange(1, denominator), denominator)
                ap = rng.choice((1, 2, 3, 4, 5, 7, 8, 9))
                lower_period = lcm(grid, ap)
                if lower_period % high.denominator == 0:
                    continue
                total = high + Fraction(rng.randrange(grid), grid) + Fraction(rng.randrange(ap), ap)
                assert lower_period % total.denominator
                frequency_count += 1
    print(f"Exact small-grid word counts: {cell_count}. Denominator survival checks: {frequency_count}.")


def finite_prime_example():
    length = 20
    period = 1 << length
    table = bytearray(b"\x01") * period
    table[:2] = b"\x00\x00"
    for p in range(2, isqrt(period - 1) + 1):
        if table[p]:
            start = p * p
            table[start::p] = b"\x00" * ((period - 1 - start) // p + 1)
    a = alternating_offset(length)
    total = new_moments(2)
    one = new_moments(2)
    one[0] = 1
    for p, prime in enumerate(table):
        if prime:
            update(total, one, (p.bit_count(), ((p + a) % period).bit_count()))
    _, cov = normalize(total)
    corr = float(cov[0][1]) / sqrt(float(cov[0][0] * cov[1][1]))
    assert total[0] == 82025
    print(f"Finite illustration on {total[0]} primes below 2^{length}, correlation {corr:.6f}.")


if __name__ == "__main__":
    covariance_checks()
    grid_checks()
    finite_prime_example()
