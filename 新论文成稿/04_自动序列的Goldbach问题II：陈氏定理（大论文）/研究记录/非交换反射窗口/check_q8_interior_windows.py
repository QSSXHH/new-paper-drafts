"""Replay the integer and rational-label parts of the interior-window proof."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import groupby, product
from random import Random


def digits(n, count):
    word = []
    for _ in range(count):
        n, digit = divmod(n, 3)
        word.append(digit)
    assert n == 0
    return word


@lru_cache(maxsize=None)
def twos_sign(n):
    sign = 1
    while n:
        n, d = divmod(n, 3)
        if d == 2:
            sign = -sign
    return sign


def compile_gate(c_word, look):
    """Read all one digits and a short initial piece of each other run."""
    start = 0
    runs = []
    for digit, stream in groupby(c_word):
        rows = tuple(stream)
        length = len(rows)
        if start or digit != 0:
            read = length if digit == 1 else min(length, look)
            runs.append((digit, start, read, length > read))
        start += length
    return runs


def masked_product(word, runs):
    """Return zero for discarded patterns, or the exact addition sign."""
    carry = 0
    sign = 1
    for d, start, read, truncated in runs:
        seen = word[start : start + read]
        if truncated and all(x == 2 - d for x in seen):
            return 0
        for x in seen:
            carry, y = divmod(x + d + carry, 3)
            if (x == 2) != (y == 2):
                sign = -sign
        if truncated:
            assert carry == d // 2
    assert carry == 0
    return sign


def replay_target(k, c, look, samples):
    n_max = 3**k - 1 - c
    c_word = digits(c, k)
    j0 = next(j for j, digit in enumerate(c_word) if digit)
    gates = compile_gate(c_word, look)
    complete_count = Counter()
    compatible = Counter()
    compared = discarded = 0
    for n in samples:
        assert 0 < n < n_max and n % 6 == 1
        sign = twos_sign(n) * twos_sign(n_max - n)
        added = twos_sign(n) * twos_sign(n + c)
        assert sign == (-1) ** (k + 1) * added
        reduced = masked_product(digits(n, k), gates)
        compared += 1
        discarded += reduced == 0
        assert reduced == 0 or reduced == added
        compatible[added] += 1
        complete_count[n // 3 ** (j0 + 1), added] += 1
    return compared, discarded, complete_count, compatible, j0


def replay_gates():
    tested = trimmed = targets = 0
    for k in range(4, 8):
        for c in range(6, 3 ** (k - 1), 6):
            n_max = 3**k - 1 - c
            for look in (1, 2, 3):
                scanned, dropped, populations, _, j0 = replay_target(
                    k, c, look, range(1, n_max, 6)
                )
                full_block = 3 ** (j0 + 1)
                for a in range(n_max // full_block):
                    for sign in (-1, 1):
                        assert populations[a, sign] >= 3**j0 // 6
                tested += scanned
                trimmed += dropped
            targets += 1

    for k, j in ((9, 3), (9, 5), (10, 5), (10, 7)):
        c = 2 * 3**j
        n_max = 3**k - 1 - c
        scanned, dropped, counts, compat, actual_j = replay_target(
            k, c, 4, range(1, n_max, 6)
        )
        assert actual_j == j
        blocks = n_max // 3 ** (j + 1)
        local_third = 3**j / 6
        for a in range(blocks):
            assert abs(counts[a, 1] - local_third) <= 1
            assert abs(counts[a, -1] - 2 * local_third) <= 2
        assert compat[-1] > compat[1]
        tested += scanned
        trimmed += dropped
        targets += 1
    return targets, tested, trimmed


def replay_rational_labels():
    rng = Random(20261203)
    tested = collisions = 0
    for _ in range(56):
        j0 = rng.randrange(4, 24)
        positions = (j0, j0 + 1, j0 + rng.randrange(2, 9))
        periods = [3 ** (j + 1) for j in positions]
        cap = periods[0] // 6
        for choices in product(range(-3, 4), repeat=len(periods)):
            rational = sum(Fraction(a, period) for a, period in zip(choices, periods))
            if rational:
                assert rational.denominator >= cap
                assert periods[-1] % rational.denominator == 0
            elif any(choices):
                collisions += 1
            tested += 1
    assert collisions > 0
    return tested, collisions


if __name__ == "__main__":
    print("targets, reflections tested, discarded patterns:", replay_gates())
    print("rational tuples and nontrivial zero collisions:", replay_rational_labels())
