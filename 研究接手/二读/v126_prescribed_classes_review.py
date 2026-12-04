"""Exact checks of the slow-mode residue prefix, moments and triple overlap."""

from collections import Counter
from fractions import Fraction
from math import gcd, prod


P, Q1, Q2 = 4, 24, 12
EXTENSION = (Q1 * Q2, -(Q1 + Q2), 1)
SEED_BITS = 5
WORD_BASELINE = 200


def weight(i):
    return P**i + 2 * Q1**i + 4 * Q2**i


def base_digits(n, base):
    while n:
        n, digit = divmod(n, base)
        yield digit


def prefix_values(length):
    """Evaluate the positive digits and the isolated-mode formula separately."""
    if length == 0:
        return [0]
    bits = 2 * length
    seed_count = 1 << min(bits, SEED_BITS)
    tail_count = (1 << bits) // seed_count
    baseline_value = WORD_BASELINE * sum(weight(i) for i in range(length))
    assert prod(P - q for q in (Q1, Q2)) == 160
    values = []
    for seed in range(seed_count):
        for tail in range(tail_count):
            digits = [WORD_BASELINE] * length
            digits[0] += seed
            for j, v in enumerate(base_digits(tail, P)):
                for i, a in enumerate(EXTENSION):
                    digits[j + i] += v * a
            assert min(digits) > 0
            value = sum(d * weight(i) for i, d in enumerate(digits))
            assert value == baseline_value + 7 * seed + 160 * tail
            values.append(value)
    return values


def even_moment(values, half_order):
    sums = Counter({0: 1})
    for _ in range(half_order):
        updated = Counter()
        for i, c in sums.items():
            for j in values:
                updated[i + j] += c
        sums = updated
    return Fraction(sum(c * c for c in sums.values()), len(values)**(2 * half_order))


def ratio_checks(length, prefixes, half_order):
    modulus = P**length
    tail = [0, weight(length), weight(length + 1),
            weight(length) + weight(length + 1)]
    assert len(set(tail)) == 4 and all(v % modulus == 0 for v in tail)
    tail_moment = even_moment(tail, half_order)
    checks = 0
    for h in range(1 + 2 * length):
        d = 1 << h
        classes = [[] for _ in range(d)]
        for value in prefixes:
            classes[value % d].append(value)
        for fiber in classes:
            assert len(fiber) == modulus // d
            combined = [p + t for p in fiber for t in tail]
            assert len(set(combined)) == len(combined)
            assert even_moment(combined, half_order) <= Fraction(d, modulus) * tail_moment
            checks += 1
    return checks


def partitions(indices):
    if not indices:
        yield ()
        return
    lead, *rest = indices
    for part in partitions(rest):
        yield ((lead,), *part)
        for j, block in enumerate(part):
            yield (*part[:j], (lead, *block), *part[j + 1:])


def partition_mass(partition, data):
    return prod(Fraction(gcd(*(data[i][0] for i in block)),
                         max(data[i][1] for i in block))
                for block in partition)


def verify_triple_group():
    p, q1, q2 = 32, 192, 320
    bands = ((p, 35, 45), (q1, 45, 50), (q2, 50, 52), (p, 52, 100))
    data = [(b**lo, b**hi) for b, lo, hi in bands]
    scores = [(partition_mass(pi, data), pi) for pi in partitions(range(4))]
    best = max(score for score, _ in scores)
    optima = [pi for score, pi in scores if score == best]
    assert len(optima) == 1
    assert {frozenset(block) for block in optima[0]} == {frozenset({0}), frozenset({1, 2, 3})}
    assert best == Fraction(1, p**58)
    best_pair = max(score for score, pi in scores if max(map(len, pi)) <= 2)
    assert best_pair < best
    print("Four-band triple overlap: 15 partitions, unique optimum 32^(-58)")


def main():
    total_prefixes = 0
    total_moments = 0
    for ell in range(8):
        modulus = P**ell
        values = prefix_values(ell)
        assert len(values) == modulus
        assert {value % modulus for value in values} == set(range(modulus))
        assert max(values) - min(values) <= 7 * modulus
        total_prefixes += len(values)
        if ell <= 3:
            total_moments += ratio_checks(ell, values, 2)
        if ell <= 2:
            total_moments += ratio_checks(ell, values, 3)
    print(f"Prefix representatives: {total_prefixes}; conditional exact moments: {total_moments}")
    verify_triple_group()


if __name__ == "__main__":
    main()
