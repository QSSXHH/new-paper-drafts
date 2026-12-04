"""Exact diagonal colours, angular sheets, and rational-completion tests."""

from fractions import Fraction
from itertools import product
from math import gcd


def continuants(caps):
    numerators, denominators = [0], [1]
    previous_numerator, previous_denominator = 1, 0
    for cap in caps:
        previous_numerator, numerator = numerators[-1], cap * numerators[-1] + previous_numerator
        previous_denominator, denominator = denominators[-1], cap * denominators[-1] + previous_denominator
        numerators.append(numerator)
        denominators.append(denominator)
    return numerators, denominators


def digits(n, depth, caps, q):
    word = [0] * depth
    for i in reversed(range(depth)):
        word[i], n = divmod(n, q[i])
    assert n == 0
    assert word[0] < caps[0]
    assert all(word[i] <= caps[i] and (word[i] < caps[i] or word[i - 1] == 0)
               for i in range(1, depth))
    return word


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def carry_state(q, p, depth, left, right, complement):
    j = min(depth, len(left))
    low_q = dot(left[:j], q) + dot(right[:j], q)
    low_p = dot(left[:j], p) + dot(right[:j], p)
    difference = q[len(left)] - sum(a * b for a, b in zip(complement[j:], q[j:]))
    difference_p = p[len(left)] - sum(a * b for a, b in zip(complement[j:], p[j:]))
    m = low_q + 1 + dot(complement[:j], q)
    p_m = difference_p - (dot(left, p) + dot(right, p) - low_p)
    det = q[j] * p[j - 1] - q[j - 1] * p[j]
    assert abs(det) == 1
    A = (p[j - 1] * m - q[j - 1] * p_m) // det
    B = (q[j] * p_m - p[j] * m) // det
    assert A * q[j] + B * q[j - 1] == m
    assert difference - m == dot(left, q) + dot(right, q) - low_q
    return A, B


def check_physical_words():
    words_tested = 0
    twists_tested = 0
    locks = 0
    for g, initial in ((2, 4), (3, 6), (4, 8), (2, 3), (4, 3), (6, 4)):
        caps = [initial] + [g * (i + 2) for i in range(1, 16)]
        p, q = continuants(caps)
        lower, upper = sorted((Fraction(p[-2], q[-2]), Fraction(p[-1], q[-1])))
        D, j = 4, 2
        det = q[j] * p[j - 1] - q[j - 1] * p[j]
        l1 = (p[j - 1] - p[j]) // det
        l2 = (q[j] - q[j - 1]) // det
        delta = gcd(l2, g)
        assert gcd(l1, delta) == 1
        assert delta == gcd(q[j] - q[j - 1], g)
        assert all((l1 * q[i] + l2 * p[i]) % g == 1 for i in range(j, D))
        for raw_target in (q[D - 1] + 3, (q[D] + q[D - 1]) // 2, q[D] - 2):
            N = raw_target - raw_target % 2
            complement = digits(q[D] - 1 - N, D, caps, q)
            anchors = {}
            gap = max(1, N // 500)
            for n in sorted(set(range(0, N + 1, gap)) | {N, 1, N - 1}):
                left = digits(n, D, caps, q)
                right = digits(N - n, D, caps, q)
                F = dot(left, p)
                for value, value_word in ((n, left), (N - n, right)):
                    start, end = (value + 1) * lower, (value + 1) * upper
                    assert start.numerator // start.denominator == dot(value_word, p)
                    assert end.numerator // end.denominator == dot(value_word, p)
                A, B = carry_state(q, p, j, left, right, complement)
                assert carry_state(q, p, D, left, right, complement) == (1, 0)
                C = sum(left[:j]) + sum(right[:j]) - sum(complement[j:])
                chi = (C + 1 - A - B) % g
                kappa = sum(left[i] * (1 - l1 * q[i] - l2 * p[i]) for i in range(j)) % g
                arm = (dot(left[:j], q), dot(right[:j], q))
                assert anchors.setdefault(arm, (chi, kappa)) == (chi, kappa)
                S1, S2 = sum(left), sum(right)
                assert (S1 + S2) % g == chi
                assert (S1 - kappa - l1 * n - l2 * F) % g == 0
                x = (n + 1) * lower % 1
                w = (n + 1) * lower / g % 1
                sheet = F % g
                assert w == (sheet + x) / g
                for r1, r2 in product(range(g), repeat=2):
                    twist = r1 * S1 + r2 * S2
                    factors = r2 * chi + (r1 - r2) * (kappa + l2 * sheet + l1 * n)
                    assert (twist - factors) % g == 0
                    twists_tested += 1
                words_tested += 1
            locks += len(anchors)
    return words_tested, locks, twists_tested


def check_averaging():
    tested = 0
    for g in range(2, 18):
        for l1, l2 in product(range(g), repeat=2):
            if gcd(l1, l2, g) != 1:
                continue
            delta = gcd(l2, g)
            for z1, n in product(range(g), repeat=2):
                kappa = (l1 + 2 * l2) % g
                solutions = sum((l1 * n + kappa + l2 * s - z1) % g == 0 for s in range(g))
                rstar = ((z1 - kappa) * pow(l1, -1, delta)) % delta if delta > 1 else 0
                assert solutions == delta * int(n % delta == rstar)
                tested += 1
            for difference in range(g):
                # Counts of whole root-of-unity orbits in the sheet sum.
                order = g // gcd(difference * l2, g)
                exponent_counts = [0] * order
                for s in range(g):
                    exponent_counts[(difference * l2 * s // gcd(difference * l2, g)) % order] += 1
                assert exponent_counts == [g // order] * order
                assert (order == 1) == (difference % (g // delta) == 0)
    return tested


if __name__ == "__main__":
    words, locks, twists = check_physical_words()
    print(f"{words} exact integer terminal pairs, {locks} low-lock colour records")
    print(f"{twists} termwise grid-twist identities")
    print(f"{check_averaging()} exact nonunit and unit sheet-completion checks")
    print("PASS")
