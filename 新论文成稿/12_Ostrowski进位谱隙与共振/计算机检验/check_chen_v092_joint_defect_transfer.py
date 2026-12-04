"""Exact checks for the stopped colour, actual end cells and exponent budget."""

from collections import Counter
from fractions import Fraction
from itertools import groupby, product
from math import prod


def continuants(caps):
    q, p = [1], [0]
    previous_q, previous_p = 0, 1
    for cap in caps:
        next_q = cap * q[-1] + previous_q
        next_p = cap * p[-1] + previous_p
        previous_q, previous_p = q[-1], p[-1]
        q.append(next_q)
        p.append(next_p)
    return q, p


def greedy(n, caps, q):
    digits = [0] * len(caps)
    for i in reversed(range(len(caps))):
        digits[i], n = divmod(n, q[i])
    assert n == 0 and 0 <= digits[0] < caps[0]
    for i in range(1, len(caps)):
        assert digits[i] <= caps[i]
        assert digits[i] < caps[i] or digits[i - 1] == 0
    return tuple(digits)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def coordinates(vector, i, q, p):
    x, y = vector
    determinant = q[i] * p[i - 1] - q[i - 1] * p[i]
    assert abs(determinant) == 1
    return ((x * p[i - 1] - y * q[i - 1]) // determinant,
            (q[i] * y - p[i] * x) // determinant)


def check_prefix_cylinder(n, digits, i, q, p, upper_p, upper_q):
    low_value = dot(digits[:i], q)
    flag = int(digits[i - 1] > 0)
    left_label = low_value - q[i]
    right_label = low_value - q[i - 1] - flag * q[i]
    assert left_label < 0 and right_label < 0
    if i % 2:
        left_label, right_label = right_label, left_label
    left = ((left_label + 1) * upper_p) % upper_q
    right = ((right_label + 1) * upper_p) % upper_q
    angle = ((n + 1) * upper_p) % upper_q
    width = (right - left) % upper_q
    expected_width = (abs(q[i - 1] * upper_p - p[i - 1] * upper_q)
                      + (1 - flag) * abs(q[i] * upper_p - p[i] * upper_q))
    assert width == expected_width
    assert width * 2 * q[i] >= upper_q
    assert 0 < (angle - left) % upper_q < width


def check_colour_and_cells():
    cases = (
        (2, 1, 2, (2, 3, 5, 4, 7, 3)),
        (3, 1, 3, (2, 4, 5, 7, 8, 4)),
        (4, 1, 1, (3, 5, 4, 6, 5)),
        (6, 1, 2, (2, 7, 4, 6, 11, 5)),
        (5, 2, 2, (3, 3, 6, 7, 9, 2)),
    )
    coloured = paired = cells = endpoint_tests = fibers = 0
    for g, j, terminal, caps in cases:
        D = len(caps)
        v = D - terminal
        exceptional = [i for i in range(j, v) if caps[i] % g]
        assert exceptional and caps[v] % g
        q, p = continuants(caps)
        tail_q, tail_p = continuants(caps + (3, 2, 7, 2, 3, 4, 2) * 2)
        convergent_bounds = tuple(zip(tail_p[-2:], tail_q[-2:]))
        words = [greedy(n, caps, q) for n in range(q[D])]
        for depth in range(j + 1, D):
            seen = set()
            for top, group in groupby(words, key=lambda word: word[depth:]):
                assert top not in seen
                seen.add(top)
                length = sum(1 for _ in group)
                assert length == q[depth - int(top[0] == caps[depth])]
                fibers += 1
        evidence = []
        for n, digits in enumerate(words):
            floor_label = dot(digits, p)
            for bound_p, bound_q in convergent_bounds:
                assert (n + 1) * bound_p // bound_q == floor_label
                covered_angle = ((n + 1) * bound_p) % (g * bound_q)
                assert covered_angle // bound_q == floor_label % g
                for depth in range(j + 1, D):
                    check_prefix_cylinder(n, digits, depth, q, p, bound_p, bound_q)
                    endpoint_tests += 1
            prefix = [(dot(digits[:i], q), dot(digits[:i], p)) for i in range(D)]
            low = sum(digits[:j]) - sum(coordinates(prefix[j], j, q, p))
            detector = sum(caps[i] * coordinates(prefix[i], i, q, p)[1]
                           for i in exceptional)
            terminal_offset = sum(
                digits[i] * (1 - sum(coordinates((q[i], p[i]), v, q, p)))
                for i in range(v + 1, D)
            )
            assert sum(coordinates((q[v], p[v]), v, q, p)) == 1
            reconstructed = (low + sum(coordinates((n, floor_label), v, q, p))
                             + detector + terminal_offset)
            assert (sum(digits) - reconstructed) % g == 0
            evidence.append((reconstructed % g, terminal_offset))
            coloured += 1

        for N in sorted({2 * q[D - 1], (q[D] - 1) // 2 * 2}):
            groups = groupby(range(N + 1),
                             key=lambda n: (words[n][v + 1:], words[N - n][v + 1:]))
            interval_count = 0
            for _, group in groups:
                labels = list(group)
                left, right = labels[0], labels[-1]
                assert len(labels) == right - left + 1
                offsets = (evidence[left][1], evidence[N - left][1])
                for n in labels:
                    assert (evidence[n][1], evidence[N - n][1]) == offsets
                    assert (evidence[n][0] + evidence[N - n][0]) % g == (
                        sum(words[n]) + sum(words[N - n])) % g
                    paired += 1
                interval_count += 1
            assert interval_count <= 2 * (1 + N // q[v])
            cells += interval_count
    print(f"stopped colour, all intrinsic classes: {coloured} integer legs")
    print(f"true prefix endpoints, two exact convergents: {endpoint_tests} checks")
    print(f"complete high-word fibers: {fibers} exact lengths")
    print(f"actual common high partition: {paired} integer pairs in {cells} cells")


def check_subset_coupling():
    checked = 0
    for caps in ((2, 3, 3, 2), (3, 2, 4, 3, 3)):
        D = len(caps)
        q, _ = continuants(caps)
        weights = Counter()
        total_denominator = prod(caps) * prod(q[2:])
        subsets = [frozenset(i for i in range(D) if bits[i])
                   for bits in product((0, 1), repeat=D) if any(bits)]
        for upper in product((0, 1), repeat=D - 1):
            jumps = (0,) + upper
            weight = prod(q[i - 1] if jumps[i] else q[i + 1] - q[i - 1]
                          for i in range(1, D))
            bounds = [
                sum(caps[i] + caps[i - 1] for i in range(1, D)
                    if jumps[i] and (i in included or i - 1 in included))
                for included in subsets
            ]
            for uniform in product(*(range(cap) for cap in caps)):
                word = list(uniform)
                i = D - 1
                while i > 0:
                    if jumps[i]:
                        word[i] = caps[i]
                        word[i - 1] = 0
                        i -= 2
                    else:
                        i -= 1
                weights[tuple(word)] += weight
                for included, bound in zip(subsets, bounds):
                    difference = sum(word[i] - uniform[i] for i in included)
                    assert abs(difference) <= bound
                    checked += 1
        expected = Counter({greedy(n, caps, q): total_denominator // q[D]
                            for n in range(q[D])})
        assert total_denominator % q[D] == 0
        assert weights == expected
    print(f"small-subset coupling and exact uniform law: {checked} checks")


def check_scales():
    F = Fraction
    cases = (
        ("both growing", F(1, 10), F(1, 10), F(1, 2), F(-1, 20)),
        ("fixed terminal block", F(0), F(0), F(9, 10), F(-1, 20)),
        ("larger terminal block", F(3, 25), F(3, 25), F(1, 2), F(-1, 100)),
    )
    for name, tau, sigma, exceptions, wanted_margin in cases:
        omitted = max(tau, sigma, exceptions)
        assert omitted < 1
        deterministic = 3 * tau / 2 + omitted - F(1, 2)
        centered = 3 * tau / 2 + min(omitted, (omitted + sigma) / 2) - F(1, 2)
        assert centered == wanted_margin
        assert deterministic > 0 and centered < 0
        print(f"{name}: point error exponent {centered}; "
              f"whole-range restoration exponent {deterministic}")
    assert F(1, 10**10) + F(1, 10**6) < F(1)
    assert F(1, 10**10) < F(1, 3) < F(1)
    print("PASS exact checks and strict exponent ledger (fixed logarithms suppressed)")


if __name__ == "__main__":
    check_colour_and_cells()
    check_subset_coupling()
    check_scales()
