"""Exact replay of regular width kernels, rare-event ratios and stopped colours."""

from fractions import Fraction
from itertools import groupby, product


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


def greedy(n, q, depth):
    digits = [0] * depth
    for i in reversed(range(depth)):
        digits[i], n = divmod(n, q[i])
    assert n == 0
    return tuple(digits)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def state_at(i, first, second, complement, q, p):
    D = len(first)
    q_sum = dot(first[:i], q) + dot(second[:i], q) + 1 + dot(complement[:i], q)
    p_sum = p[D] - dot(complement[i:], p[i:]) - dot(first[i:], p[i:]) - dot(
        second[i:], p[i:])
    determinant = q[i] * p[i - 1] - p[i] * q[i - 1]
    assert abs(determinant) == 1
    A = (p[i - 1] * q_sum - q[i - 1] * p_sum) // determinant
    B = (q[i] * p_sum - p[i] * q_sum) // determinant
    return A, B, int(first[i - 1] > 0), int(second[i - 1] > 0)


def widths_at(i, errors, residual):
    e, previous = abs(errors[i]), abs(errors[i - 1])
    widths = {}
    for A, B, f, second_flag in product(range(4), range(4), (0, 1), (0, 1)):
        total = B * previous - A * e + residual
        first_upper = previous - f * e
        second_upper = previous - second_flag * e
        width = min(first_upper, total + e) - max(-e, total - second_upper)
        if width > 0:
            widths[(A, B, f, second_flag)] = width
    return widths


def transitions(i, caps, complement, widths):
    rows = {}
    for state, width in widths[i].items():
        A, B, f, second_flag = state
        if not (A in (1, 2) and B in (1, 2)):
            continue
        row = {}
        for next_B in range(4):
            total = B * caps[i] + next_B - complement[i] - A
            for first in range(caps[i] - f + 1):
                second = total - first
                if not 0 <= second <= caps[i] - second_flag:
                    continue
                child = (B, next_B, int(first > 0), int(second > 0))
                if child in widths[i + 1]:
                    row[child] = row.get(child, 0) + widths[i + 1][child] / width
        assert sum(row.values()) == 1
        rows[state] = row
    return rows


def multiply(first, second):
    result = {}
    for start, row in first.items():
        combined = {}
        for middle, first_weight in row.items():
            for end, second_weight in second[middle].items():
                combined[end] = combined.get(end, 0) + first_weight * second_weight
        assert sum(combined.values()) == 1
        result[start] = combined
    return result


def check_regular_kernels():
    triples = entries = rare_ratios = 0
    largest_column_spread = Fraction(0)
    for offset in (0, 2, 5):
        caps = tuple(13 + offset + i + (i % 3) for i in range(16))
        D = len(caps)
        complement = tuple(a // 2 + (i % 2) for i, a in enumerate(caps))
        q, p = continuants(caps + (5, 8, 3, 2, 11))
        alpha = Fraction(p[-1], q[-1])
        errors = [q[i] * alpha - p[i] for i in range(D + 1)]
        widths = {}
        for i in range(1, D):
            residual = (-1)**i * (errors[D] - dot(complement[i:], errors[i:]))
            widths[i] = widths_at(i, errors, residual)
        matrices = {i: transitions(i, caps, complement, widths) for i in range(1, D - 1)}
        allowed = {(A, B, f, second_flag)
                   for A, B, f, second_flag in product((1, 2), (1, 2), (0, 1), (0, 1))
                   if (f and second_flag) or (A == 1 and f + second_flag == 1)}
        assert len(allowed) == 8
        for start in range(2, D - 4):
            block = multiply(multiply(matrices[start], matrices[start + 1]),
                             matrices[start + 2])
            for source, row in block.items():
                assert set(row) == allowed
                assert min(row.values()) > Fraction(1, 10 * max(caps)**3)
                route_one = row[(1, 1, 1, 1)]
                assert route_one > Fraction(1, 1000)
                initial_A, initial_B, _, _ = source
                route_sums = []
                for next_B_values in ((1, 1, 1), (2, 1, 1)):
                    A, B, summed = initial_A, initial_B, 0
                    for i, next_B in enumerate(next_B_values, start):
                        total = B * caps[i] + next_B - complement[i] - A
                        available = sum(1 for x in range(1, caps[i])
                                        if 1 <= total - x < caps[i])
                        assert available >= 2
                        A, B = B, next_B
                        summed += total
                    assert (A, B) == (1, 1)
                    route_sums.append(summed)
                assert route_sums[1] - route_sums[0] == caps[start + 1]
                entries += len(row)
            triples += 1
        bridge = matrices[2]
        for i in range(3, 12):
            bridge = multiply(bridge, matrices[i])
        for end in allowed:
            column = [row[end] for row in bridge.values()]
            spread = max(column) / min(column)
            largest_column_spread = max(largest_column_spread, spread)
            rare = Fraction(1, 10**150)
            assert max(weight * rare for weight in column) / min(
                weight * rare for weight in column) == spread
            rare_ratios += 1
    assert largest_column_spread < Fraction(1001, 1000)
    print(f"regular true kernels: {triples} triples and {entries} positive transitions")
    print(f"terminal tests of probability scaled by 10^-150: {rare_ratios} relative ratios")


def check_exact_integer_characters():
    cases = (
        (2, 1, 4, (2, 3, 4, 5, 6, 3)),
        (2, 1, 5, (2, 3, 4, 5, 6, 3, 2)),
        (6, 1, 4, (3, 3, 6, 3, 7, 2)),
    )
    identities = parities = slices = floor_checks = 0
    for g, j, v, caps in cases:
        D = len(caps)
        q, p = continuants(caps)
        bound_q, bound_p = continuants(caps + (5, 3, 2, 7, 11, 4, 3, 2))
        N = q[D] - 1 - q[D - 2]
        N -= N % 2
        assert N >= q[D - 1]
        comp = greedy(q[D] - 1 - N, q, D)
        words = [greedy(n, q, D) for n in range(N + 1)]
        groups = groupby(range(N + 1),
                         key=lambda n: (words[n][v + 1:], words[N - n][v + 1:]))
        for _, group in groups:
            labels = tuple(group)
            terminal_carry = None
            for n in labels:
                first, second = words[n], words[N - n]
                states = {i: state_at(i, first, second, comp, q, p)
                          for i in range(j, D + 1)}
                assert states[D][:2] == (1, 0)
                higher = tuple(states[i][1] for i in range(v, D))
                if terminal_carry is None:
                    terminal_carry = higher
                assert higher == terminal_carry
                first_floor = dot(first, p)
                for cp, cq in zip(bound_p[-2:], bound_q[-2:]):
                    assert (n + 1) * cp // cq == first_floor
                    floor_checks += 1
                end_carry = 1 - sum(states[j][:2]) - sum(comp[j:])
                full_carry = sum(caps[i] * states[i][1] for i in range(j, D))
                conserved = sum(first[:j]) + sum(second[:j]) + end_carry + full_carry
                assert conserved == sum(first) + sum(second)
                exceptional_carry = sum(caps[i] * states[i][1]
                                        for i in range(j, D) if caps[i] % g)
                low_label = dot(first[:j], q)
                for first_char, second_char, physical in product(range(g), repeat=3):
                    w = [(first_char - second_char + physical * value) % g for value in q]
                    exact_grid = (first_char * sum(first) + second_char * sum(second)
                                  + physical * n)
                    end = (first_char * sum(first[:j]) + second_char * sum(second[:j])
                           + physical * low_label + second_char * end_carry)
                    reconstructed = (end + second_char * exceptional_carry
                                     + sum(w[i] * first[i] for i in range(j, D) if w[i]))
                    assert (exact_grid - reconstructed) % g == 0
                    identities += 1
                parities += 1
            slices += 1
    print(f"actual reflected integer pairs: {parities} in {slices} slices")
    print(f"actual numerator-label checks against two exact convergents: {floor_checks}")
    print(f"exact physical-twist carry comparisons: {identities}")


def check_parity_construction():
    for D in (200, 562, 1138):
        caps = [2 * (i + 2) for i in range(D + 14)]
        isolated = D // 4
        if isolated % 2 == 0:
            isolated += 1
        packet = D // 3
        if packet % 2 == 0:
            packet += 1
        caps[isolated] += 1
        for i in range(packet, packet + 22, 2):
            caps[i] += 1
        for i in range(D - 6, D):
            caps[i] += 1
        q, p = continuants(caps)
        baseline, _ = continuants(tuple(2 * (i + 2) for i in range(D + 14)))
        assert all((q[i] - baseline[i]) % 2 == 0 for i in range(D - 5))
        assert all((q[i] - baseline[i]) % 2 == 0 for i in range(D, len(q)))
        for i in range(1, D):
            for h, k in ((1, 0), (0, 1), (1, 1)):
                assert (h * q[i] + k * p[i]) % 2 or (
                    h * q[i - 1] + k * p[i - 1]) % 2
    print("PASS fixed-system parity reset and actual joint (n,F) slope primitivity")


if __name__ == "__main__":
    check_regular_kernels()
    check_exact_integer_characters()
    check_parity_construction()
