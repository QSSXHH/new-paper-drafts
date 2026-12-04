"""Exact checks for the late-cap integer partition and backward carries."""

from fractions import Fraction
from itertools import groupby
from math import gcd


def rotated_continuants(caps):
    q, p = [1], [0]
    last_q, last_p = 0, 1
    for a in caps:
        last_q, next_q = q[-1], a * q[-1] + last_q
        last_p, next_p = p[-1], a * p[-1] + last_p
        q.append(next_q)
        p.append(next_p)
    return q, p


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def greedy(n, caps, q):
    out = [0] * len(caps)
    for i in reversed(range(len(caps))):
        out[i], n = divmod(n, q[i])
    assert n == 0 and 0 <= out[0] < caps[0]
    assert all(0 <= out[i] <= caps[i] and (out[i] < caps[i] or out[i - 1] == 0)
               for i in range(1, len(caps)))
    return tuple(out)


def state_at(j, left, right, complement, q, p):
    D = len(left)
    q_label = dot(left[:j], q) + dot(right[:j], q)
    p_tail = dot(left[j:], p[j:]) + dot(right[j:], p[j:])
    q_rhs = q_label + 1 + dot(complement[:j], q)
    p_rhs = p[D] - dot(complement[j:], p[j:]) - p_tail
    det = q[j] * p[j - 1] - q[j - 1] * p[j]
    assert abs(det) == 1
    A = (p[j - 1] * q_rhs - q[j - 1] * p_rhs) // det
    B = (q[j] * p_rhs - p[j] * q_rhs) // det
    assert q[j] * A + q[j - 1] * B == q_rhs
    assert p[j] * A + p[j - 1] * B == p_rhs
    return A, B


def tail_backwards(v, tops, complement, caps):
    D = len(caps)
    A_next, B_next = 1, 0
    B_values = {}
    for i in reversed(range(v + 1, D)):
        digit_total = tops[0][i - v - 1] + tops[1][i - v - 1]
        B = A_next
        A = caps[i] * B + B_next - complement[i] - digit_total
        B_values[i] = B
        A_next, B_next = A, B
    B_values[v] = A_next
    return B_values


def check_partitions():
    pairs_checked = cells_checked = fragments_checked = penultimate_checks = 0
    examples = (
        (2, 1, (2, 4, 6, 8, 11)),
        (2, 2, (4, 6, 8, 11, 12)),
        (3, 2, (3, 6, 9, 13, 16)),
        (2, 3, (2, 4, 6, 9, 8, 11)),
        (4, 4, (3, 4, 8, 9, 12, 13)),
    )
    for g, H, caps in examples:
        D = len(caps)
        j = 1
        v = D - H
        q, p = rotated_continuants(caps)
        det = q[j] * p[j - 1] - q[j - 1] * p[j]
        l1 = (p[j - 1] - p[j]) // det
        l2 = (q[j] - q[j - 1]) // det
        d0 = gcd(g, l2)
        assert gcd(l1, d0) == 1
        assert all((l1 * q[i] + l2 * p[i]) % g == 1 for i in range(j, v + 1))
        targets = {2 * q[D - 1], 2 * q[D - 1] + q[D - 1] // 2}
        targets = {value - value % 2 for value in targets}
        targets.add(q[D] - 1 - (q[D] - 1) % 2)
        words = [greedy(n, caps, q) for n in range(q[D])]
        k = max(j + 1, v - 1)
        full_bounds = [0]
        for _, block in groupby(words, key=lambda word: word[k:]):
            full_bounds.append(full_bounds[-1] + sum(1 for _ in block))
        for N in sorted(targets):
            complement = greedy(q[D] - 1 - N, caps, q)
            X = q[D - 1]
            b, u = divmod(N, X)
            common = lambda n: (words[n][v + 1:], words[N - n][v + 1:])
            cell_count = 0
            for top_words, labels in groupby(range(N + 1), key=common):
                labels = list(labels)
                B_values = tail_backwards(v, top_words, complement, caps)
                tail_phase = sum(caps[i] * B_values[i] for i in range(v, D))
                A0, A1 = labels[0], labels[-1] + 1
                complete = [
                    (left, right)
                    for left, right in zip(full_bounds, full_bounds[1:])
                    if A0 <= left and right <= A1
                ]
                if complete:
                    assert complete[0][0] - A0 <= q[k]
                    assert A1 - complete[-1][1] <= q[k]
                else:
                    assert A1 - A0 <= 2 * q[k]
                fragments_checked += 1
                for n in labels:
                    left, right = words[n], words[N - n]
                    assert state_at(D, left, right, complement, q, p) == (1, 0)
                    for r, B_r in B_values.items():
                        assert state_at(r, left, right, complement, q, p)[1] == B_r
                    A_j, B_j = state_at(j, left, right, complement, q, p)
                    C = sum(left[:j]) + sum(right[:j]) - sum(complement[j:])
                    sum_class = C + 1 - A_j - B_j + tail_phase
                    assert (sum(left) + sum(right) - sum_class) % g == 0
                    kappa = sum(
                        left[i] * (1 - l1 * q[i] - l2 * p[i])
                        for i in list(range(j)) + list(range(v + 1, D))
                    )
                    F = dot(left, p)
                    assert (sum(left) - kappa - l1 * n - l2 * F) % g == 0
                    if H == 2:
                        strip = int(n % X > u)
                        assert B_values[D - 2] == int(u >= q[D - 2]) + strip
                        assert sum((left[-1], right[-1])) == b - strip
                        penultimate_checks += 1
                    pairs_checked += 1
                cell_count += 1
            assert cell_count <= 2 * ((N + 1) // q[v] + 1)
            if H == 2:
                assert cell_count <= 2 * b + 1
            if H == 1:
                assert cell_count == 1
            cells_checked += cell_count
    return pairs_checked, cells_checked, fragments_checked, penultimate_checks


def power_margins():
    s = Fraction(1, 10**10)
    angle = Fraction(1, 10**5 * 1280)
    outer = Fraction(1, 10**6)
    assert angle - 2 * s > 0 and outer - s > 0
    for exponent in (Fraction(1, 6), Fraction(19, 100)):
        residual = Fraction(5, 2) * exponent - Fraction(1, 2)
        assert residual < 0
        print(f"tau <= D^{exponent}: restoration exponent {residual}")


if __name__ == "__main__":
    pairs, cells, fragments, penultimate = check_partitions()
    print(f"{pairs} exact reflected pairs, {cells} common high cells")
    print(f"{fragments} retained-block boundary checks")
    print(f"{penultimate} penultimate carry and strip identities")
    power_margins()
    print("PASS")
