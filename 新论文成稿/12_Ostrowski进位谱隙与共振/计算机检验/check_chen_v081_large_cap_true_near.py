"""Exact checks of the two end-block transfers and one physical locked arc."""

from collections import Counter, defaultdict
from fractions import Fraction


def continuants(h, length):
    q, p = [1], [0]
    q_prev, p_prev = 0, 1
    for _ in range(length):
        q.append(h * q[-1] + q_prev)
        p.append(h * p[-1] + p_prev)
        q_prev, p_prev = q[-2], p[-2]
    return q, p


def digits(n, h, q, depth):
    out = [0] * depth
    for i in range(depth - 1, -1, -1):
        out[i], n = divmod(n, q[i])
        assert out[i] <= h - (i == 0)
    assert n == 0
    for i in range(1, depth):
        assert out[i] < h or out[i - 1] == 0
    return tuple(out)


def path(a, b, h):
    states = [0]  # F, G, C.
    skips = []
    for u, v in zip(reversed(a), reversed(b)):
        current = states[-1]
        skips.append(int(current == 2))
        if current == 2:
            assert u == v == 0
            states.append(0)
        else:
            goes_to_g = u + v == h - int(current == 0)
            assert goes_to_g or u + v == h + int(current == 1)
            states.append(1 if goes_to_g else 2)
    assert states[-1] in (0, 1)
    return states, skips


def matrix_product(a, b):
    return tuple(tuple(sum(a[i][r] * b[r][j] for r in range(3)) for j in range(3))
                 for i in range(3))


def powers(h, v, n):
    t = ((0, h, h + 1), (0, h - 1, h), (v, 0, 0))
    identity = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    out = [identity]
    while len(out) <= n:
        out.append(matrix_product(out[-1], t))
    return out


def verify_blocks(h, depth, counts):
    q, p = continuants(h, depth + 6)
    alpha = Fraction(p[-1], q[-1])
    n_max = q[depth] - 1
    assert n_max % 2 == 0
    all_digits = [digits(n, h, q, depth) for n in range(n_max + 1)]
    plain, twisted = (powers(h, v, depth) for v in (1, 2))
    grouped = defaultdict(Counter)
    for n, a in enumerate(all_digits):
        b = all_digits[n_max - n]
        states, skips = path(a, b, h)
        floor_1 = (n + 1) * alpha // 1
        floor_2 = (n_max - n + 1) * alpha // 1
        for j in range(2, depth):
            length = depth - j
            terminal = states[length]
            low_a, low_b = a[:j], b[:j]
            v1 = sum(d * place for d, place in zip(low_a, q))
            v2 = sum(d * place for d, place in zip(low_b, q))
            assert v1 + v2 == (q[j] - 1, q[j] + q[j - 1] - 1, q[j - 1] - 1)[terminal]
            p1 = sum(d * place for d, place in zip(low_a, p))
            p2 = sum(d * place for d, place in zip(low_b, p))
            assert (n - v1) % h == sum(a[i] for i in range(j, depth) if i % 2 == 0) % h
            assert (floor_1 - p1) % h == sum(a[i] for i in range(j, depth) if i % 2) % h
            assert (floor_2 - p2) % h == sum(b[i] for i in range(j, depth) if i % 2) % h
            counts["exact_physical_parity_samples"] += 1
            key = (j, low_a, low_b, terminal)
            for m in range(1, length + 1):
                for first, last, side in ((0, m, "top"), (length - m, length, "low")):
                    count = sum(skips[first:last])
                    block_sum = sum(a[depth - last:depth - first]) + sum(b[depth - last:depth - first])
                    coboundary = int(states[first] == 1) - int(states[last] == 1)
                    assert block_sum == h * (m - count) + coboundary
                    grouped[key][(m, side)] += 2**count
    for (j, _, _, terminal), observed in grouped.items():
        length = depth - j
        for m in range(1, length + 1):
            top = matrix_product(twisted[m], plain[length - m])[0][terminal]
            low = matrix_product(plain[length - m], twisted[m])[0][terminal]
            assert observed[(m, "top")] == top
            assert observed[(m, "low")] == low
            counts["exact_end_block_transfer_equalities"] += 2


def verify_arc(h, depth, j, counts):
    q, p = continuants(h, depth + 6)
    alpha = Fraction(p[-1], q[-1])
    errors = [q_i * alpha - p_i for q_i, p_i in zip(q, p)]
    n = q[depth] - 1
    assert n % 2 == 0
    e, ep = abs(errors[j]), abs(errors[j - 1])
    v1, v2 = q[j] - 1, q[j - 1]
    assert digits(v1, h, q, j)[-1] > 0 and digits(v2, h, q, j)[-1] > 0
    assert v1 + v2 == q[j] + q[j - 1] - 1
    p1, p2 = ((v + 1) * alpha // 1 for v in (v1, v2))
    orientation = (-1) ** j
    center = ep - e + orientation * errors[depth]
    lo = max(-e, center - (ep - e))
    hi = min(ep - e, center + e)
    assert abs(hi - lo - (ep - e)) <= 2 * abs(errors[depth])
    assert hi - lo > ep / 2
    mid = (hi + lo) / 2
    x1 = v1 * alpha - p1 + orientation * mid
    x2 = v2 * alpha - p2 + orientation * (center - mid)
    for sheet in (0, 1, h - 1):
        y1 = (x1 + alpha + sheet) / h
        y2 = ((n + 2) * alpha / h - y1) % 1
        assert h * y1 % 1 - alpha == x1
        assert h * y2 % 1 - alpha == x2
        counts["exact_physical_locked_overlap_checks"] += 1


def main():
    counts = Counter()
    for h, d in ((2, 6), (3, 6), (5, 4), (7, 4)):
        verify_blocks(h, d, counts)
    for h in (4, 7, 13, 31):
        for j in (2, 3, 4):
            verify_arc(h, 10, j, counts)
    for key, value in sorted(counts.items()):
        print(f"{key}: {value}")
    print("All checks use exact integer or rational arithmetic.")


if __name__ == "__main__":
    main()
