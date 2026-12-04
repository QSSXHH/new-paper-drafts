"""Integer-arithmetic stress check of the cap-marker reflection proof."""
from itertools import combinations
from math import prod
from functools import lru_cache


def audit(s, variant, extra_convergent):
    mu = 5
    P = (4 * (s + 2) - 1).bit_length()
    reserve = 32 + 12 * P
    t_end = 2 * P + 16
    i1 = mu + reserve
    i2 = i1 + reserve + variant
    i3 = i2 + reserve + 3
    i4 = i3 + reserve
    stop = i4 + reserve
    r, t_e, v, z = i1 + 2 * P + 16, i1 + 2 * P + 18, i3 + 2, i4 + 2 * P + 16
    cap = [1 + j % 3 for j in range(stop + 25 + extra_convergent)]
    large = 10**31 + 91
    for j in range(mu - 1, stop + 4, 7):
        cap[j] = large + j
    for j in (r, r + 1, i1 + 1, i1 + 2, i1 + 3, i2 + 3, i4 + 2, z + t_end):
        cap[j] = large + j
    for j in (i1, i2, i3, i4):
        cap[j] = 2 + ((j + variant) % 2)
    q, p = [1], [0]
    prev_q, prev_p = 0, 1
    for c in cap:
        q.append(c * q[-1] + prev_q)
        p.append(c * p[-1] + prev_p)
        prev_q, prev_p = q[-2], p[-2]
    E = [q[j] * p[-1] - p[j] * q[-1] for j in range(len(cap))]
    e = list(map(abs, E))
    assert all(x and (x > 0) == (j % 2 == 0) for j, x in enumerate(E))

    @lru_cache(maxsize=8000)
    def digits(n):
        assert 0 <= n < q[-1]
        word = [0] * len(cap)
        for j in range(len(cap) - 1, -1, -1):
            word[j], n = divmod(n, q[j])
        assert n == 0
        return tuple(word)

    def low(n, w):
        return sum(a * place for a, place in zip(digits(n)[:w], q))

    def tail(w, bit):
        lo, hi = -e[w], e[w - 1] - bit * e[w]
        return (lo, hi) if w % 2 == 0 else (-hi, -lo)

    def chart(n, w):
        delta = sum(a * step for a, step in zip(digits(n)[w:], E[w:]))
        lo, hi = tail(w, digits(n)[w - 1] > 0)
        assert lo < delta < hi
        return delta, lo, hi

    def offsets(t):
        return t + 2 * P, t + 3 + 2 * P, t + 7 + 4 * P, t + 8 + 6 * P

    u = offsets(mu)[3]
    assert i1 >= offsets(u)[3] + 4 and i2 >= offsets(t_e)[3] + 4
    assert i3 >= i2 + 2 * P + 15 and i4 >= offsets(v)[3] + 4
    assert z + t_end <= stop
    entries = [tuple(range(1, s + 1))]
    vertices = [(0, *subset) for j in range(s + 1) for subset in combinations(entries[0], j)]
    check_count = 0
    mass_count = 0

    def check(t, w, first_center, second_center, step, complement, Y, expected, is_zero):
        nonlocal check_count, mass_count
        terminal = w + t_end
        pos = w + 2 * P + 2
        if not is_zero and Y * E[pos] < 0:
            pos += 1
        residual_lo, residual_hi = tail(terminal, 0)
        assert terminal <= stop and terminal - 1 - pos >= 12
        assert max(-residual_lo, residual_hi) * 64 < e[pos]
        factor = prod(1 + cap[j] for j in range(mu, stop))
        assert (residual_hi - residual_lo) * factor >= e[t - 1] + e[t]
        mass_count += 1
        for incoming in ((q[t] - 1,) * (s + 1), tuple(q[t] - 1 if j % 2 else 0 for j in range(s + 1))):
            centers = [(base + incoming[0], *(step + n for n in incoming[1:]))
                       for base in (first_center, second_center)]
            for row in centers:
                for c, n in zip(row, incoming):
                    assert c < q[w] and low(c, t) == n
                    candidate = c + q[pos]
                    assert low(candidate, w) == c and digits(candidate)[terminal - 1] == 0
            signature = [0, 0]
            for nodes in vertices:
                forward = [sum(row[l] for l in nodes) for row in centers]
                reverse = [complement - n for n in forward]
                lo = len(nodes) * (E[pos] + residual_lo)
                hi = len(nodes) * (E[pos] + residual_hi)
                bump = -E[w - 1] if is_zero else 0
                for side, (words, a, b) in enumerate(((forward, lo, hi), (reverse, Y + bump - hi, Y + bump - lo))):
                    for n in words:
                        assert 0 <= n < q[w]
                        left, right = tail(w, digits(n)[w - 1] > 0)
                        assert left < a <= b < right
                    signature[side] += (-1)**(len(nodes) - 1) * (sum(digits(words[0])) - sum(digits(words[1])))
                check_count += 1
            assert tuple(signature) == expected, (signature, expected)

    def zero(t, i, C0, Y):
        g, _, h, _ = offsets(t)
        D, step = i + 4, q[h]
        assert abs(C0) <= q[t] and 4 * abs(Y) <= e[i + 2 * P + 7]
        a = q[i], q[i] + q[i + 2]
        b = tuple(q[D] - n for n in a)
        for X, expected in ((a, (0, (-1)**s * cap[i])), (b, ((-1)**(s + 1) * cap[i], 0))):
            centers = tuple(n - s * step + q[g] for n in X)
            check(t, D + 1, *centers, step, q[D] + C0, Y, expected, True)

    for at_r in (0, cap[r]):
        V = q[u] + at_r * q[r]
        # Early zero and early final high-word box.
        zero(u, i1, q[u] - 1, at_r * E[r])
        M = q[r - int(at_r == cap[r])]
        active = [j for j in range(u, r) if digits(M - 1)[j]]
        zero(u, i1, low(M - 1, u) - q[active[0] - 1], E[active[-1] + 1] + at_r * E[r])
        # Late zero. The first omitted digit is a unit at z.
        assert q[u - 1] <= q[u] <= M - 1 - q[u - 1] and V < q[v]
        zero(v, i4, V, E[z])
        # Near either endpoint. Both re-anchoring labels are tested.
        parent_bit = int(at_r > 0)
        for start in (r + 1, r + 2):
            m = z - 1 - ((z - 1 - start) % 2)
            C = V + sum(cap[j] * q[j] for j in range(start, m + 1, 2))
            if start == r + 1:
                C -= parent_bit * q[start]
            assert low(C, r + 1) == V and digits(C)[m] > 0
            delta, lo, hi = chart(C, r + 1)
            near = lo if start % 2 else hi
            label = V - q[r + 1] if start == r + 2 else V - q[r] - parent_bit * q[r + 1]
            assert abs(delta - near) == e[m + 1] < 2 * e[i3]
            assert (C - label) * p[-1] % q[-1] == (delta - near) % q[-1]
            for edge in (*tail(m + 1, 1), 0):
                zero(t_e, i2, label, delta - near + edge)
        # Stay away from both ends, and use the same interior marker.
        for m in (v, z - 1):
            C = V + (cap[r + 1] // 2) * q[r + 1] + q[m]
            delta, lo, hi = chart(C, r + 1)
            assert min(delta - lo, hi - delta) > 2 * e[i3]
            C0 = low(C, mu + 1)
            delta0, lo0, hi0 = chart(C - C0, mu + 1)
            _, b0, h0, _ = offsets(mu)
            want_positive = hi0 - delta0 >= delta0 - lo0
            g = b0 if (E[b0] < 0) == want_positive else b0 + 1
            step = q[h0]
            first = q[i3 + 1] - s * step
            second = C - q[i3 + 1] - C0 - q[g]
            for edge in (*tail(m + 1, 1), 0):
                check(mu, m + 1, first, first - q[i3], step, C, edge,
                      ((-1)**(s + 1) * cap[i3], 0), False)
                check(mu, m + 1, second, second + q[i3], step, C, edge,
                      (0, -cap[i3]), False)
    return check_count, mass_count


if __name__ == "__main__":
    total_vertices, total_masses = 0, 0
    for s in (2, 3, 5, 7):
        for variant in range(2):
            first = audit(s, variant, 0)
            second = audit(s, variant, 1)
            assert first == second
            count, masses = first
            total_vertices += count
            total_masses += masses
            print(f"s={s}, layout={variant}: vertices={count}, masses={masses}", flush=True)
    print(f"total vertex checks={total_vertices}, mass checks={total_masses}")
