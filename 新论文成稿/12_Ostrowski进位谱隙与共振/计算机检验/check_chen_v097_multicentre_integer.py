"""Exact replay of the common physical overlay and its stopped colour."""

from fractions import Fraction
from itertools import islice


def continuants(caps):
    q, p = [1], [0]
    last_q, last_p = 0, 1
    for cap in caps:
        last_q, next_q = q[-1], cap * q[-1] + last_q
        last_p, next_p = p[-1], cap * p[-1] + last_p
        q.append(next_q)
        p.append(next_p)
    return q, p


def greedy(value, q, caps):
    digits = [0] * len(caps)
    for i in reversed(range(len(caps))):
        digits[i], value = divmod(value, q[i])
    assert value == 0 and digits[0] < caps[0]
    for i in range(1, len(caps)):
        assert digits[i] <= caps[i]
        assert digits[i] < caps[i] or digits[i - 1] == 0
    return tuple(digits)


def value(digits, weights):
    return sum(x * y for x, y in zip(digits, weights))


def upper_interval(n, depth, q, caps):
    digits = greedy(n, q, caps)
    first = value(digits[depth:], q[depth:])
    last = first + q[depth - int(digits[depth] == caps[depth])]
    assert first <= n < last
    return first, last


def common_interval(n, target, depth, q, caps):
    left, right = upper_interval(n, depth, q, caps)
    other_left, other_right = upper_interval(target - n, depth, q, caps)
    return max(0, left, target + 1 - other_right), min(
        target + 1, right, target + 1 - other_left
    )


def children(parent, target, depth, q, caps):
    first, last = parent
    start = first
    while start < last:
        left, right = common_interval(start, target, depth, q, caps)
        stop = min(last, right)
        assert max(first, left) == start < stop
        yield start, stop
        start = stop


def coordinates(x, y, index, q, p):
    determinant = q[index] * p[index - 1] - p[index] * q[index - 1]
    assert abs(determinant) == 1
    return (
        (x * p[index - 1] - y * q[index - 1]) // determinant,
        (q[index] * y - p[index] * x) // determinant,
    )


def row(x, y, index, q, p):
    return sum(coordinates(x, y, index, q, p))


def stopped_signature(n, digits, q, p, caps, j, stop, h, floor_label):
    def prefix(i):
        return value(digits[:i], q), value(digits[:i], p)

    low_x, low_y = prefix(j)
    low = sum(digits[:j]) - row(low_x, low_y, j, q, p)
    marked = 0
    for i in range(j, stop):
        if caps[i] % h:
            x, y = prefix(i)
            _, second = coordinates(x, y, i, q, p)
            marked += caps[i] * second
    high = sum(
        digits[i] * (1 - row(q[i], p[i], stop, q, p))
        for i in range(stop + 1, len(caps))
    )
    return (low + row(n, floor_label, stop, q, p) + marked + high) % h


def check_case(h):
    D, j, exponent = 11 + h % 3, 1, 2
    v = D - 2
    caps = [h * (2 + (i + 1) // 4) for i in range(D)]
    for i in (3, 4, v):
        caps[i] += 1
    q, p = continuants(caps)
    next_q, next_p = continuants(caps + [2, 3, 4, 2, 5, 2] * 2)
    floor_brackets = tuple(zip(next_p[-2:], next_q[-2:]))
    target = 2 * (2 * q[D] // 5)
    assert q[D - 1] <= target < q[D] and target % 2 == 0
    Y = (h + 1) * q[v - 1] // 2
    t = max(i for i in range(v + 1) if q[i + 1] <= Y)
    assert t < v and caps[v] % h
    assert [i for i in range(j, t) if caps[i] % h] == [3, 4]
    assert all(caps[i] % h == 0 for i in range(t, v))
    for x, y in ((1, 0), (0, 1)):
        assert (row(x, y, t, q, p) - row(x, y, v, q, p)) % h == 0
    for i in range(t + 1, v + 1):
        assert (row(q[i], p[i], t, q, p) - 1) % h == 0
    cutoff = Fraction(q[t], D**exponent)
    k = max(i for i in range(t) if q[i] <= cutoff / D**2)
    assert 2 < cutoff and q[k] <= cutoff / D**2

    parents = set()
    for sample in range(1, 18):
        a, b = common_interval(sample * target // 18, target, v + 1, q, caps)
        if b - a >= Y:
            parents.add((a, b))
        if b - a > 2 * Y:
            for left, right in islice(children((a, b), target, t + 1, q, caps), 3):
                if right - left > 2 and b - right >= Y + 2:
                    # The arbitrary cut leaves a genuine singleton left child.
                    parents.add((right - 1, b - 1))
                    break

    atoms = singletons = colour_checks = 0
    for U in sorted(parents):
        ua, ub = U
        assert ub - ua >= Y
        assert common_interval(ua, target, v + 1, q, caps)[1] >= ub
        fine = list(children(U, target, t + 1, q, caps))
        assert len(fine) * q[t] <= 2 * (ub - ua) + 4 * q[t]
        assert sum(b - a for a, b in fine) == ub - ua
        small_length = covered_length = 0
        for a, b in fine:
            assert b - a <= q[t + 1]
            if b - a < cutoff:
                small_length += b - a
                a_outer = upper_interval(a, k, q, caps)[0]
                b_outer = upper_interval(b - 1, k, q, caps)[1]
                assert b_outer - a_outer - (b - a) <= 2 * q[k]
                covered_length += b_outer - a_outer
            singletons += int(b - a == 1)
            for n in {a, (a + b - 1) // 2, b - 1}:
                for x in (n, target - n):
                    digits = greedy(x, q, caps)
                    floor_label = value(digits, p)
                    assert all((x + 1) * num // den == floor_label
                               for num, den in floor_brackets)
                    for stop in (t, v):
                        signature = stopped_signature(
                            x, digits, q, p, caps, j, stop, h, floor_label
                        )
                        assert signature == sum(digits) % h
                        colour_checks += 1
        assert small_length * D**exponent <= 6 * (ub - ua)
        assert covered_length * D**exponent <= 7 * (ub - ua)
        atoms += len(fine)
    assert parents and singletons
    print(f"h={h}: old/new/cover depths {v}/{t}/{k}, {len(parents)} parents, "
          f"{atoms} true children, {singletons} singleton children, "
          f"{colour_checks} stopped-colour checks")
    return len(parents), atoms, singletons, colour_checks


if __name__ == "__main__":
    evidence = [check_case(h) for h in (2, 3, 4, 6, 9)]
    totals = tuple(map(sum, zip(*evidence)))
    print("PASS exact physical-overlay and colour checks:", *totals)
