"""Second exact implementation of the all-phase eight-digit row check."""

from collections import Counter, defaultdict
from functools import cmp_to_key, lru_cache
from itertools import combinations_with_replacement, product


CAP = (2, 1)
ONE = (1, 0)
ZERO = (0, 0)
TWO = (2, 0)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def scale(k, a):
    return k * a[0], k * a[1]


def sub(a, b):
    return add(a, scale(-1, b))


def mul(a, b):
    u, v = a
    w, z = b
    return u * w + 3 * v * z, u * z + v * w


def sign(a):
    u, v = a
    if u * v >= 0:
        return (u > 0 or v > 0) - (u < 0 or v < 0)
    return (1 if u > 0 else -1) if u * u > 3 * v * v else (1 if v > 0 else -1)


ORDER = cmp_to_key(lambda x, y: sign(sub(x, y)))


def positive_length(r, first, second):
    return max(ZERO, min(first, second, r, sub(add(first, second), r), key=ORDER), key=ORDER)


def state_data(state):
    phase, u, v, x, y = state
    tail_limit = (-(phase + 1), phase + 1)
    cap = CAP[1 - phase]
    return (2 * v + (phase + 1) * u, (phase + 1) * u), (
        tail_limit if x == cap else TWO
    ), (tail_limit if y == cap else TWO)


def reachable():
    graph = {}
    pending = [(phase, 0, 0, 0, 0) for phase in (0, 1)]
    while pending:
        state = pending.pop()
        if state in graph:
            continue
        phase, u, v, p, t = state
        cap = CAP[phase]
        above = CAP[1 - phase]
        children = {}
        for digit in range(cap + 1):
            children[digit] = states = []
            for x, y in product(
                (0,) if p == above else range(cap + 1),
                (0,) if t == above else range(cap + 1),
            ):
                uu, vv = above * u + v, u + digit - x - y
                if abs(uu) <= 9 and abs(vv) <= 14:
                    nxt = (1 - phase, uu, vv, x, y)
                    states.append(nxt)
                    pending.append(nxt)
        graph[state] = children
    ends = {s for s in graph if s[0] == 1 and 3 * s[1] + s[2] == 0}
    kept = set(ends)
    while (more := {
        state for state, children in graph.items() if state not in kept
        and any(dst in kept for targets in children.values() for dst in targets)
    }):
        kept.update(more)
    assert [sum(s[0] == phase for s in kept) for phase in (0, 1)] == [24, 48]
    assert len(ends) == 15
    for state in ends:
        carry, left, right = state_data(state)
        assert sign(positive_length(add(scale(4, carry), (5, 0)), scale(4, left), scale(4, right))) > 0
    return {s: {digit: tuple(t for t in graph[s][digit] if t in kept)
                for digit in graph[s]} for s in kept}


def audit():
    graph = reachable()
    expansion = (97, 56)  # (2 + sqrt(3))**4
    contraction = (97, -56)
    assert mul(expansion, contraction) == ONE

    # The lowest index of a block is odd. Build coordinates using the
    # recurrence from that index towards higher positions.
    coordinates = [(1, 0), (0, 1)]
    for k in range(2, 8):
        coordinates.append(add(scale(CAP[k % 2], coordinates[-1]), coordinates[-2]))

    @lru_cache
    def tails(source, digits):
        if not digits:
            return {source: Counter({(0, 0, 0, 0): 1})}
        a, b = coordinates[len(digits) - 1]
        after = defaultdict(Counter)
        for mid in graph[source][digits[0]]:
            x, y = mid[3:]
            for target, signatures in tails(mid, digits[1:]).items():
                for (p, q, m, n), count in signatures.items():
                    after[target][p + a*x, q + b*x, m + x, n + y] += count
        return dict(after)

    def flags(paths):
        sums = defaultdict(set)
        for (a, b, m, n), (p, q, s, t) in combinations_with_replacement(paths, 2):
            sums[a + p, b + q].add((m + s, n + t))
        return tuple(any(
            (m + (axis == 0), n + (axis == 1)) in entries
            for entries in sums.values() for m, n in entries
        ) for axis in (0, 1))

    checked = 0
    for word in product(*(range(CAP[k % 2] + 1) for k in range(8))):
        if any(word[k] == CAP[k % 2] and word[k + 1] for k in range(7)):
            continue
        # Starting at the first pair (even, odd), one pair multiplies
        # the doubled earlier value by expansion factor Gamma.
        word_value = ZERO
        for high, low in zip(word[::2], word[1::2]):
            word_value = add(mul(word_value, (2, 1)), (high + 2 * low, high))
        end = (-1, 1) if word[-1] == 1 else TWO
        for source in (s for s in graph if s[0] == 0):
            carry, a, b = state_data(source)
            offset = add(mul(expansion, carry), word_value)
            a, b = mul(a, expansion), mul(b, expansion)
            points = {ZERO, end}

            def crossings(residual, left, right):
                return [sub(level, residual) for level in (ZERO, left, right, add(left, right))
                        if sign(sub(level, residual)) > 0 and sign(sub(add(residual, end), level)) > 0]

            def live(residual, left, right, midpoint):
                return sign(positive_length(add(scale(2, residual), midpoint),
                                            scale(2, left), scale(2, right))) > 0

            points.update(crossings(offset, a, b))
            if sign(sub(offset, add(a, b))) >= 0 or sign(add(offset, end)) <= 0:
                continue
            rows = []
            for target, paths in tails(source, word).items():
                r, left, right = state_data(target)
                if sign(sub(r, add(left, right))) < 0 and sign(add(r, end)) > 0:
                    points.update(crossings(r, left, right))
                    rows.append((r, left, right, paths.total(), flags(paths)))
            points = sorted(points, key=ORDER)
            for left, right in zip(points, points[1:]):
                midpoint = add(left, right)
                if not live(offset, a, b, midpoint):
                    continue
                checked += 1
                live_rows = [row for row in rows if live(*row[:3], midpoint)]
                for endpt in left, right:
                    h = mul(positive_length(add(offset, endpt), a, b), contraction)
                    rhs = scale(4, mul(sub(scale(10000, expansion), ONE), add(scale(1000, h), TWO)))
                    for axis in (0, 1):
                        lhs = ZERO
                        for r, u, v, count, witness in live_rows:
                            height = positive_length(add(r, endpt), u, v)
                            lhs = add(lhs, add(scale(10**7*(4*count-witness[axis]), height),
                                               (80000*count, 0)))
                        assert sign(sub(rhs, lhs)) >= 0, (word, source, endpt, axis)
    assert checked == 7122, checked
    print("Independent period-two audit: 24+48 states, 15 terminal states, 7122 intervals, zero failed endpoints")


if __name__ == "__main__":
    audit()
