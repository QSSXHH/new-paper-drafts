"""Independent audit of the two real-tail carry certificates."""

from collections import Counter, defaultdict, deque
from functools import cmp_to_key, lru_cache
from itertools import combinations_with_replacement, product


def audit(b, length):
    zero = (0, 0)
    one = (1, 0)
    beta = (0, 1)
    inverse = (-b, 1)
    discriminant = b * b + 4

    def add(x, y):
        return x[0] + y[0], x[1] + y[1]

    def times(k, x):
        return k * x[0], k * x[1]

    def sub(x, y):
        return add(x, times(-1, y))

    def multiply(x, y):
        c, u = x
        d, v = y
        return c * d + u * v, c * v + d * u + b * u * v

    def compare(x, y):
        c, u = sub(x, y)
        rational = 2 * c + b * u
        if rational * u >= 0:
            return (rational > 0 or u > 0) - (rational < 0 or u < 0)
        if rational * rational > discriminant * u * u:
            return 1 if rational > 0 else -1
        return 1 if u > 0 else -1

    order = cmp_to_key(compare)
    beta_length = one
    inv_length = one
    for _ in range(length):
        beta_length = multiply(beta_length, beta)
        inv_length = multiply(inv_length, inverse)

    def closure(seeds, successors):
        pending = deque(seeds)
        seen = set(seeds)
        while pending:
            for state in successors(pending.popleft()):
                if state not in seen:
                    seen.add(state)
                    pending.append(state)
        return seen

    if b == 1:
        # Rebuild the source window from the carry recursion, independently
        # of the enumerated list in 08 and in the author's code.
        def carry_successors(pair):
            v, u = pair
            for digit_difference in (-2, -1, 0, 1):
                target = u + digit_difference, u + v
                if compare(times(2, target), (-3, 0)) >= 0 and compare(
                    times(2, target), (1, 4)
                ) <= 0:
                    yield target

        carries = closure([zero], carry_successors)
        assert len(carries) == 18
    else:
        carries = set(product(range(-8, 9), range(-4, 5)))

    alphabet = range(b + 1)
    start = (0, 0, 0, 0)
    reverse = defaultdict(set)
    for (v, u), x, y in product(carries, alphabet, alphabet):
        state = v, u, x, y
        for new_v, new_u, a, c in (
            (u + nu - a - c, b * u + v, a, c)
            for nu, a, c in product(alphabet, alphabet, alphabet)
            if (x != b or a == 0) and (y != b or c == 0)
        ):
            if (new_v, new_u) in carries:
                reverse[new_v, new_u, a, c].add(state)

    def next_states(state, digit):
        v, u, a, c = state
        for x, y in product(alphabet if a != b else (0,), alphabet if c != b else (0,)):
            target = u + digit - x - y, b * u + v, x, y
            if target[:2] in carries:
                yield target

    reachable = closure([start], lambda state: (
        target for digit in alphabet for target in next_states(state, digit)
    ))
    terminal = {state for state in reachable if state[0] + 2 * state[1] == 0
                and max(state[2:]) <= 1}
    kept = reachable & closure(terminal, reverse.__getitem__)
    assert (len(kept), len(terminal)) == ({1: (25, 8), 2: (45, 10)}[b])

    shape = {}
    for state in kept:
        v, u, a, c = state
        first = inverse if a == b else one
        second = inverse if c == b else one
        shape[state] = ((v, u), first, second)

    def h(residual, first, second):
        return max(zero, min(
            residual, first, second, sub(add(first, second), residual), key=order
        ), key=order)

    for state in terminal:
        residual, first, second = shape[state]
        assert compare(h(add(times(2, residual), one), times(2, first), times(2, second)), zero) > 0

    @lru_cache
    def suffixes(source, word):
        if not word:
            return {source: Counter({(0, 0, 0, 0): 1})}
        digit, *rest = word
        rest = tuple(rest)
        # Recursion stores lower positions as powers of the recurrence in the
        # two-dimensional basis, independent of the target's real beta tail.
        first, second = (1, 0), (0, 1)
        pair = first
        for _ in rest:
            pair, second = second, (pair[0] + b * second[0], pair[1] + b * second[1])
        result = defaultdict(Counter)
        for middle in next_states(source, digit):
            if middle not in kept:
                continue
            x, y = middle[2:]
            for target, signature_counts in suffixes(middle, rest).items():
                for (a, c, d, e), count in signature_counts.items():
                    result[target][a + x * pair[0], c + x * pair[1], d + x, e + y] += count
        return dict(result)

    def flags(signature_counts):
        digit_sums = defaultdict(set)
        for (a, c, u, v), (d, e, x, y) in combinations_with_replacement(signature_counts, 2):
            digit_sums[a + d, c + e].add((u + x, v + y))
        first = second = False
        for points in digit_sums.values():
            first |= any((u + b, v) in points for u, v in points)
            second |= any((u, v + b) in points for u, v in points)
        return first, second

    interval_count = 0
    min_slack = [None, None]
    for word in product(alphabet, repeat=length):
        if any(high == b and low != 0 for high, low in zip(word, word[1:])):
            continue
        t_end = inverse if word[-1] == b else one
        val = zero
        for digit in word:
            val = add(multiply(beta, val), (digit, 0))
        for source in kept:
            carry, first, second = shape[source]
            left_offset = add(multiply(beta_length, carry), val)
            first_scaled = multiply(beta_length, first)
            second_scaled = multiply(beta_length, second)
            points = {zero, t_end}

            def add_breakpoints(offset, left, right):
                for level in zero, left, right, add(left, right):
                    point = sub(level, offset)
                    if compare(zero, point) < 0 and compare(point, t_end) < 0:
                        points.add(point)

            add_breakpoints(left_offset, first_scaled, second_scaled)
            if compare(left_offset, add(first_scaled, second_scaled)) >= 0 or compare(
                add(left_offset, t_end), zero
            ) <= 0:
                continue
            rows = []
            for target, counts in suffixes(source, word).items():
                offset, left, right = shape[target]
                if compare(offset, add(left, right)) >= 0 or compare(add(offset, t_end), zero) <= 0:
                    continue
                add_breakpoints(offset, left, right)
                rows.append((offset, left, right, counts.total(), flags(counts)))

            def active(offset, left, right, doubled_midpoint):
                value = add(times(2, offset), doubled_midpoint)
                return compare(zero, value) < 0 and compare(value, times(2, add(left, right))) < 0

            sorted_points = sorted(points, key=order)
            for point, next_point in zip(sorted_points, sorted_points[1:]):
                mid = add(point, next_point)
                if not active(left_offset, first_scaled, second_scaled, mid):
                    continue
                interval_count += 1
                live = [r for r in rows if active(*r[:3], mid)]
                for endpoint in point, next_point:
                    source_height = multiply(
                        h(add(left_offset, endpoint), first_scaled, second_scaled), inv_length
                    )
                    # Four times 10^7 times the difference in the row bound.
                    right_side = times(4, multiply(
                        sub(times(10000, beta_length), one), add(times(1000, source_height), one)
                    ))
                    for axis in 0, 1:
                        slack = right_side
                        for offset, left, right, count, witnesses in live:
                            height = h(add(offset, endpoint), left, right)
                            slack = sub(slack, (
                                add(times(10**7 * (4 * count - witnesses[axis]), height),
                                    (40000 * count, 0))
                            ))
                        if compare(slack, zero) < 0:
                            raise AssertionError((b, word, source, endpoint, axis, slack))
                        if min_slack[axis] is None or compare(slack, min_slack[axis]) < 0:
                            min_slack[axis] = slack

    print(f"base={b} kept={len(kept)} terminal={len(terminal)} intervals={interval_count} failures=0")
    print(f"  smallest scaled slack (constant, beta coefficient) by axis: {min_slack}")
    assert interval_count == {1: 1472, 2: 13031}[b]


if __name__ == "__main__":
    audit(1, 8)
    audit(2, 6)
