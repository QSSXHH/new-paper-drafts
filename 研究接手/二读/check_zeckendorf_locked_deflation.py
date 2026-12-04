"""Exact finite checks for joint Zeckendorf windows (standard library)."""

from collections import defaultdict
from math import isqrt


def convergents(depth):
    q = [1, 1]
    p = [0, 1]
    for _ in range(2, depth + 1):
        q.append(q[-1] + q[-2])
        p.append(p[-1] + p[-2])
    return q, p


def floor_alpha(m):
    """Return floor(m * (sqrt(5) - 1) / 2) for m >= 0."""
    assert m >= 0
    return (isqrt(5 * m * m) - m) // 2


def digits(n, q):
    word = []
    for j in range(len(q) - 1, 0, -1):
        if q[j] <= n:
            word.append(j)
            n -= q[j]
    assert n == 0 and all(i > j + 1 for i, j in zip(word, word[1:]))
    return tuple(word)


def candidate_radii(target, depth, first, second, q):
    residual = target - first - second
    if residual < 0:
        return []
    return [
        (radius, carry)
        for radius in range(residual // q[depth - 1] + 1)
        for carry in (0, 1)
        if residual == q[depth - 1] * radius
        + q[depth - 2] * (floor_alpha(radius + 2) - carry)
    ]


def retained_words(radius, carry, first_flag, second_flag, words):
    return [
        r
        for r in range(radius + 1)
        if floor_alpha(radius + 2) - floor_alpha(r + 1)
        - floor_alpha(radius - r + 1) == carry
        and (not first_flag or 1 not in words[r])
        and (not second_flag or 1 not in words[radius - r])
    ]


def time_change(depth, r, q):
    return q[depth - 1] * r + q[depth - 2] * floor_alpha(r + 1)


def verify_reduction(q, p):
    maximum = 192
    words = [digits(n, q) for n in range(maximum + 1)]
    mapped = 0
    locks = 0
    for depth in range(3, 10):
        assert abs(q[depth - 1] * p[depth - 2] - q[depth - 2] * p[depth - 1]) == 1
        for r, word in enumerate(words):
            n = time_change(depth, r, q)
            assert digits(n, q) == tuple(depth + j - 1 for j in word)
            assert floor_alpha(n + 1) == p[depth - 1] * r + p[depth - 2] * floor_alpha(r + 1)
        lows = [sum(q[j] for j in word if j < depth) for word in words]
        for target in range(0, maximum + 1, 2):
            by_lows = defaultdict(list)
            for n in range(target + 1):
                by_lows[(lows[n], lows[target - n])].append(n)
            for (first, second), members in by_lows.items():
                options = candidate_radii(target, depth, first, second, q)
                assert len(options) == 1
                radius, carry = options[0]
                r_values = retained_words(
                    radius, carry, depth - 1 in words[first],
                    depth - 1 in words[second], words,
                )
                samples = [first + time_change(depth, r, q) for r in r_values]
                assert samples == members
                for n, r in zip(samples, r_values):
                    assert len(words[n]) == len(words[first]) + len(words[r])
                    assert len(words[target - n]) == len(words[second]) + len(words[radius - r])
                    assert floor_alpha(n + 1) == floor_alpha(first + 1) + (
                        p[depth - 1] * r + p[depth - 2] * floor_alpha(r + 1)
                    )
                locks += 1
                mapped += len(members)
    return locks, mapped


def verify_neighbour_cylinders(q):
    # Right endpoints in the common orientation have residual (-alpha)^(a-1)*alpha^2.
    # Their numerical order in a full turn is that of V*alpha, which can be
    # sorted by floor(L*{V*alpha}) exactly: L exceeds the separation scale.
    checked = 0
    for depth in range(3, 16):
        width = q[depth]
        resolution = 8 * width
        ordered = sorted(
            range(width),
            key=lambda v: floor_alpha(resolution * v) - resolution * floor_alpha(v),
            reverse=(depth % 2 == 0),
        )
        for v, nxt in zip(ordered, ordered[1:] + ordered[:1]):
            expected = v + q[depth - 1] if v < q[depth - 2] else v - q[depth - 2]
            assert nxt == expected
            assert abs(len(digits(nxt, q)) - len(digits(v, q))) <= 1
            checked += 1
    return checked


def verify_counterexamples(q):
    max_r = 2 * q[12]
    words = [digits(r, q) for r in range(max_r + 1)]
    singleton_cases = 0
    for j in (4, 6, 8, 10, 12):
        midpoint = q[j] - 1
        radius = 2 * midpoint
        assert retained_words(radius, 0, False, False, words) == [midpoint]
        for depth in (5, 8, 12, 15):
            for modulus in (2, 3, 4, 5):
                offset = (1 - time_change(depth, midpoint, q)) % modulus
                assert offset < q[depth - 1]
                n = offset + time_change(depth, midpoint, q)
                assert n % modulus == 1
                assert candidate_radii(2 * n, depth, offset, offset, q) == [(radius, 0)]
                singleton_cases += 1

    midpoint = next(
        r for r in range(90, 110)
        if floor_alpha(8 * (r + 1)) - 8 * floor_alpha(r + 1) in (1, 2)
    )
    radius = 2 * midpoint
    depth = 225
    modulus = 7
    offset = (1 - time_change(depth, midpoint, q)) % modulus
    n = offset + time_change(depth, midpoint, q)
    selected = [
        r for r in retained_words(radius, 0, False, False, words)
        if (offset + time_change(depth, r, q)) % modulus == 1
    ]
    k = next(j for j, value in enumerate(q) if value > 2 * n)
    m = isqrt(k)
    residues = {len(words[offset]) + len(words[r]) for r in selected}
    assert len(selected) > 1 and len(residues) < m
    return singleton_cases, (k, m, radius, len(selected), len(residues))


def main():
    q, p = convergents(246)
    locks, mapped = verify_reduction(q, p)
    adjacent = verify_neighbour_cylinders(q)
    singletons, regular = verify_counterexamples(q)
    print(f"{locks} nonempty exact locks and {mapped} original sample occurrences")
    print(f"{adjacent} circularly adjacent cylinder pairs")
    print(f"{singletons} exact even-target singleton cases in unit physical classes")
    print(f"regular-width example: k,m,R,count,first-coordinate-residues={regular}")


if __name__ == "__main__":
    main()
