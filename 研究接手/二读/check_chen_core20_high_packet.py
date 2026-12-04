"""Replay row telescoping, the actual cover tiles, and a separated collector."""

from collections import Counter
from fractions import Fraction
from itertools import product


def continuants(caps):
    old = (0, 1)
    rows = [(1, 0)]
    for cap in caps:
        current = rows[-1]
        rows.append(tuple(cap * x + y for x, y in zip(current, old)))
        old = current
    return rows


def digits(value, rows):
    high_first = []
    for q, _ in reversed(rows):
        digit, value = divmod(value, q)
        high_first.append(digit)
    assert value == 0
    return high_first[::-1]


def coefficients(vector, first, second):
    a, b = first
    c, d = second
    x, y = vector
    det = a * d - b * c
    assert abs(det) == 1
    return (x * d - y * c) * det, (a * y - b * x) * det


def prefix_vectors(word, rows):
    prefixes = [(0, 0)]
    for digit, (q, p) in zip(word, rows):
        v, w = prefixes[-1]
        prefixes.append((v + digit * q, w + digit * p))
    return prefixes


def colour_from_prefixes(word, prefixes, rows, caps, j, d, e, g):
    lower = sum(word[:j])
    lower -= sum(coefficients(prefixes[j], rows[j], rows[j - 1]))
    total = lower + sum(coefficients(prefixes[-1], rows[-2], rows[-3]))
    for i in range(d, d + e):
        beta = coefficients(prefixes[i], rows[i], rows[i - 1])[1]
        total += caps[i] * beta
    return total % g


def recover_topology(n, i, rows, alpha, fold):
    """Find the representative in the two true cover rectangles."""
    q, p = rows[i]
    v, w = rows[i - 1]
    err_q, err_v = q * alpha - p, v * alpha - w
    det = err_q * v - err_v * q
    assert abs(det) == 1
    raw = (q * n * alpha, v * n * alpha)
    z = tuple(x % fold for x in raw)
    orientation = (-1) ** i
    matches = []
    scope = range(-3, fold + 4)
    for a, b in product(scope, repeat=2):
        first, second = z[0] - a, z[1] - b
        x = (v * first - q * second) / det
        if not Fraction(-1, 2) <= x < q - Fraction(1, 2):
            continue
        flag = int(x >= v - Fraction(1, 2))
        y = (err_q * second - err_v * first) / det
        if -abs(err_q) < orientation * y < abs(err_v) - flag * abs(err_q):
            matches.append(((a, b), x, y))
    assert len(matches) == 1
    (a, b), x, _ = matches[0]
    v_mod, residual = coefficients((a, b), (p, w), (q, v))
    floor = ((n + 1) * alpha).__floor__()
    assert x.denominator == 1
    assert v_mod % fold == int(x) % fold
    p_mod = (floor - residual) % fold
    beta = coefficients((v_mod % fold, p_mod), rows[i], rows[i - 1])[1]
    return int(x), p_mod, beta % fold


def check_word(caps, j, d, e, g):
    rows = continuants(caps)
    assert all(x % g == 0 for x in caps[j:d] + caps[d + e:-1])
    final = rows[-1][0] - 1
    long_rows = continuants(caps + (2,) * 20)
    alpha_a = Fraction(long_rows[-1][1], long_rows[-1][0])
    alpha_b = Fraction(long_rows[-2][1], long_rows[-2][0])
    geometry_checks = 0
    pair_colours = Counter()
    stride = max(1, (final + 1) // 30)
    for n in range(final + 1):
        leg_colours = []
        for value in (n, final - n):
            word = digits(value, rows[:-1])
            assert 0 <= word[0] < caps[0]
            assert all(0 <= word[i] <= caps[i]
                       and (word[i] < caps[i] or word[i - 1] == 0)
                       for i in range(1, len(word)))
            prefixes = prefix_vectors(word, rows)
            floors = tuple(((value + 1) * a).__floor__() for a in (alpha_a, alpha_b))
            assert prefixes[-1] == (value, floors[0]) and floors[0] == floors[1]
            colour = colour_from_prefixes(word, prefixes, rows, caps, j, d, e, g)
            assert colour == sum(word) % g
            leg_colours.append(colour)
            if n % stride:
                continue
            for i in range(d, d + e):
                q, p = rows[i]
                q0, p0 = rows[d]
                q1, p1 = rows[d - 1]
                u, v = coefficients((q, p), (q0, p0), (q1, p1))
                for alpha in (alpha_a, alpha_b):
                    anchor = (q0 * value * alpha / g) % 1
                    neighbor = (q1 * value * alpha / g) % 1
                    assert (u * anchor + v * neighbor) % 1 == (q * value * alpha / g) % 1
                    position, numerator, beta = recover_topology(value, i, rows, alpha, g)
                    assert position == prefixes[i][0]
                    assert numerator == prefixes[i][1] % g
                    assert beta == coefficients(prefixes[i], rows[i], rows[i - 1])[1] % g
                    geometry_checks += 1
        pair_colours[tuple(leg_colours)] += 1
    print(f"g={g}, depth={len(caps)}, packet={e}, actual pairs={final + 1}, "
          f"cover pullbacks={geometry_checks}, colours={len(pair_colours)}")
    return final + 1, geometry_checks


def check_carrier_gap():
    rows = continuants((2,) * 18 + (3,) * 6)
    high_caps = [u * rows[18][0] + v * rows[17][0]
                 for u, v in product(range(-3, 4), repeat=2) if u or v]
    small = [u * rows[10][0] + v * rows[9][0]
             for u, v in product(range(-2, 3), repeat=2)]
    assert min(map(abs, high_caps)) > 2 * max(map(abs, small)) + 21
    baseline = continuants((2,) * 24)
    assert all(tuple(x % 2 for x in rows[i]) == tuple(x % 2 for x in baseline[i])
               for i in (23, 24))
    print("Exact collector gap:", min(map(abs, high_caps)),
          ">", 2 * max(map(abs, small)) + 21,
          "and the six-cap packet restores both rows modulo two")


if __name__ == "__main__":
    examples = (((2,) * 4 + (3,) * 3 + (2, 2, 3), 2, 4, 3, 2),
                ((3,) * 3 + (2, 4, 2) + (3, 3, 3, 2), 1, 3, 3, 3))
    for example in examples:
        check_word(*example)
    check_carrier_gap()
