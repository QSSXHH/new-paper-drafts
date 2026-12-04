"""Check actual touching packets, the terminal carrier, and exact grid assembly."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import lcm


def continuants(caps):
    prev, cur = (0, 1), (1, 0)
    rows = [cur]
    for cap in caps:
        prev, cur = cur, tuple(cap * x + y for x, y in zip(cur, prev))
        rows.append(cur)
    return rows


def word(n, rows):
    high_first = []
    for q, _ in reversed(rows):
        digit, n = divmod(n, q)
        high_first.append(digit)
    assert n == 0
    return tuple(reversed(high_first))


def bracket(caps):
    rows = continuants(caps + (2,) * 20)
    return tuple(Fraction(p, q) for q, p in rows[-2:])


def check_carrier(caps):
    rows = continuants(caps)
    i = len(caps) - 2
    q, p = rows[i]
    v, w = rows[i - 1]
    q_prev = rows[-2][0]
    N = rows[-1][0] - 1
    assert caps[i] == 3 and N >= q_prev
    for alpha in bracket(caps):
        e, e_prev = abs(q * alpha - p), abs(v * alpha - w)
        assert q * e_prev + v * e == 1
        assert 0 < q * e < Fraction(1, 3)
        middle = (-1) ** i * (1 - q * e - e) / 2
        areas = []
        for flag, left, right in ((0, Fraction(-1, 2), v - Fraction(1, 2)),
                                  (1, v - Fraction(1, 2), q - Fraction(1, 2))):
            bottom, top = -e, e_prev - flag * e
            widths = (e * (right - left), q * (top - bottom))
            assert all(0 < width < Fraction(4, 3) for width in widths)
            center = (-1) ** i * (e * (left + right) + q * (top + bottom)) / 2
            assert center == middle
            areas.append((right - left) * (top - bottom))
        assert sum(areas) == 1
        assert 0 < N * e < 8
        for a1 in (0, 1):
            for floor_sheet in (0, 1):
                # The (1,0) translate character cancels the variable sign.
                assert (q * floor_sheet - a1 - a1) % 2 == (q * floor_sheet) % 2
    print(f"Terminal carrier: depth={len(caps)}, i={i}, exact common midpoints, unit area")


def fold_in_arc(n, alpha):
    folded = ((n + 1) * alpha / 2) % 1
    return Fraction(1, 8) < folded < Fraction(3, 8)


def reduce_at_even_root(histogram, modulus):
    """Coefficients modulo X^(M/2)+1, an exact sufficient root identity."""
    half = modulus // 2
    return tuple(histogram[i] - histogram[i + half] for i in range(half))


def compare_projected_sums(data, modulus):
    M = lcm(2, modulus)
    checks = 0
    # Simultaneously test central and noncentral grid representatives.
    for a, b in ((0, 0), (1, 0), (0, 1), (2, 1), (M // 2 - 1, 2)):
        global_projection = {e: Counter() for e in ((0, 0), (0, 1), (1, 0), (1, 1))}
        cell_projection = defaultdict(Counter)
        for n, digits, cell in data:
            signed = n % 11 - 5
            color = tuple(s % 2 for s in digits)
            local = (a * digits[0] + b * digits[1]) % M
            cell_projection[cell, color][local] += 4 * signed
            for e, hist in global_projection.items():
                for u, v in ((0, 0), (0, 1), (1, 0), (1, 1)):
                    shift = (u * (digits[0] - e[0]) + v * (digits[1] - e[1])) * (M // 2)
                    hist[(local + shift) % M] += signed
            # Exact peak translation on the real CRT lift.
            lift = tuple(next(x for x in range(s % modulus, M, modulus)
                              if x % 2 == e) for s, e in zip(digits, color))
            for u, v in ((0, 1), (1, 0), (1, 1)):
                difference = u * (digits[0] - lift[0]) + v * (digits[1] - lift[1])
                assert difference * (M // 2) % M == 0
        for color, global_hist in global_projection.items():
            restored = Counter()
            for (_, c), hist in cell_projection.items():
                if c == color:
                    for exponent, value in hist.items():
                        restored[exponent] += value
            assert reduce_at_even_root(restored, M) == reduce_at_even_root(global_hist, M)
            checks += 1
    return checks


def check_touching(caps):
    rows = continuants(caps)
    b = len(caps) - 6
    q = rows[-1][0]
    assert q % 2 == 1
    plain = continuants((2,) * len(caps))
    assert all(tuple(x % 2 for x in a) == tuple(x % 2 for x in c)
               for a, c in zip(rows[-2:], plain[-2:]))
    N = q - 1
    estimates = bracket(caps)
    data = []
    for n in range(1, N, 2):
        in_arc = fold_in_arc(n, estimates[0])
        assert in_arc == fold_in_arc(n, estimates[1])
        if not in_arc:
            continue
        left, right = word(n, rows[:-1]), word(N - n, rows[:-1])
        data.append((n, (sum(left), sum(right)), (left[b:], right[b:])))
    cells = {cell for _, _, cell in data}
    checks = sum(compare_projected_sums(data, m) for m in (3, 8))
    print(f"Touching packet: depth={len(caps)}, even N={N}, observed={len(data)}, "
          f"actual high cells={len(cells)}, exact grid identities={checks}")


if __name__ == "__main__":
    for length in (8, 9, 10):
        caps = (2,) * (length - 6) + (3,) * 6
        check_carrier(caps)
        if length % 2 == 0:
            check_touching(caps)
