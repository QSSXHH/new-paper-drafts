#!/usr/bin/env python3
"""Replay true low-word cuts, lifted lengths, and the zero angular carrier."""

from bisect import bisect_right
from fractions import Fraction


def convergents(caps):
    p, q = [0], [1]
    previous_p, previous_q = 1, 0
    for cap in caps:
        previous_p, next_p = p[-1], cap * p[-1] + previous_p
        previous_q, next_q = q[-1], cap * q[-1] + previous_q
        p.append(next_p)
        q.append(next_q)
    return p, q


def word(n, caps, q, depth):
    digits = [0] * depth
    for i in range(depth - 1, -1, -1):
        digits[i], n = divmod(n, q[i])
    assert n == 0 and digits[0] < caps[0]
    assert all(
        digit < caps[i] or (digit == caps[i] and digits[i - 1] == 0)
        for i, digit in enumerate(digits[1:], 1)
    )
    return tuple(digits)


def frac(x):
    return x % 1


def true_cylinders(alpha, caps, p, q, depth):
    sign = (-1) ** depth
    current = sign * (q[depth] * alpha - p[depth])
    previous = -sign * (q[depth - 1] * alpha - p[depth - 1])
    cells = []
    for value in range(q[depth]):
        digits = word(value, caps, q, depth)
        centre = (value + 1) * alpha - sum(d * p[i] for i, d in enumerate(digits))
        ends = (
            centre - sign * current,
            centre + sign * (previous - bool(digits[-1]) * current),
        )
        cells.append((*sorted(ends), digits))
    cells.sort()
    assert cells[0][0] == 0 and cells[-1][1] == 1
    assert all(left < right for left, right, _ in cells)
    assert all(a[1] == b[0] for a, b in zip(cells, cells[1:]))
    return cells


def evaluate(cells, x):
    index = bisect_right(cells, x, key=lambda cell: cell[0]) - 1
    left, right, label = cells[index]
    assert left <= x < right
    return label


def paired_cylinders(cells, reflected_origin):
    cuts = {Fraction(0), Fraction(1)}
    for left, _, _ in cells:
        cuts.update((left, frac(reflected_origin - left)))
    ordered_cuts = sorted(cuts)
    output = []
    for left, right in zip(ordered_cuts, ordered_cuts[1:]):
        x = (left + right) / 2
        label = evaluate(cells, x), evaluate(cells, frac(reflected_origin - x))
        output.append((left, right, label))
    return output


def clip(parent, children, crop):
    start, stop, _ = parent
    if crop:
        width = stop - start
        start += width / 11
        stop -= 2 * width / 13
    pieces = [
        (max(start, left), min(stop, right), label)
        for left, right, label in children
        if max(start, left) < min(stop, right)
    ]
    assert sum(right - left for left, right, _ in pieces) == stop - start
    return start, stop, pieces


def angle_geometry(alpha, caps, p, q, target):
    depth = len(caps)
    low_depth = 4
    pairs = [
        (word(n, caps, q, depth), word(target - n, caps, q, depth))
        for n in range(target + 1)
    ]
    ordinary = [frac((n + 1) * alpha) for n in range(target + 1)]
    origin = frac((target + 2) * alpha)
    parents = paired_cylinders(true_cylinders(alpha, caps, p, q, 2), origin)
    children = paired_cylinders(true_cylinders(alpha, caps, p, q, low_depth), origin)
    for n, x in enumerate(ordinary):
        assert frac(origin - x) == ordinary[target - n]
        assert evaluate(children, x) == tuple(d[:low_depth] for d in pairs[n])

    cuts_checked = sheets_checked = physical_samples = 0
    geometry_signature = []
    for index, parent in enumerate(parents):
        left, right, pieces = clip(parent, children, crop=index % 2 == 0)
        step_values = [
            3 * sum(label[0][2:]) ** 2 - 5 * sum(label[1][2:]) + index - 2
            for _, _, label in pieces
        ]
        full_l1 = sum(
            abs(value) * (hi - lo)
            for value, (lo, hi, _) in zip(step_values, pieces)
        )
        full_mean = sum(
            value * (hi - lo) for value, (lo, hi, _) in zip(step_values, pieces)
        )
        test_bound = max(map(abs, step_values))
        cuts_checked += len(pieces)
        geometry_signature.append((parent[2], tuple(label for _, _, label in pieces)))
        for h, g in ((1, 1), (2, 6), (3, 6), (4, 12), (5, 10), (9, 27)):
            lengths = []
            moment = zeros = 0
            for sheet in range(h):
                lifted = [((lo + sheet) / h, (hi + sheet) / h, label) for lo, hi, label in pieces]
                width = sum(hi - lo for lo, hi, _ in lifted)
                assert width == (right - left) / h
                lengths.append(width)
                moment += sum(
                    abs(value) * (hi - lo)
                    for value, (lo, hi, _) in zip(step_values, lifted)
                )
                zeros += sum(
                    value * (hi - lo)
                    for value, (lo, hi, _) in zip(step_values, lifted)
                )
                sheets_checked += 1
            assert sum(lengths) == right - left
            assert moment == full_l1 <= test_bound * (right - left)
            assert zeros == full_mean
            for n, x in enumerate(ordinary):
                if not left <= x < right:
                    continue
                theta = frac((n + 1) * alpha / h)
                sheet = (h * theta) // 1
                assert h * theta - sheet == x
                local = [((lo + sheet) / h, (hi + sheet) / h, label) for lo, hi, label in pieces]
                assert evaluate(local, theta) == evaluate(pieces, x)
                if n + g <= target:
                    assert frac(theta + (g // h) * alpha) == frac((n + g + 1) * alpha / h)
                    assert (n + g) % h == n % h
                physical_samples += 1
    return (cuts_checked, sheets_checked, physical_samples), geometry_signature


def cyclic_polynomial_zero_carrier():
    # At M-th roots, use rational coefficient vectors modulo X^M-1.
    # The independently accumulated continuous zero carrier uses a change of sign.
    m = 19
    h = 6
    carriers = ((-8, Fraction(5, 7)), (-2, Fraction(9, 4)), (0, Fraction(-2, 3)), (5, Fraction(1, 2)))
    total_grid = [Fraction(0)] * m
    total_coeff = [Fraction(0)] * m
    for sheet in range(h):
        values = [Fraction(((j // 4 + sheet) ** 2) % 11 - 5, 3) for j in range(m)]
        for j in range(m):
            for carrier, coefficient in carriers:
                total_grid[(j * carrier) % m] += values[j] * coefficient / (h * m)
        for carrier, coefficient in carriers:
            coefficient_index = -carrier
            for j, value in enumerate(values):
                total_coeff[(-j * coefficient_index) % m] += value * coefficient / (h * m)
    assert total_grid == total_coeff
    # An arithmetic class supplies one signed ordinary mass on the entire U.
    weights = [Fraction(i * i - 37, 5) for i in range(29) if i % h == 2]
    mass = sum(weights)
    assert mass != 0
    assert [sum(weight * x for weight in weights) for x in total_grid] == [mass * x for x in total_coeff]
    return h * len(carriers) * m


def exponent_ledger():
    static = Fraction(1, 100000 * 256)
    angular = static / 5
    lock = Fraction(1, 10**10)
    excluded = Fraction(1, 100000)
    assert lock < angular < static / 4
    assert static / 2 + (12 + 4) * excluded < 1
    for pure_exponent in (Fraction(1, 10**9), Fraction(1, 1000000), excluded):
        assert 1 - 15 * pure_exponent < 1 - 14 * pure_exponent
        assert static / 2 < 1 - 14 * pure_exponent
    return angular / lock


def main():
    profiles = ((2, 2, 2, 2, 2, 2, 2), (3, 1, 4, 2, 5, 2, 3), (1, 2, 5, 1, 4, 2, 4))
    totals = [0, 0, 0]
    target_count = 0
    for caps in profiles:
        p, q = convergents(caps + (2,) * 30)
        depth = len(caps)
        endpoints = Fraction(p[-2], q[-2]), Fraction(p[-1], q[-1])
        grid = q[depth]
        for target in (2 * (grid // 3), 2 * ((grid - 1) // 2)):
            low, high = (angle_geometry(alpha, caps, p, q, target) for alpha in endpoints)
            assert low == high
            for i, count in enumerate(low[0]):
                totals[i] += count
            target_count += 1
    print(f"{target_count} cap-word/target pairs bracketed by consecutive convergents")
    print(f"{totals[0]} true step cells, {totals[1]} lifted sheets, {totals[2]} physical samples")
    print(f"{cyclic_polynomial_zero_carrier()} rational zero-carrier summands checked")
    print(f"fixed-power angular/lock saving ratio: {exponent_ledger()}")


if __name__ == "__main__":
    main()
