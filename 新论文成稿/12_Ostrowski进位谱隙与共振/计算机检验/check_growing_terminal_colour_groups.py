"""Exact digit-jump and all-centre rectangle checks for growing groups."""

from collections import Counter
from fractions import Fraction
from itertools import product
from random import Random


def continuants(caps):
    q, p = [1], [0]
    older_q, older_p = 0, 1
    for cap in caps:
        q.append(cap * q[-1] + older_q)
        p.append(cap * p[-1] + older_p)
        older_q, older_p = q[-2], p[-2]
    return q, p


def digits(value, caps, q, depth):
    word = [0] * depth
    for i in reversed(range(depth)):
        word[i], value = divmod(value, q[i])
    assert value == 0 and word[0] < caps[0]
    for i in range(1, depth):
        assert word[i] <= caps[i]
        if word[i] == caps[i]:
            assert word[i - 1] == 0
    return word


def original_colour(value, start, last, caps, q, p, g):
    word = digits(value, caps, q, last)
    low_q = low_p = colour = 0
    for i in range(last + 1):
        if i >= start:
            colour += caps[i] * (-1)**(i - 1) * (p[i] * low_q - q[i] * low_p)
        if i < last:
            low_q += word[i] * q[i]
            low_p += word[i] * p[i]
    assert low_q == value
    deep_label = tuple((-1)**last * (p[i] * low_q - q[i] * low_p)
                       for i in (last, last - 1))
    return colour % g, deep_label, word


def check_jumps(caps, start, g, generator, counts):
    q, p = continuants(caps)
    last = len(caps) - 1
    h = {start - 1: 1, start: 1}
    for i in range(start, last):
        h[i + 1] = (caps[i] * h[i] + h[i - 1]) % g
    a, b, c = caps[-3:]
    row = 1 - c - h[last - 1], h[last] - 1
    for j, expected in enumerate((c, c - b, c - b + a), start=1):
        lo = q[last] - q[last - j + 1]
        hi = q[last] - q[last - j]
        assert lo < hi
        sample = {lo, hi - 1, (lo + hi) // 2}
        sample.update(generator.randrange(lo, hi) for _ in range(8))
        outside_shift = row[0] + (row[1] if j > 1 else 0)
        for value in sorted(sample):
            returned = value + q[last - 1] - (q[last] if j > 1 else 0)
            zero_sheet_phases = []
            for point in (value, returned):
                colour, label, word = original_colour(point, start, last, caps, q, p, g)
                branch = (colour - sum(x * y for x, y in zip(row, label))) % g
                assert branch == sum((1 - h[i]) * word[i] for i in range(start, last)) % g
                zero_sheet_phases.append(branch)
                counts["exact_depth_colour_checks"] += 1
            inside, returned_colour = zero_sheet_phases
            assert (returned_colour - inside - outside_shift - expected) % g == 0
            counts["exact_bottom_jump_checks"] += 1
    counts["groups_with_exact_jump_checks"] += 1


def interval_overlap(first, second, centre):
    lo = max(first[0], centre - second[1])
    hi = min(first[1], centre - second[0])
    return max(0, hi - lo)


def rectangle_area(rectangle):
    (x0, x1), (y0, y1) = rectangle
    return (x1 - x0) * (y1 - y0)


def support_term(first, second, shift, height, x_cuts, y_cuts):
    for axis, limit in enumerate((1, height)):
        lo = shift[axis] + first[axis][0] + second[axis][0]
        hi = shift[axis] + first[axis][1] + second[axis][1]
        if lo >= limit or hi <= 0:
            return None
    for axis, limit, cuts in ((0, 1, x_cuts), (1, height, y_cuts)):
        for left, right in product(first[axis], second[axis]):
            cut = shift[axis] + left + right
            if 0 < cut < limit:
                cuts.add(cut)
    return first, second, shift


def all_centre_gap(cap_bound, a, b, old_ratio, error_ratio, counts):
    """Exact minimum on an entire target rectangle containing a torus section."""
    m = cap_bound + 2
    eta, d = Fraction(1, 100 * m), Fraction(1, 1000 * m**2)
    t = 1 / (a + old_ratio)
    u = 1 / (b + t)
    r = error_ratio / (1 + u * error_ratio)
    slab_height = 1 + (1 - u) * r
    d1 = 1 - u * r
    h, w, s = 1 - u, u * t, u * t * old_ratio
    vertical = -eta, Fraction(0)
    long_rectangle = ((Fraction(0), h), vertical)
    right_rectangle = ((1 - w, Fraction(1)), vertical)
    forced_rectangle = ((1 - w, 1 - s), vertical)
    forced = (long_rectangle, forced_rectangle)
    allowed = (long_rectangle, right_rectangle)
    total = sum(rectangle_area(rectangle) for rectangle in forced)
    x_cuts, y_cuts = {Fraction(0), Fraction(1)}, {Fraction(0), slab_height}
    terms = []
    for i, j in product(range(-8, 9), repeat=2):
        # Integer shift in physical coordinates, converted to (X,V).
        shift = i * u - j, i * d1 + j * r
        for first, second in product(forced, allowed):
            term = support_term(first, second, shift, slab_height, x_cuts, y_cuts)
            if term is not None:
                terms.append(term)
    # All overlap lengths are piecewise affine on the respective cuts.
    # The combined area is bilinear on each grid box and attains extrema at vertices.
    witnesses = []
    for x, y in product(sorted(x_cuts), sorted(y_cuts)):
        covered = sum(interval_overlap(first[0], second[0], x - shift[0])
                      * interval_overlap(first[1], second[1], y - shift[1])
                      for first, second, shift in terms)
        witnesses.append(total - covered)
    minimum = min(witnesses)
    assert minimum >= d * d
    counts["exact_all_centre_geometry_shapes"] += 1
    counts["exact_bilinear_grid_vertices"] += len(witnesses)
    return minimum / (d * d)


def main():
    counts = Counter()
    generator = Random(20261202)
    max_depth = 0
    margins = []
    for g in (2, 3, 4, 6, 9):
        cap_bound = g + 1
        for length, terminal in product((3, 4, 9, 33, 129, 513), ((1, g + 1, 1), (2, 2, 3))):
            start = 3
            prefix = (2, 1, 2)
            older = tuple(generator.randint(1, cap_bound) for _ in range(length - 3))
            caps = prefix + older + terminal
            check_jumps(caps, start, g, generator, counts)
            max_depth = max(max_depth, length)
        for a, b in ((1, g + 1), (g - 1, 2 * g - 1)):
            bound = max(cap_bound, b)
            m = bound + 2
            for old_ratio, error_ratio in product(
                (Fraction(1, m), Fraction(1, 2), Fraction(m - 1, m)),
                (Fraction(1, m), Fraction(m - 1, m)),
            ):
                margins.append(all_centre_gap(bound, a, b, old_ratio, error_ratio, counts))
        print(f"g={g}: long-word jumps and exact all-centre rectangle bounds passed.")
    print(f"maximum_group_cap_count = {max_depth}")
    print(f"min_exact_geometry_margin_over_required_d_squared >= {int(min(margins))}")
    for label, count in sorted(counts.items()):
        print(f"{label} = {count}")


if __name__ == "__main__":
    main()
