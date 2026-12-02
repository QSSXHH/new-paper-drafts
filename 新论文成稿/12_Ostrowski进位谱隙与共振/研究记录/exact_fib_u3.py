"""Exact U^3^8 for the Fibonacci diagonal mod-2 character on the circle.

From the repository root (PowerShell), run
  python -I '新论文成稿/12_Ostrowski进位谱隙与共振/研究记录/exact_fib_u3.py' 4 5 6 7

Requires only the Python standard library. A field element is stored as
(a, b) for a + b*alpha, alpha=(sqrt(5)-1)/2. Geometry uses integer pairs
with a common scale, with no floating-point comparisons. An optional
--reflection A B D sets u=(A+B*alpha)/D modulo 1.
"""

import argparse
from bisect import bisect_right
from decimal import Decimal, localcontext
from functools import cmp_to_key, lru_cache
from heapq import merge
from math import gcd


ZERO = (0, 0)
ONE = (1, 0)
ALPHA = (0, 1)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def sub(x, y):
    return x[0] - y[0], x[1] - y[1]


def scale(x, n):
    return x[0] * n, x[1] * n


def mul(x, y):
    return x[0] * y[0] + x[1] * y[1], x[0] * y[1] + x[1] * y[0] - x[1] * y[1]


def sign(x):
    # The sign equals that of (2*a-b) + b*sqrt(5).
    a, b = x
    rational_part = 2 * a - b
    if rational_part >= 0 and b >= 0:
        return int(rational_part != 0 or b != 0)
    if rational_part <= 0 and b <= 0:
        return -1
    if rational_part * rational_part > 5 * b * b:
        return 1 if rational_part > 0 else -1
    return 1 if b > 0 else -1


def compare(x, y):
    return sign(sub(x, y))


order = cmp_to_key(compare)


def div_exact(x, y):
    """Divide in the ring when the quotient is known to be integral."""
    a, b = y
    conjugate = (a - b, -b)
    norm = a * a - a * b - b * b
    numerator = mul(x, conjugate)
    if not norm or numerator[0] % norm or numerator[1] % norm:
        raise ArithmeticError("A scaled vertex fell outside Z[alpha]")
    return numerator[0] // norm, numerator[1] // norm


def wrap(x, period):
    while sign(x) < 0:
        x = add(x, period)
    while compare(x, period) >= 0:
        x = sub(x, period)
    return x


def low_digit_intervals(k):
    """Return (left, right, sign) for the canonical low k digits."""
    denominators = [1, 1]
    for i in range(2, k + 1):
        denominators.append(denominators[-1] + denominators[-2])
    errors = [ALPHA]
    for i in range(1, k + 1):
        errors.append(mul(errors[-1], ALPHA))

    intervals = []
    for value in range(denominators[k]):
        remainder = value
        digits = [0] * k
        for i in range(k - 1, -1, -1):
            digits[i], remainder = divmod(remainder, denominators[i])
        assert remainder == 0 and digits[0] == 0
        assert all(digit <= 1 for digit in digits)
        assert not any(x and y for x, y in zip(digits, digits[1:]))

        center = ALPHA
        for i, digit in enumerate(digits):
            if digit:
                center = add(center, scale(errors[i], (-1) ** i))
        long_end = sub(errors[k - 1], scale(errors[k], digits[-1]))
        if k % 2:
            left, right = sub(center, long_end), add(center, errors[k])
        else:
            left, right = sub(center, errors[k]), add(center, long_end)
        intervals.append((left, right, (-1) ** sum(digits)))

    intervals.sort(key=lambda interval: order(interval[0]))
    assert intervals[0][0] == ZERO and intervals[-1][1] == ONE
    assert all(compare(left, right) < 0 for left, right, _ in intervals)
    assert all(previous[1] == following[0] for previous, following in zip(intervals, intervals[1:]))
    return denominators[k], intervals


def reflection_sign(k, u, denominator):
    """Construct the right-limit sign at zero and the actual jumps."""
    q, intervals = low_digit_intervals(k)
    period = (denominator, 0)
    period2 = scale(period, 2)
    u = wrap(u, period)

    low_cuts = [scale(left, denominator) for left, _, _ in intervals]
    low_cuts2 = [order(scale(cut, 2)) for cut in low_cuts]
    cuts = sorted(
        {ZERO, period, *low_cuts, *(wrap(sub(u, cut), period) for cut in low_cuts)},
        key=order,
    )

    def low_sign_at_scaled2(t):
        return intervals[bisect_right(low_cuts2, order(t)) - 1][2]

    signs = []
    for left, right in zip(cuts, cuts[1:]):
        middle2 = add(left, right)
        reflected2 = wrap(sub(scale(u, 2), middle2), period2)
        signs.append(low_sign_at_scaled2(middle2) * low_sign_at_scaled2(reflected2))
    jumps = [
        cut for i, cut in enumerate(cuts[:-1])
        if signs[i - 1] != signs[i]
    ]
    return q, signs[0], jumps


def inner_correlation(start_sign, jumps, period):
    """Return a cached evaluator of the inner integral in doubled units."""
    jumps2 = [scale(jump, 2) for jump in jumps]
    positive_jumps = [order(jump) for jump in jumps2 if jump != ZERO]
    period2 = scale(period, 2)

    @lru_cache(maxsize=None)
    def shifted_jumps(shift):
        phase = start_sign * (-1) ** bisect_right(positive_jumps, order(shift))
        lower_events, higher_events = [], []
        for jump in jumps2:
            event = sub(jump, shift)
            direction = sign(event)
            if direction < 0:
                higher_events.append(add(event, period2))
            elif direction > 0:
                lower_events.append(event)
        return phase, lower_events + higher_events

    @lru_cache(maxsize=None)
    def evaluate_folded(h, v):
        current_sign = 1
        streams = []
        for shift in (ZERO, h, v, wrap(add(h, v), period2)):
            phase, events = shifted_jumps(shift)
            current_sign *= phase
            streams.append(events)

        integral = ZERO
        point = ZERO
        for event in merge(*streams, key=order):
            integral = add(integral, scale(sub(event, point), current_sign))
            current_sign = -current_sign
            point = event
        return add(integral, scale(sub(period2, point), current_sign))

    def evaluate(h, v):
        # For real f, translating t proves J(-h,v)=J(h,v)=J(h,-v).
        # Interchanging h,v also preserves J.
        h = min((h, sub(period2, h)), key=order)
        v = min((v, sub(period2, v)), key=order)
        if compare(h, v) > 0:
            h, v = v, h
        return evaluate_folded(h, v)

    return evaluate, evaluate_folded.cache_info


def line_value(point, slope, level):
    h, v = point
    return sub(add(h, scale(v, slope)), scale(level, 2))


def clip_polygon(vertices, values, side):
    """Cut by one closed half-plane, using exact doubled intersections."""
    output = []

    def append(point):
        if not output or output[-1] != point:
            output.append(point)

    for i, first in enumerate(vertices):
        j = (i + 1) % len(vertices)
        second = vertices[j]
        a, b = values[i], values[j]
        if side * sign(a) >= 0:
            append(first)
        if sign(a) * sign(b) < 0:
            intersection = tuple(
                add(x, div_exact(mul(a, sub(y, x)), sub(a, b)))
                for x, y in zip(first, second)
            )
            append(intersection)
    if output[0] == output[-1]:
        output.pop()
    assert len(output) >= 3
    return output


def split_polygons(polygons, slope, level):
    for polygon in polygons:
        values = [line_value(point, slope, level) for point in polygon]
        signs = [sign(value) for value in values]
        if min(signs) < 0 < max(signs):
            yield clip_polygon(polygon, values, 1)
            yield clip_polygon(polygon, values, -1)
        else:
            yield polygon


def cross(first, second):
    return sub(mul(first[0], second[1]), mul(first[1], second[0]))


def subtract_points(first, second):
    return sub(first[0], second[0]), sub(first[1], second[1])


def integrate(k, u, denominator):
    period = (denominator, 0)
    q, start_sign, jumps = reflection_sign(k, u, denominator)
    # Include zero to capture changes in the order of translated cuts at the
    # chosen circle seam, even if the observed function has no jump there.
    cuts = set(jumps) | {ZERO}
    differences = {wrap(sub(x, y), period) for x in cuts for y in cuts}
    grid = sorted(differences | {period}, key=order)
    plus = sorted(differences | {add(d, period) for d in differences}, key=order)
    minus = sorted(differences | {sub(d, period) for d in differences}, key=order)
    plus_keys, minus_keys = list(map(order, plus)), list(map(order, minus))
    inner, cache_info = inner_correlation(start_sign, jumps, period)

    integral_numerator = ZERO
    total_doubled_area = ZERO
    polygons_checked = 0
    triangles_checked = 0
    for h0, h1 in zip(grid, grid[1:]):
        for v0, v1 in zip(grid, grid[1:]):
            polygon = [(scale(h, 2), scale(v, 2))
                       for h, v in ((h0, v0), (h1, v0), (h1, v1), (h0, v1))]
            polygons = [polygon]
            lower = bisect_right(plus_keys, order(add(h0, v0)))
            upper = bisect_right(plus_keys, order(add(h1, v1)))
            for level in plus[lower:upper]:
                polygons = list(split_polygons(polygons, 1, level))
            lower = bisect_right(minus_keys, order(sub(h0, v1)))
            upper = bisect_right(minus_keys, order(sub(h1, v0)))
            for level in minus[lower:upper]:
                polygons = list(split_polygons(polygons, -1, level))

            for polygon in polygons:
                polygons_checked += 1
                corner_values = [inner(*point) for point in polygon]
                for i in range(1, len(polygon) - 1):
                    twice_area = cross(
                        subtract_points(polygon[i], polygon[0]),
                        subtract_points(polygon[i + 1], polygon[0]),
                    )
                    if twice_area == ZERO:
                        continue
                    assert sign(twice_area) > 0
                    total_doubled_area = add(total_doubled_area, twice_area)
                    triangles_checked += 1
                    a, b, c = corner_values[0], corner_values[i], corner_values[i + 1]
                    quadratic = ZERO
                    for x, y in ((a, a), (b, b), (c, c), (a, b), (a, c), (b, c)):
                        quadratic = add(quadratic, mul(x, y))
                    integral_numerator = add(integral_numerator, mul(twice_area, quadratic))

    # Both displacement coordinates and the inner integral are scaled by
    # 2D. Twice-area times the six quadratic monomials divides by 12(2D)^4.
    assert total_doubled_area == (2 * (2 * denominator) ** 2, 0)
    output_denominator = 12 * (2 * denominator) ** 4
    common = gcd(gcd(*integral_numerator), output_denominator)
    numerator = tuple(x // common for x in integral_numerator)
    output_denominator //= common
    assert sign(numerator) >= 0 and compare(numerator, (output_denominator, 0)) <= 0
    return q, len(jumps), polygons_checked, triangles_checked, cache_info().currsize, numerator, output_denominator


def decimal_value(numerator, denominator):
    with localcontext() as context:
        context.prec = 60
        alpha = (Decimal(5).sqrt() - 1) / 2
        return (Decimal(numerator[0]) + numerator[1] * alpha) / denominator


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("k", type=int, nargs="*", default=[4, 5, 6, 7])
    parser.add_argument("--reflection", type=int, nargs=3, metavar=("A", "B", "D"), default=[0, 0, 1])
    args = parser.parse_args()
    a, b, denominator = args.reflection
    if denominator < 1 or any(k < 1 for k in args.k):
        parser.error("each k and the reflection denominator must be positive")

    values = {}
    for k in args.k:
        q, jumps, polygons, triangles, vertices, numerator, divisor = integrate(k, (a, b), denominator)
        values[k] = (numerator, divisor)
        print(f"k={k} q={q} jumps={jumps} polygons={polygons} triangles={triangles} folded_vertices={vertices}"
              f" exact=({numerator[0]}{numerator[1]:+d}*alpha)/{divisor}"
              f" decimal={decimal_value(numerator, divisor):.15f}", flush=True)

    for k, (numerator, divisor) in sorted(values.items()):
        if k + 2 in values:
            later, later_divisor = values[k + 2]
            ratio = decimal_value(later, later_divisor) / decimal_value(numerator, divisor)
            margin = sub(scale(numerator, 99 * later_divisor), scale(later, 100 * divisor))
            print(f"V_{k + 2}/V_{k}={ratio:.12f}  V_{k + 2}<=0.99*V_{k}: {sign(margin) >= 0}")


if __name__ == "__main__":
    main()

