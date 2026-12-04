"""Exact cylinder law, reflection centre and synchronous near-centre examples."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cmp_to_key, reduce
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path


here = Path(__file__).resolve().parent
single = run_path(str(here / "check_single_middle_cap_colour.py"), run_name="single_site")
separated = run_path(str(here / "check_separated_middle_cap_colours.py"), run_name="two_sites")
DefectTiles = single["DefectTiles"]
EventuallyPeriodic = single["EventuallyPeriodic"]
convolution = separated["convolution"]
integer, plus, minus = (single[key] for key in ("integer", "plus", "minus"))
multiply, scale, floor = (single[key] for key in ("multiply", "scale", "floor"))
sign = single["sign"]


def cylinder_weights(tile, target, sheet_sum):
    s = tile.det
    u = F(tile.qp, tile.q)
    e, ep = scale(tile.eq, s), scale(tile.ep, -s)
    r = scale(e, tile.q)
    ur = scale(r, u)
    d = plus(r, scale(e, F(1, 2))), minus(ur, scale(ep, F(1, 2)))
    y = tuple(plus(scale(z, s), scale(shift, 2))
              for z, shift in zip(tile.point(target, sheet_sum), d))
    rect = (
        ((integer(0), integer(u)), (integer(0), plus(integer(1), scale(r, 1 - u)))),
        ((integer(u), integer(1)), (integer(0), minus(integer(1), ur))),
    )
    result = defaultdict(lambda: integer(0))
    bound = 2 * tile.g + 8
    for t, vertical in product(range(-bound, bound + 1), repeat=2):
        z0, z1 = minus(y[0], integer(t)), minus(y[1], integer(vertical))
        pivot_x = minus(scale(z0, u), z1)
        pivot_v = minus(z0, multiply(r, pivot_x, tile.alpha.rad))
        for first, second in product(rect, repeat=2):
            width = tile.overlap_width(first[0], second[0], pivot_x)
            if width == integer(0):
                continue
            height = tile.overlap_width(first[1], second[1], pivot_v)
            if height != integer(0):
                result[t] = plus(result[t], multiply(width, height, tile.alpha.rad))
    assert sum(x[0] for x in result.values()) == 1
    assert sum(x[1] for x in result.values()) == 0
    assert all(sign(x, tile.alpha.rad) > 0 for x in result.values())
    assert max(result) - min(result) <= 3
    return result


def cylinder_colour(tile, weights):
    g = tile.g
    cap = tile.alpha.caps[tile.a]
    step = gcd(g, cap)
    m = g // step
    law = defaultdict(lambda: integer(0))
    for first in range(0, g, step):
        for t, weight in weights.items():
            second = (-cap * t - first) % g
            law[first, second] = plus(law[first, second], scale(weight, F(1, m)))
    return law


def check_cylinder(caps, period, site, g, counts):
    alpha = EventuallyPeriodic(caps, period)
    tile = DefectTiles(alpha, site, g)
    m = g // gcd(g, alpha.caps[site])
    assert m > 1
    for target in (-tile.q - 1, 0, tile.q + 1, 2 * tile.q + 2):
        for sheets in (0, 1, g - 1):
            weights = cylinder_weights(tile, target, sheets)
            cylinder = cylinder_colour(tile, weights)
            tiled = tile.exact_colour_law(target, sheets)
            assert all(cylinder[colour] == tiled[colour] for colour in tile.translate)
            counts["cylinder formulas matched the original exact area law"] += 1
            if target < 0:
                assert len(weights) == 1 and len(cylinder) == len(tiled) == g**2
                masses = sorted(v for v in cylinder.values() if v != integer(0))
                assert masses == [integer(F(1, m))] * m
                counts["exact formal reflection centres"] += 1
            else:
                low = min(weights)
                assert reduce(gcd, (value - low for value in weights)) == 1
                assert any(value + 1 in weights for value in weights)
                counts["physical targets with adjacent positive carries"] += 1


def norm_torus(tile, value):
    x = tile.mod(value, 1)
    return min(x, minus(integer(1), x), key=cmp_to_key(tile.compare))


def check_synchronous_near_centres():
    caps, denominators = [], [1]
    old = 0

    def append(cap):
        nonlocal old
        caps.append(cap)
        last = denominators[-1]
        denominators.append(cap * last + old)
        old = last

    append(1)
    for _ in range(60):
        append(2)
    sites = []
    for index in range(5):
        if denominators[-1] % 2 == 0:
            append(2)
        assert denominators[-1] % 2
        sites.append(len(caps))
        append(1)
        if index < 4:
            for _ in range(24):
                append(2)
    for _ in range(60):
        append(2)
    end = len(caps)
    append(2)
    alpha = EventuallyPeriodic(tuple(caps), (2,), len(caps) + 2)
    target = 2 * alpha.q[end] - 1 - sum(alpha.q[a] for a in sites)
    assert target % 2 == 0 and alpha.q[end] < target < alpha.q[end + 1]
    sheet_sum = sum(floor(scale(alpha.value, n + 1), alpha.rad) % 2 for n in (1, target - 1))
    cumulative = {(0, 0): integer(1)}
    total_distance = integer(0)
    for a in sites:
        tile = DefectTiles(alpha, a, 2)
        q = alpha.q[a]
        centred_phase = scale(alpha.value, target + q + 1)
        distance = max(norm_torus(tile, scale(centred_phase, q)),
                       norm_torus(tile, scale(centred_phase, alpha.q[a - 1])),
                       key=cmp_to_key(tile.compare))
        total_distance = plus(total_distance, distance)
        cumulative = convolution(cumulative, tile.exact_colour_law(target, sheet_sum),
                                 2, alpha.rad)
    small_coset = min(plus(cumulative[0, 0], cumulative[1, 1]),
                      plus(cumulative[0, 1], cumulative[1, 0]), key=cmp_to_key(tile.compare))
    assert sign(minus(integer(F(1, 10**6)), total_distance), alpha.rad) > 0
    assert sign(minus(integer(F(1, 10**6)), small_coset), alpha.rad) > 0
    print("Even target with five separated sites:", tuple(sites))
    print("Sum of exact centre distances and opposite coset mass both below 10^-6.")


def main():
    counts = Counter()
    check_cylinder((1, 2, 1, 1), (2,), 2, 2, counts)
    check_cylinder((1, 3, 3, 2, 3, 6), (3,), 3, 3, counts)
    check_cylinder((2, 1, 4, 4, 2, 4), (4,), 4, 4, counts)
    check_cylinder((1, 4, 4, 3, 4), (2,), 3, 6, counts)
    check_synchronous_near_centres()
    for label, count in counts.items():
        assert count > 0
        print(f"{label}: {count}")
    print("Exact one-site Fourier geometry and near-centre product checks passed.")


if __name__ == "__main__":
    main()
