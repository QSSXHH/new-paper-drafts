"""Exact replay for the growing-intrinsic-modulus group geometry."""

from collections import Counter
from fractions import Fraction
from functools import cmp_to_key
from math import gcd
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
GEOMETRY_PATH = HERE / "chen_critical_colour_heat_check.py"
if not GEOMETRY_PATH.is_file():
    GEOMETRY_PATH = (
        HERE.parents[1] / "新论文成稿" / "12_Ostrowski进位谱隙与共振"
        / "计算机检验" / GEOMETRY_PATH.name
    )
GEOMETRY = run_path(str(GEOMETRY_PATH))
DefectTiles = GEOMETRY["DefectTiles"]
EventuallyPeriodic = GEOMETRY["EventuallyPeriodic"]
integer, plus, minus, scale, multiply = (
    GEOMETRY[name] for name in ("integer", "plus", "minus", "scale", "multiply")
)
exact_sum_law = GEOMETRY["exact_sum_law"]


def mean_and_variance(law, radical):
    mean = integer(0)
    second = integer(0)
    for label, probability in law.items():
        mean = plus(mean, scale(probability, label))
        second = plus(second, scale(probability, label**2))
    return mean, minus(second, multiply(mean, mean, radical))


def row_for_ones(length):
    # H_{a-1}=H_a=1. The terminal cap is one.
    previous = current = 1
    for _ in range(length - 1):
        previous, current = current, current + previous
    return -previous, current - 1


def check_one_group(h, length, counts):
    prefix = (h,) * 5
    word = (1,) * length
    a = len(prefix)
    b = a + length - 1
    alpha = EventuallyPeriodic(prefix + word, (h,))
    tiles = [DefectTiles(alpha, t, 1) for t in range(a, b + 1)]
    last = tiles[-1]
    q, qp = last.q, last.qp
    target = -q - qp - 1
    law = exact_sum_law(tiles, target)
    row = row_for_ones(length)
    assert gcd(*row) == 1
    rho = scale(last.eq, (-1)**b * q)
    if length == 4:
        assert row == (-3, 4)
        first, second = sorted(law)
        assert second == first + 1
        probability = scale(last.eq, (-1)**b * alpha.q[a - 1])
        assert law[second] == probability
        assert last.compare(probability, integer(Fraction(1, h))) < 0
        counts["four_one_exact_bernoulli"] += 1
    else:
        assert length == 7 and row == (-13, 20)
        u = Fraction(qp, q)
        w, s, v = (Fraction(alpha.q[b - k], q) for k in (2, 3, 4))
        assert u - w == s >= Fraction(1, 8)
        assert w - s == v >= Fraction(1, 16)
        assert s - v >= Fraction(1, 32)
        first_coordinate_span = plus(scale(rho, 1 + u - s), integer(Fraction(1, 100)))
        assert last.compare(first_coordinate_span, integer(Fraction(49, 50))) < 0
        _, variance = mean_and_variance(law, alpha.rad)
        assert last.compare(variance, integer(Fraction(1, 10))) > 0
        counts["seven_one_positive_variance_no_wrap"] += 1


def check_physical_targets(h, counts):
    prefix_length = 17
    groups = 6
    gap = 9
    prefix = [h] * prefix_length
    ends = []
    for group in range(groups):
        if group:
            prefix.extend([h] * gap)
        prefix.extend([1] * 4)
        ends.append(len(prefix) - 1)
    b0 = len(prefix) + 16
    prefix.extend([h] * 40)
    alpha = EventuallyPeriodic(tuple(prefix), (h,), depth=len(prefix) + 2)
    target = 2 * alpha.q[b0] - 1 - sum(alpha.q[b] + alpha.q[b - 1] for b in ends)
    target += target % 2
    assert target % 2 == 0
    assert alpha.q[b0] <= target < alpha.q[b0 + 1]
    for b in ends:
        tile = DefectTiles(alpha, b, 1)
        q = alpha.q[b]
        shift = alpha.q[b] + alpha.q[b - 1] + 1
        key = cmp_to_key(tile.compare)
        for x in tile.point(target + shift, 0):
            distance = min((x, minus(integer(1), x)), key=key)
            assert tile.compare(distance, integer(Fraction(1, h**6))) < 0
            theoretical = Fraction(q, alpha.q[b0]) + Fraction(1, q)
            theoretical += sum(
                Fraction(min(q, alpha.q[other]), max(q, alpha.q[other]))
                for other in ends if other != b
            )
            assert tile.compare(distance, integer(4 * theoretical)) <= 0
            counts["synchronized_exact_even_target_coordinates"] += 1


def main():
    counts = Counter()
    for h in (4, 11, 31, 101):
        check_one_group(h, 4, counts)
        check_one_group(h, 7, counts)
        check_physical_targets(h, counts)
    for name, count in sorted(counts.items()):
        print(f"{name}: {count}")
    print("All checks use exact continuants and quadratic algebra.")


if __name__ == "__main__":
    main()
