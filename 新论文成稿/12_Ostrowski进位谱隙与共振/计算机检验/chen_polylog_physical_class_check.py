"""Exact scale, shared CRT, progression fibre, and central lattice replay."""

from collections import Counter
from fractions import Fraction
from itertools import groupby, product
from math import gcd, lcm
from pathlib import Path
from random import Random
from runpy import run_path


HERE = Path(__file__).resolve().parent
GEOMETRY = run_path(str(HERE / "check_single_middle_cap_colour.py"))


def arithmetic_margins():
    angular = Fraction(1, 10**10)
    early_haar = Fraction(6, 10**10)
    dyadic_minimum = Fraction(33199, 100000)
    old_unit, new_unit = Fraction(9998, 10000), Fraction(99981, 100000)
    old_nested, new_nested = Fraction(9, 100000), Fraction(8, 100000)
    # A finite margin for reindexing. The theorem only uses log_N G=o(1).
    scale_allowance = Fraction(1, 10**7)
    unit_haar = (1 - new_unit) * dyadic_minimum / 100000
    nested_haar = new_nested / 100000
    long_type_one_haar = (1 - old_unit) / 1000
    assert min(unit_haar, nested_haar, long_type_one_haar) > early_haar
    assert min(unit_haar / 6, nested_haar / 6) > angular
    assert dyadic_minimum * (new_unit - old_unit) > scale_allowance
    assert old_nested - new_nested > scale_allowance
    assert old_unit - Fraction(9995, 10000) > scale_allowance
    assert Fraction(499, 1000) + scale_allowance < Fraction(1, 2)
    assert Fraction(498, 1000) + scale_allowance < Fraction(1, 2)
    assert Fraction(998, 1000) + scale_allowance / Fraction(332, 1000) < new_unit * (1 - Fraction(1, 100000))
    assert Fraction(1, 100000) / 1280 > 2 * angular
    assert Fraction(3, 1) / min((1 - new_unit) / 100000, nested_haar) + 10 < 10**10
    print(f"unit Haar exponent = {unit_haar}; nested Haar exponent = {nested_haar}")
    print(f"unit angular exponent = {unit_haar / 6}; nested angular exponent = {nested_haar / 6}")
    print("Both Haar exponents exceed 6e-10. Both angular exponents exceed 1e-10.")


def join(a, d, b, e):
    common = gcd(d, e)
    if (b - a) % common:
        return None
    step = e // common
    addition = 0 if step == 1 else ((b - a) // common * pow(d // common, -1, step)) % step
    period = d * step
    return (a + d * addition) % period, period


def pick_unit(generator, modulus):
    while True:
        value = generator.randrange(1, modulus + 1)
        if gcd(value, modulus) == 1:
            return value


def shared_crt_checks(counts):
    generator = Random(20261202)
    for progression, _ in product((6, 12, 18, 30, 42, 108, 512, 729), range(40)):
        outer = generator.choice([q for q in range(1, 45, 2) if gcd(q, progression) == 1])
        inners = [q for q in range(1, 45, 2) if gcd(q, progression * outer) == 1]
        first, second = generator.choice(inners), generator.choice(inners)
        common = progression * outer * gcd(first, second)
        step_left, step_right = progression * outer * first, progression * outer * second
        aggregate = lcm(step_left, step_right)
        target = 2 * pick_unit(generator, aggregate // gcd(aggregate, 2))
        while gcd(target, outer * first * second) > 1:
            target += 2
        residues = [b for b in range(progression) if gcd(b * (target - b), progression) == 1]
        physical = generator.choice(residues)

        for b in (physical, (target - physical) % progression):
            left_target, left_period = join(target, outer * first, b, progression)
            right_target, right_period = join(target, outer * second, b, progression)
            assert (left_period, right_period) == (step_left, step_right)
            assert (left_target - right_target) % common == 0
            assert gcd(left_target * right_target, common) == 1
            short_left = pick_unit(generator, step_left)
            for request_common in (False, True):
                if request_common:
                    short_right = short_left
                    while gcd(short_right, step_right) > 1:
                        short_right += common
                else:
                    short_right = pick_unit(generator, step_right)
                r_left = left_target * pow(short_left, -1, step_left) % step_left
                r_right = right_target * pow(short_right, -1, step_right) % step_right
                answer = join(r_left, step_left, r_right, step_right)
                assert (answer is not None) == ((short_right - short_left) % common == 0)
                if answer is not None:
                    r, period = answer
                    assert period == aggregate == progression * lcm(outer * first, outer * second)
                    assert (short_left * r - left_target) % step_left == 0
                    assert (short_right * r - right_target) % step_right == 0
                    counts["compatible_nested_crt"] += 1
                counts["nested_crt_with_physical_progression"] += 1


def integer_fibres(counts):
    h, target = 2, 4096
    alpha = GEOMETRY["EventuallyPeriodic"]((), (2,))
    q = alpha.q
    depth = GEOMETRY["depth_for"](q, target)
    shape = GEOMETRY["DefectTiles"](alpha, 4, h)
    angle = [shape.mod(GEOMETRY["scale"](alpha.value, Fraction(n + 1, h)), 1) for n in range(target + 1)]
    digits = [tuple(alpha.digits(n, depth)) for n in range(target + 1)]
    mark = GEOMETRY["integer"]
    lo, hi = Fraction(1, 9), Fraction(2, 7)
    inside = [shape.compare(mark(lo), x) <= 0 and shape.compare(x, mark(hi)) < 0 for x in angle]
    for u in (3, 5, 7, 9):
        key = lambda n: (digits[n][u:], digits[target - n][u:])
        fibres = [tuple(items) for _, items in groupby(range(target + 1), key=key)]
        uniform_sum = sum((sum(digits[fibre[0]][u:]) % 5 - 2) * len(fibre) for fibre in fibres)
        for progression in (2, 6, 18, 42, 150):
            for residue in (1, progression - 1):
                total_points = len(range(residue, target + 1, progression))
                weighted = sum((sum(digits[n][u:]) % 5 - 2) * inside[n]
                               for n in range(residue, target + 1, progression))
                collected = 0
                for fibre in fibres:
                    selected = [n for n in fibre if n % progression == residue]
                    assert abs(len(selected) * progression - len(fibre)) < progression
                    collected += (sum(digits[fibre[0]][u:]) % 5 - 2) * sum(inside[n] for n in selected)
                    for n, nxt in zip(selected, selected[1:]):
                        assert nxt - n == progression
                        difference = shape.mod(GEOMETRY["minus"](angle[nxt], angle[n]), 1)
                        assert difference == shape.mod(GEOMETRY["scale"](alpha.value, progression // h), 1)
                    counts["exact_rotation_progression_fibres"] += 1
                assert collected == weighted
                fibre_error = abs(Fraction(weighted, total_points) - (hi - lo) * Fraction(uniform_sum, target + 1))
                assert fibre_error <= Fraction(2 * progression**2 * depth, q[u])
    print("Exact Pell words and arc counts rechecked on physical moduli 2, 6, 18, 42, 150.")


def central_crt(counts):
    for h, root in product((1, 2, 3, 6, 15), (19, 31, 47)):
        for m in range(1, 2 * root + 1):
            radius = (2 * h + 1) * root
            for digit in (0, m - 1):
                for intrinsic in (0, h - 1):
                    joined = join(digit, m, intrinsic, h)
                    assert (joined is not None) == ((digit - intrinsic) % gcd(m, h) == 0)
                    if joined is not None:
                        residue, period = joined
                        centre = Fraction(17, 3)
                        low, high = centre - radius, centre + radius
                        first = -int((residue - low) // period)
                        last = int((high - residue) // period)
                        count = last - first + 1
                        assert Fraction(count) >= root / Fraction(period)
                        assert Fraction(count) <= Fraction(2 * radius, period) + 1
                        counts["critical_digit_central_lattices"] += 1


def main():
    counts = Counter()
    arithmetic_margins()
    shared_crt_checks(counts)
    integer_fibres(counts)
    central_crt(counts)
    for label, count in sorted(counts.items()):
        print(f"{label} = {count}")


if __name__ == "__main__":
    main()
