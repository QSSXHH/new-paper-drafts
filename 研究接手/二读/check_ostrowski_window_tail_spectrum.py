"""Exact finite audits of local Ostrowski tail spectra and colours."""

from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations
from math import gcd, lcm, prod
from pathlib import Path
from random import Random


def read_tail_checker():
    path = Path(__file__).with_name("check_ostrowski_window_tail_system.py")
    spec = spec_from_file_location("tail_system_checker", path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.Numeration


def linear_row(first, second, value1, value2):
    q, p = first
    u, v = second
    determinant = q * v - u * p
    assert abs(determinant) == 1
    return (value1 * v - value2 * p) // determinant, (
        -value1 * u + value2 * q
    ) // determinant


def physical_coset(row, modulus, physical, lift):
    left, right = row
    space = lcm(modulus, physical)
    h = gcd(modulus, physical * left, lift * right)
    checked = 0
    for b in range(physical):
        for p in range(lift):
            observed = Counter(
                (left * n + right * k) % modulus
                for n in range(b, space, physical)
                for k in range(p, space, lift)
            )
            start = (left * b + right * p) % h
            assert sorted(observed) == list(range(start, modulus, h))
            assert len(set(observed.values())) == 1
            checked += 1
    return checked


def verify_colours(Numeration):
    rng = Random(1729)
    digit_checks = 0
    group_checks = 0
    for g in (2, 3, 4, 6):
        for depth in range(3, 8):
            for first_cap in (1, g, g + 1):
                def caps(j, depth=depth, first_cap=first_cap, g=g):
                    if j < depth:
                        return (1, 2, 3)[j % 3]
                    if j == depth:
                        return first_cap
                    return g

                original = Numeration(caps)
                row = linear_row(original.convergent(depth),
                                 original.convergent(depth - 1), 1, 1 - first_cap)
                left, right = row
                target = 2 * original.q(depth + 2)
                for n in (*range(50), *(rng.randrange(target + 1) for _ in range(60))):
                    prefix = sum(
                        original.digit(n, j) * original.q(j)
                        for j in range(depth)
                    )
                    expected = original.z(prefix) + left * (n - prefix)
                    expected += right * (original.beatty(n) - original.beatty(prefix))
                    assert (original.z(n) - expected) % g == 0
                    digit_checks += 1
                for physical in (1, 2, 3, 4, 6):
                    for lift in range(1, physical + 1):
                        if physical % lift == 0:
                            group_checks += physical_coset(row, g, physical, lift)
                for physical in (1, 2, 3, 4, 6):
                    assert gcd(g, physical * left, right) == gcd(
                        g, physical, original.q(depth - 1)
                        - (1 - first_cap) * original.q(depth),
                    )
    return digit_checks, group_checks


def verify_endpoint_corrections(Numeration):
    rng = Random(404)
    checked = 0
    for g in (2, 3, 5):
        for depth in (3, 4, 8):
            for J in (1, 2, 3):
                K = 14

                def caps(j, depth=depth, K=K, J=J, g=g):
                    if depth + J + 1 <= j <= depth + K - J - 2:
                        return g
                    return 1 + j % (g + 1)

                original = Numeration(caps)
                left, right = linear_row(original.convergent(depth + J),
                                         original.convergent(depth + J + 1), 1, 1)
                errors = {}
                for j in range(depth, depth + K):
                    q, p = original.convergent(j)
                    delta = (1 - left * q - right * p) % g
                    if depth + J <= j < depth + K - J:
                        assert delta == 0
                    errors[j] = delta
                for _ in range(80):
                    n = rng.randrange(original.q(depth + K))
                    prefix = sum(
                        original.digit(n, j) * original.q(j)
                        for j in range(depth)
                    )
                    expected = original.z(prefix) + left * (n - prefix)
                    expected += right * (original.beatty(n) - original.beatty(prefix))
                    expected += sum(delta * original.digit(n, j) for j, delta in errors.items())
                    assert (original.z(n) - expected) % g == 0
                    checked += 1
    return checked


def weight(caps, left, right, order):
    return Fraction(1, prod((1 + a) ** (order + 1) for a in caps[left:right]))


def candidate_blocks(caps, cap, margin, order):
    markers = [i for i, a in enumerate(caps) if a == cap]
    for first in markers:
        if first - margin < 2:
            continue
        last = first
        for _ in range(3):
            index = bisect_left(markers, last + margin)
            if index == len(markers):
                break
            last = markers[index]
        else:
            left, right = first - margin, last + margin
            if right <= len(caps):
                yield left, right, weight(caps, left, right, order)


def optimal_pack(blocks):
    intervals = sorted(blocks, key=lambda block: (block[1], block[0]))
    ends = [end for _, end, _ in intervals]
    values = [Fraction(0)]
    for i, (start, _, block_weight) in enumerate(intervals):
        compatible = bisect_right(ends, start, hi=i)
        values.append(max(values[-1], values[compatible] + block_weight))
    return values[-1]


def verify_pack():
    comparisons = 0
    for caps in ([1, 1, 2, 2, 2, 1, 2, 2, 1, 2, 1, 2, 2],
                 [3] * 12, [2, 3] * 8):
        for cap in set(caps):
            for margin in (1, 2):
                complete = []
                for start, end in combinations(range(2, len(caps) + 1), 2):
                    markers = [
                        j for j in range(start + margin, end - margin + 1)
                        if j < len(caps) and caps[j] == cap
                    ]
                    if any(
                        min(b - a for a, b in zip(block, block[1:])) >= margin
                        for block in combinations(markers, 4)
                    ):
                        complete.append((start, end, weight(caps, start, end, 4)))
                assert optimal_pack(complete) == optimal_pack(
                    candidate_blocks(caps, cap, margin, 4)
                )
                comparisons += 1

    margin = 92
    block_width = 5 * margin
    certified = []
    for scale in (1, 2, 4):
        size = 8192 * scale ** 2
        rare_size = 2 * scale * block_width
        rare_start = size // 4
        rare_end = rare_start + rare_size
        assert rare_end < size - 64
        blocks = [
            (start, start + block_width)
            for start in range(rare_start, rare_end, block_width)
        ]
        # Four cap-5 indicators at offsets 92, 184, 276, and 368.
        for start, end in blocks:
            assert start >= rare_start and end <= rare_end
            assert all(rare_start <= start + j * margin < rare_end for j in range(1, 5))
        scaled_energy = min(
            (len(blocks) * min((5 * h) % 6, (-5 * h) % 6) ** 2)
            for h in range(1, 6)
        )
        assert scaled_energy == len(blocks)
        certified.append((size, rare_size, len(blocks), scaled_energy))
    return comparisons, certified


def main():
    Numeration = read_tail_checker()
    digit_cases, groups = verify_colours(Numeration)
    corrections = verify_endpoint_corrections(Numeration)
    schedules, examples = verify_pack()
    print(f"exact digit colour samples: {digit_cases}")
    print(f"physical/floor congruence cosets and equal fibres: {groups}")
    print(f"growing-end correction identity samples: {corrections}")
    print(f"pack optimisation checks against complete interval lists: {schedules}")
    print(f"sparse cap-5 certificates (length, rare length, blocks, scaled energy): {examples}")


if __name__ == "__main__":
    main()
