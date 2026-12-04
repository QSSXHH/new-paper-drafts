"""Exact terminal partitions, carry constants, and thin-slice witnesses."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path
from typing import NamedTuple


width = run_path(str(Path(__file__).with_name(
    "check_chen_v088_true_reflection_width_chain.py"
)))


class Tile(NamedTuple):
    start: int
    stop: int
    high_word: tuple[int, ...]


def high_partition(caps, q, depth, cut):
    """Construct tiles top-down, using only denominator endpoints."""
    tiles = [Tile(0, q[depth], ())]
    for i in range(depth - 1, cut - 1, -1):
        children = []
        for start, stop, word in tiles:
            length = stop - start
            if length == q[i]:
                children.append(Tile(start, stop, (0, *word)))
                continue
            assert length == q[i + 1]
            for digit in range(caps[i] + 1):
                left = start + digit * q[i]
                right = min(stop, left + q[i])
                assert left < right
                children.append(Tile(left, right, (digit, *word)))
        tiles = children
    return tiles


def reflected_partition(tiles, target):
    forward = [Tile(max(0, item.start), min(target + 1, item.stop), item.high_word)
               for item in tiles if item.start <= target and item.stop > 0]
    backward = [Tile(target + 1 - item.stop, target + 1 - item.start, item.high_word)
                for item in reversed(forward)]
    i = j = 0
    while i < len(forward) and j < len(backward):
        start, stop = max(forward[i].start, backward[j].start), min(forward[i].stop, backward[j].stop)
        assert start < stop
        yield start, stop, forward[i].high_word, backward[j].high_word
        if stop == forward[i].stop:
            i += 1
        if stop == backward[j].stop:
            j += 1
    assert i == j == len(forward)


def determinant(q, p, i):
    value = q[i] * p[i - 1] - p[i] * q[i - 1]
    assert abs(value) == 1
    return value


def row(q, p, i):
    det = determinant(q, p, i)
    return ((p[i - 1] - p[i]) * det, (q[i] - q[i - 1]) * det)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def prefix(word, q, p, i):
    return dot(word[:i], q[:i]), dot(word[:i], p[:i])


def exact_row_replay(word, q, p, caps, j, cut):
    shift = 0
    for i in range(j, cut):
        low, numerator = prefix(word, q, p, i)
        carry = (q[i] * numerator - p[i] * low) * determinant(q, p, i)
        shift += caps[i] * carry
    terminal_row = row(q, p, cut)
    tail = sum(word[i] * (1 - dot(terminal_row, (q[i], p[i])))
               for i in range(cut, len(word)))
    fixed_low = sum(word[:j]) - dot(row(q, p, j), prefix(word, q, p, j))
    assert sum(word) == fixed_low + dot(terminal_row, prefix(word, q, p, len(word))) + shift + tail


def audit_partitions(caps, depth):
    q, p = width["continuants"](caps)
    words = [width["digits"](n, q[:depth + 1]) for n in range(q[depth])]
    previous = q[depth - 1]
    targets = {
        b * previous + u
        for b in (1, caps[depth - 1] // 2, caps[depth - 1])
        for u in (0, 1, q[depth - 2] - 1, q[depth - 2], previous // 2, previous - 1)
        if q[depth - 1] <= b * previous + u < q[depth]
    }
    tally = Counter()
    for cut in range(2, depth):
        tiles = high_partition(caps, q, depth, cut)
        assert tiles[0].start == 0 and tiles[-1].stop == q[depth]
        assert all(left.stop == right.start for left, right in zip(tiles, tiles[1:]))
        for start, stop, word in tiles:
            expected = q[cut - 1] if word[0] == caps[cut] else q[cut]
            assert stop - start == expected
            assert start == dot(word, q[cut:depth])
        tally["single_tiles"] += len(tiles)
        for target in sorted(targets):
            joint = list(reflected_partition(tiles, target))
            assert len(joint) <= 4 + 4 * (target + 1) // q[cut]
            assert joint[0][0] == 0 and joint[-1][1] == target + 1
            assert all(left[1] == right[0] for left, right in zip(joint, joint[1:]))
            tally["joint_tiles"] += len(joint)
            target_word = words[q[depth] - 1 - target]
            signed_prefix = width["offset_prefix"](target_word, q)
            residual = target % previous
            low_remainder = 0
            for start, stop, first, second in joint:
                if stop == start + 1:
                    tally["one_point_slices"] += 1
                representative = (start + stop - 1) // 2
                physical = (words[representative], words[target - representative])
                for word in physical:
                    exact_row_replay(word, q, p, caps, 2, cut)
                    tally["row_identities"] += 1
                constants = {}
                for i in range(cut, depth + 1):
                    labels = tuple(prefix(word, q, p, i)[0] for word in physical)
                    constants[i] = width["carry_state"](q, signed_prefix, i, labels)[:2]

                for n in range(start, stop):
                    assert tuple(words[n][cut:]) == first
                    assert tuple(words[target - n][cut:]) == second
                    for i, (a, b) in constants.items():
                        high_labels = dot(words[n][i:], q[i:depth]) + dot(words[target - n][i:], q[i:depth])
                        assert target - high_labels + 1 - signed_prefix[i] == a * q[i] + b * q[i - 1]
                        tally["constant_carries"] += 1
                    tally["checked_integers"] += 1
                    if cut == depth - 2:
                        assert constants[cut][1] == (int(residual >= q[cut]) + int(n % previous > residual))
                        low_remainder += n % previous <= residual
                        tally["penultimate"] += 1
            if cut == depth - 2:
                assert low_remainder == (target // previous + 1) * (residual + 1)
    return tally


def longest_true_lock(alpha, q, error, depth, target):
    tiles = width["overlay"]["tiles"]
    first = tiles(alpha, q, error, depth)
    second = tiles(alpha, q, error, depth, target * alpha)
    i = j = 0
    best = (alpha.lift(0), alpha.lift(0))
    while i < len(first) and j < len(second):
        left = max(first[i][0], second[j][0])
        right = min(first[i][1], second[j][1])
        if best[1] - best[0] < right - left:
            best = (left, right)
        i += right == first[i][1]
        j += right == second[j][1]
    assert best[0] < best[1]
    return best


def angular_integer_witness():
    caps = (4, 4, 6, 7, 8, 10, 10)
    depth, lock = 5, 2
    q, p = width["continuants"](caps)
    alpha = width["irrational"](caps, tail=5)
    error = width["errors"](alpha, q, p)
    previous = q[depth - 1]
    target = 4 * previous + previous // 2
    target -= target % 2
    remainder = target % previous
    start, end = longest_true_lock(alpha, q, error, lock, target)
    observed = Counter()
    for n in range(target + 1):
        angle = (n * alpha).fractional()
        if not angle < start and angle < end:
            sums = sum(map(sum, (width["digits"](n, q[:depth + 1]),
                                 width["digits"](target - n, q[:depth + 1]))))
            observed[(int(n % previous > remainder), sums % 2)] += 1
    assert len(observed) == 2, observed
    assert {side for side, _ in observed} == {0, 1}
    assert {parity for _, parity in observed} == {0, 1}
    assert all(4 * count > sum(observed.values()) for count in observed.values())
    return target, previous, remainder, dict(sorted(observed.items()))


def recurrence_resets():
    cap_list = [2 * ((i + 2) // 2) for i in range(125)]
    locations = (10, 39, 68, 99)
    for index in locations:
        for position in (index, index + 3, index + 4):
            cap_list[position] += 1
    q, p = width["continuants"](cap_list)
    for index in locations:
        assert tuple(value % 2 for value in row(q, p, index)) == (1, 1)
        assert tuple(value % 2 for value in row(q, p, index + 5)) == (1, 1)
    return 2 * len(locations)


def main():
    tally = Counter()
    for caps in ((3, 4, 5, 6, 7, 8), (4, 4, 6, 7, 8, 10)):
        tally.update(audit_partitions(caps, 5))
    assert tally["one_point_slices"] > 0
    target, denominator, remainder, observed = angular_integer_witness()
    kappa_angular = Fraction(1, 10**5 * 256 * 5)
    assert kappa_angular > 2 * Fraction(1, 10**10)
    print(f'{tally["single_tiles"]} high-word tiles, {tally["joint_tiles"]} reflected slices, '
          f'{tally["one_point_slices"]} one-point slices')
    print(f'{tally["checked_integers"]} integer slice memberships, {tally["constant_carries"]} carry identities, '
          f'{tally["penultimate"]} penultimate formulas')
    print(f'{tally["row_identities"]} exact row telescopes and {recurrence_resets()} mod-two reset checks')
    print(f'angular witness N={target}, Q={denominator}, u={remainder}: {observed}')


if __name__ == "__main__":
    main()
