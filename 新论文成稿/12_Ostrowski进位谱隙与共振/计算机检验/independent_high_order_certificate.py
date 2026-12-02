"""Verify the short-gap reflection proof with genuine Zeckendorf digits."""

from bisect import bisect_right
from itertools import accumulate
from json import loads
from math import comb
from pathlib import Path


# Minimum long gap, accepted counts by depth, and final/pending widths.
ORDERS = {
    4: (9, (0, 33, 100, 78, 42), 18, 10),
    5: (10, (0, 42, 155, 162, 46, 16), 21, 12),
    6: (11, (0, 50, 240, 335, 140, 36), 22, 12),
    7: (13, (0, 80, 386, 673, 454, 88), 25, 13),
    8: (14, (0, 92, 518, 1168, 1212, 422, 120), 28, 15),
}
ANCHORS = (22, 23)
FIBONACCI = [1, 1]
for _ in range(69):
    FIBONACCI.append(FIBONACCI[-1] + FIBONACCI[-2])


def greedy(value):
    assert value >= 0
    digits = []
    while value:
        index = bisect_right(FIBONACCI, value) - 1
        digits.append(index)
        value -= FIBONACCI[index]
    return tuple(reversed(digits))


def legal(word, last):
    return (
        all(2 <= digit <= last for digit in word)
        and all(b - a >= 2 for a, b in zip(word, word[1:]))
    )


def vertex_words(anchor, target, base, step, order):
    total = sum(FIBONACCI[anchor + digit] for digit in target)
    initial = sum(FIBONACCI[anchor + digit] for digit in base)
    increment = FIBONACCI[anchor + step]
    return tuple(
        tuple(tuple(digit - anchor for digit in greedy(value)) for value in
              (initial + j * increment, total - initial - j * increment))
        for j in range(order + 1)
    )


def verify_witness(order, target, witness):
    last = target[-1]
    base, step = witness["base"], witness["step"]
    assert legal(base, last) and 2 <= step <= last
    left, right = (vertex_words(a, target, base, step, order) for a in ANCHORS)
    assert left == right  # The two evaluations determine both recurrence coefficients.
    assert all(legal(word, last) for pair in left for word in pair)
    phase = [
        sum((-1) ** j * comb(order, j) * len(pair[i]) for j, pair in enumerate(left))
        for i in range(2)
    ]
    assert phase == witness["phase"] and max(map(abs, phase)) <= 512
    return phase


def verify_tree(order, leaves):
    long_gap, depth_counts, last_offset, pending_offset = ORDERS[order]
    seen = set()
    pending = [()]
    maximum_pending = 0
    for wanted in depth_counts:
        next_pending = []
        accepted = 0
        for prefix in pending:
            for gap in range(2, long_gap):
                extended = (*prefix, gap)
                if extended in leaves:
                    accepted += 1
                    seen.add(extended)
                else:
                    next_pending.append(extended)
        assert accepted == wanted
        pending = next_pending
        maximum_pending = max(maximum_pending, max(map(sum, pending), default=0))
    assert not pending and seen == leaves.keys()
    assert max(map(sum, seen)) == last_offset
    assert maximum_pending == pending_offset


def main():
    source = Path(__file__).with_name("reflection_high_order_certificate.jsonl")
    records = {order: {} for order in ORDERS}
    for line in source.read_text(encoding="utf-8").splitlines():
        row = loads(line)
        order, gaps = row["s"], tuple(row["gaps"])
        leaves = records[order]
        assert gaps not in leaves
        leaves[gaps] = row["pair"]

    total_vertices = 0
    for order, leaves in records.items():
        verify_tree(order, leaves)
        for gaps, witnesses in leaves.items():
            target = tuple(accumulate(gaps))
            (a, b), (c, d) = (verify_witness(order, target, row) for row in witnesses)
            assert abs(a * d - b * c) == 1
            total_vertices += len(ANCHORS) * len(witnesses) * (order + 1) * 2
        print(f"s={order}: {len(leaves)} leaves, both words and determinants verified")
    assert sum(map(len, records.values())) == 6688
    print(f"6688 leaves cover all short-gap paths; checked {total_vertices} integer words.")


if __name__ == "__main__":
    main()
