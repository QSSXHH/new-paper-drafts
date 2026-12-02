"""Recheck the alternating 1,2 certificate in actual integer numeration."""

from bisect import bisect_right
from collections import Counter
from itertools import combinations
from json import loads
from math import comb, gcd
from pathlib import Path


Q = [1, 3, 4, 11]
for i in range(4, 75):
    Q.append(4 * Q[i - 2] - Q[i - 4])

ISOLATED_OFFSETS = {
    3: (7, 5, 9), 4: (7, 6, 9), 5: (8, 7, 9),
    6: (8, 8, 9), 7: (9, 8, 9), 8: (9, 9, 9),
}


def cap(index):
    return 2 - index % 2


def legal(word, phase, last):
    previous = -2
    for index, digit in word:
        upper = cap(phase + index)
        assert max(2, previous + 1) <= index <= last and 1 <= digit <= upper
        assert not (index == previous + 1 and digit == upper)
        previous = index


def decode(value, anchor, last):
    assert value >= 0
    word = []
    while value:
        index = bisect_right(Q, value) - 1
        digit, value = divmod(value, Q[index])
        word.append((index - anchor, digit))
    word.reverse()
    legal(word, anchor % 2, last)
    return tuple(word)


def value(word, anchor):
    return sum(Q[anchor + index] * digit for index, digit in word)


def replay(row, witness, anchor):
    order = row["s"]
    target = row["target"]
    zero = row["kind"] == "zero"
    bound = target[-1][0] - int(zero)
    legal(witness["base"], anchor % 2, bound)
    legal([witness["step"]], anchor % 2, bound)
    at = value(witness["base"], anchor)
    step = value([witness["step"]], anchor)
    total = value(target, anchor)
    pairs = tuple(
        (decode(at + j * step, anchor, bound), decode(total - at - j * step, anchor, bound))
        for j in range(order + 1)
    )
    if zero:
        smallest = [back[0][0] for _, back in pairs]
        assert len(set(i % 2 for i in smallest)) == 1
        start = smallest[0] % 2
        bridge = [
            sum(cap(anchor + i) for i in range(start + 1, k, 2))
            for k in smallest
        ]
    else:
        bridge = [0] * (order + 1)
    direction = [(-1) ** j * comb(order, j) for j in range(order + 1)]
    phase = [0, 0]
    for (forward, reflected), carry, w in zip(pairs, bridge, direction):
        phase[0] += w * sum(d for _, d in forward)
        phase[1] += w * (sum(d for _, d in reflected) + carry)
    assert phase == witness["vector"]
    return pairs


def cover(leaves, phase):
    pending = [()]
    accepted = set()
    for _ in range(5):
        now = []
        for prefix in pending:
            last = prefix[-1][0] if prefix else 0
            for gap in range(1 if prefix else 2, 9):
                index = last + gap
                top = cap(phase + index) - int(gap == 1)
                for digit in range(1, top + 1):
                    word = (*prefix, (index, digit))
                    if word in leaves:
                        accepted.add(word)
                    else:
                        assert index <= 9
                        now.append(word)
        pending = now
    assert not pending and accepted == leaves


def main():
    path = Path(__file__).with_name("period12_reflection_cube_certificate.jsonl")
    counts = Counter()
    rows = set()
    trees = {(s, phase): set() for s in ISOLATED_OFFSETS for phase in (0, 1)}
    expected_single = {
        (s, (phase - t) % 2, ((t, digit),))
        for s, offsets in ISOLATED_OFFSETS.items()
        for (phase, digit), t in zip(((0, 1), (0, 2), (1, 1)), offsets)
    }
    expected_zero = {
        (s, phase, ((8 if s == 3 else 9, 1),))
        for s in ISOLATED_OFFSETS for phase in (0, 1)
    }
    witness_count = 0
    for line in path.read_text(encoding="utf-8").splitlines():
        row = loads(line)
        kind, order, phase = row["kind"], row["s"], row["phase"]
        word = tuple(map(tuple, row["target"]))
        key = (order, phase, word)
        assert (kind, *key) not in rows
        rows.add((kind, *key))
        if kind != "zero":
            legal(word, phase, 17)
        if kind == "short":
            trees[order, phase].add(word)
        elif kind == "single":
            expected_single.remove(key)
        else:
            assert kind == "zero"
            expected_zero.remove(key)
        vectors = []
        for witness in row["witnesses"]:
            outputs = [replay(row, witness, place + phase) for place in (20, 22, 40)]
            assert outputs[0] == outputs[1] == outputs[2]
            witness_count += len(outputs)
            vectors.append(witness["vector"])
        assert 2 <= len(vectors) <= 4 and max(abs(z) for v in vectors for z in v) <= 512
        assert gcd(*(a * d - b * c for (a, b), (c, d) in combinations(vectors, 2))) == 1
        counts[kind] += 1
    assert not expected_single and not expected_zero
    for (_, phase), leaves in trees.items():
        cover(leaves, phase)
    assert counts == {"short": 6046, "single": 18, "zero": 12}
    print("All 6046 short leaves, 18 isolated targets and 12 zero records are covered.")
    print(f"Recomputed {witness_count} witnesses at three real integer anchors.")


if __name__ == "__main__":
    main()
