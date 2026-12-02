"""Exact finite certificate for Fibonacci reflection cubes of orders 4--8.

Run with --certificate PATH to write one compact JSON object per accepted
short-gap prefix. All accepted word identities use two integer coefficients.
The scalar projection is used only to order candidates and decode words.
"""

from argparse import ArgumentParser
from functools import cache, lru_cache
from itertools import accumulate
import json
from fractions import Fraction
from math import comb
from pathlib import Path
from typing import NamedTuple


class Witness(NamedTuple):
    base: tuple[int, ...]
    step: int
    phase: tuple[int, int]


SINGLE = {
    4: (9, Witness((), 5, (3, -5)), Witness((3,), 6, (-2, 3))),
    5: (10, Witness((4,), 5, (-7, 5)), Witness((3, 5), 6, (-10, 7))),
    6: (11, Witness((4,), 7, (-15, -14)), Witness((2, 5), 5, (14, 13))),
    7: (13, Witness((4, 8), 7, (41, 1)), Witness((3, 7, 9), 6, (42, 1))),
    8: (14, Witness((3, 6, 8), 8, (35, 36)), Witness((5, 7, 9), 9, (34, 35))),
}

ZERO = {
    4: (11, Witness((4,), 6, (1, 2)), Witness((2, 5), 7, (-2, -5))),
    5: (11, Witness((6,), 6, (-7, 6)), Witness((6, 8), 6, (-6, 5))),
    6: (12, Witness((2, 9), 7, (-6, 1)), Witness((8, 10), 6, (-7, 1))),
    7: (13, Witness((3,), 8, (41, -20)), Witness((2, 5, 8, 10), 7, (43, -21))),
    8: (14, Witness((5, 9), 9, (-50, 77)), Witness((2, 7, 9), 7, (-37, 57))),
}

# Each row gives expected accepted counts, pending counts, and maximum offset.
TREE = {
    4: ((0, 33, 100, 78, 42), (7, 16, 12, 6, 0), 18),
    5: ((0, 42, 155, 162, 46, 16), (8, 22, 21, 6, 2, 0), 21),
    6: ((0, 50, 240, 335, 140, 36), (9, 31, 39, 16, 4, 0), 22),
    7: ((0, 80, 386, 673, 454, 88), (11, 41, 65, 42, 8, 0), 25),
    8: ((0, 92, 518, 1168, 1212, 422, 120), (12, 52, 106, 104, 36, 10, 0), 28),
}

COEFFICIENTS = [(1, 0), (0, 1)]
for _ in range(28):
    a, b = COEFFICIENTS[-2]
    c, d = COEFFICIENTS[-1]
    COEFFICIENTS.append((a + c, b + d))

# A true adjacent Fibonacci pair, so greedy decoding is exact on its orbit.
PROJECTION = tuple(89 * a + 144 * b for a, b in COEFFICIENTS)


def value(pair):
    return 89 * pair[0] + 144 * pair[1]


@cache
def word_coefficients(digits):
    return tuple(sum(COEFFICIENTS[i][side] for i in digits) for side in (0, 1))


@cache
def alternating_weights(order):
    return tuple((-1) ** j * comb(order, j) for j in range(order + 1))


def legal(digits, last):
    return (
        all(2 <= digit <= last for digit in digits)
        and all(right >= left + 2 for left, right in zip(digits, digits[1:]))
    )


def determinant(first, second):
    return first[0] * second[1] - first[1] * second[0]


@lru_cache(maxsize=250_000)
def greedy(projected):
    if projected < 0:
        return None
    remaining = projected
    digits = []
    for k in range(len(PROJECTION) - 1, 1, -1):
        if remaining >= PROJECTION[k]:
            digits.append(k)
            remaining -= PROJECTION[k]
    if remaining:
        return None
    digits = tuple(reversed(digits))
    if not legal(digits, len(PROJECTION) - 1):
        return None
    return word_coefficients(digits), digits


def matching_word(pair, last):
    result = greedy(value(pair))
    if result is None:
        return None
    coefficients, digits = result
    if coefficients != pair or (digits and digits[-1] > last):
        return None
    return digits


def middle_words(order, target, base, step, last):
    target_a, target_b = target
    base_a, base_b = word_coefficients(base)
    step_a, step_b = COEFFICIENTS[step]
    pairs = []
    for j in range(order + 1):
        forward = base_a + j * step_a, base_b + j * step_b
        backward = target_a - forward[0], target_b - forward[1]
        left = matching_word(forward, last)
        right = matching_word(backward, last)
        if left is None or right is None:
            return None
        pairs.append((left, right))
    return pairs


def phase_vector(order, pairs, zero_window=False):
    weights = alternating_weights(order)
    forward = sum(weight * len(left) for weight, (left, _) in zip(weights, pairs))
    if zero_window:
        assert all(right for _, right in pairs)
        assert len({right[0] % 2 for _, right in pairs}) == 1
    reflected = sum(
        weight * (len(right) + (right[0] // 2 if zero_window else 0))
        for weight, (_, right) in zip(weights, pairs)
    )
    return forward, reflected


def verify_pair(order, target, last, witnesses, zero_window=False):
    for witness in witnesses:
        assert legal(witness.base, last) and 2 <= witness.step <= last
        pairs = middle_words(order, target, witness.base, witness.step, last)
        assert pairs is not None
        assert all(legal(word, last) for pair in pairs for word in pair)
        assert phase_vector(order, pairs, zero_window) == witness.phase
        assert max(map(abs, witness.phase)) <= 512
    assert abs(determinant(witnesses[0].phase, witnesses[1].phase)) == 1


def ordered_words(last):
    if last < 2:
        yield ()
        return
    yield from ordered_words(last - 1)
    for rest in ordered_words(last - 2):
        yield (*rest, last)


def find_certificate(order, target_digits):
    last = target_digits[-1]
    assert legal(target_digits, last)
    target = word_coefficients(target_digits)
    projected_target = value(target)
    found = {}
    for base in ordered_words(last):
        base_coefficients = word_coefficients(base)
        projected_base = value(base_coefficients)
        if projected_base + order * PROJECTION[2] > projected_target:
            break
        reflected_base = (target[0] - base_coefficients[0], target[1] - base_coefficients[1])
        if matching_word(reflected_base, last) is None:
            continue
        for step in range(2, last + 1):
            if projected_base + order * PROJECTION[step] > projected_target:
                break
            words = middle_words(order, target, base, step, last)
            if words is None:
                continue
            phase = phase_vector(order, words)
            if phase == (0, 0) or phase in found:
                continue
            witness = Witness(base, step, phase)
            for other in found.values():
                if abs(determinant(phase, other.phase)) == 1:
                    return other, witness
            found[phase] = witness
    return None


def verify_guards():
    upper_alpha = Fraction(619, 1000)
    assert upper_alpha**2 + upper_alpha > 1
    assert 9 * (upper_alpha**6 + 2 * upper_alpha**17) < 1
    assert 2 * upper_alpha**10 < 1
    assert (9 * upper_alpha**7 + 20 * upper_alpha**18) < 1
    assert 20 * upper_alpha**11 < 1
    assert 5 * (upper_alpha**4 + 2 * upper_alpha**13) < 1


def certificate_tree(order, minimum_long_gap):
    expected_accepted, expected_pending, maximum_offset = TREE[order]
    pending = [()]
    largest_offset = largest_pending = phase_bound = 0
    records = []
    for level, (want_accepted, want_pending) in enumerate(zip(expected_accepted, expected_pending), 1):
        accepted = 0
        next_pending = []
        for prefix in pending:
            for gap in range(2, minimum_long_gap):
                gaps = (*prefix, gap)
                target_digits = tuple(accumulate(gaps))
                assert target_digits[-1] <= 28
                witnesses = find_certificate(order, target_digits)
                if witnesses is None:
                    next_pending.append(gaps)
                    continue
                last = target_digits[-1]
                verify_pair(order, word_coefficients(target_digits), last, witnesses)
                largest_offset = max(largest_offset, last)
                phase_bound = max(phase_bound, *(abs(x) for witness in witnesses for x in witness.phase))
                accepted += 1
                records.append({
                    "s": order,
                    "gaps": gaps,
                    "pair": [witness._asdict() for witness in witnesses],
                })
        pending = next_pending
        largest_pending = max(largest_pending, max(map(sum, pending), default=0))
        assert (accepted, len(pending)) == (want_accepted, want_pending)
        print(f"s={order} depth={level}: accepted={accepted}, pending={len(pending)}")
    assert not pending and largest_offset == maximum_offset and largest_pending <= 15
    print(f"s={order}: leaves={len(records)}, final offset<={largest_offset}, "
          f"pending width<={largest_pending}, phase entry<={phase_bound}")
    return records


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--certificate", type=Path, help="write short-gap witnesses as JSON Lines")
    args = parser.parse_args()
    verify_guards()
    records = []
    for order, (minimum_long_gap, *single_witnesses) in SINGLE.items():
        target = COEFFICIENTS[minimum_long_gap]
        verify_pair(order, target, minimum_long_gap, single_witnesses)
        zero_index, *zero_witnesses = ZERO[order]
        verify_pair(order, COEFFICIENTS[zero_index], zero_index - 1, zero_witnesses, zero_window=True)
        if order == 4:
            # The smallest long-gap threshold for this single-increment search.
            assert find_certificate(order, (8,)) is None
        print(f"s={order}: single-target and zero-window phase pairs verified")
        records.extend(certificate_tree(order, minimum_long_gap))
    assert len(records) == 6688
    if args.certificate is not None:
        with args.certificate.open("w", encoding="utf-8", newline="\n") as handle:
            for record in records:
                print(json.dumps(record, separators=(",", ":")), file=handle)
        print(f"Wrote {len(records)} short-gap witnesses to {args.certificate.name}.")
    print("All formal word, determinant, guard, and finite tree checks passed.")


if __name__ == "__main__":
    main()
