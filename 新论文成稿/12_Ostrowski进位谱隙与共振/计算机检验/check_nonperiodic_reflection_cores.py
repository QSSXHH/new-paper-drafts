"""Replay clean-core reflection pairs with inhomogeneous Ostrowski denominators.

The finite dictionaries are reused from the preceding local proofs. This
program checks their use in genuine full-integer cubes. The guard and final
digit can lie outside the core, in symbols of the larger alphabet.
"""

from bisect import bisect_right
from collections import Counter
from functools import cache
from itertools import accumulate
import json
import runpy
from pathlib import Path


HERE = Path(__file__).resolve().parent


def read_records(name):
    with (HERE / name).open(encoding="utf-8") as handle:
        return [json.loads(line) for line in handle]


def translate_fibonacci(entries):
    return [
        {"base": tuple((index, 1) for index in word),
         "step": (step if isinstance(step, int) else step[0], 1),
         "vector": tuple(vector)}
        for word, step, vector in entries
    ]


def fibonacci_records():
    higher = runpy.run_path(str(HERE / "check_reflection_high_order.py"))
    cubes = runpy.run_path(str(HERE / "check_reflection_gap_dictionary.py"))
    witness = higher["Witness"]
    zero_three = (witness((4,), 6, (1, 1)), witness((6,), 6, (-2, -1)))
    higher["verify_pair"](3, higher["COEFFICIENTS"][9], 8, zero_three, zero_window=True)
    zero = dict(higher["ZERO"])
    zero[3] = (9, *zero_three)
    single = dict(higher["SINGLE"])
    single[3] = (8, witness((), 5, (1, -1)), witness((2,), 5, (-1, 2)))
    short_rows = read_records("reflection_high_order_certificate.jsonl")
    output = {}
    for order in range(3, 9):
        short_entries = None
        if order == 3:
            for last_gap in range(2, 8):
                gaps = (2, last_gap)
                short_entries = cubes["search"](gaps)
                if short_entries:
                    break
        else:
            row = max((r for r in short_rows if r["s"] == order),
                      key=lambda r: sum(r["gaps"]))
            gaps = tuple(row["gaps"])
            short_entries = [
                (item["base"], item["step"], item["phase"]) for item in row["pair"]
            ]
        assert short_entries
        long_index, *long_entries = single[order]
        zero_index, *zero_entries = zero[order]
        output[order] = {
            "short": (tuple((i, 1) for i in accumulate(gaps)),
                      translate_fibonacci(short_entries)),
            "single": (((long_index, 1),), translate_fibonacci(long_entries)),
            "zero": (((zero_index, 1),), translate_fibonacci(zero_entries)),
        }
    return output


def build_system(alpha_bound, start, mode):
    tail = 12 + 2 * (64 * (alpha_bound + 1) - 1).bit_length()
    # Distinct initial caps and dirty high caps outside the template.
    caps = [
        alpha_bound if i % 3 else alpha_bound - 1
        for i in range(start + 104 + tail + 26)
    ]
    for i in range(start, start + 104):
        caps[i] = 1 if mode == "ones" else 2 - ((int(mode) + i - start) & 1)
    denominators = [1]
    previous = 0
    for ceiling in caps:
        previous, current = denominators[-1], ceiling * denominators[-1] + previous
        denominators.append(current)
    return caps, denominators, tail


def positioned(word, shift, denominators):
    return sum(digit * denominators[shift + index] for index, digit in word)


def vertex_differences(order, target, active, reference, digit_sum):
    forward = backward = 0
    for mask in range(1 << order):
        sign = (-1) ** mask.bit_count()
        x, y = active[0], reference[0]
        for i in range(order):
            if mask & (1 << i):
                x += active[i + 1]
                y += reference[i + 1]
        assert 0 <= x <= target and 0 <= y <= target
        forward += sign * (digit_sum(x) - digit_sum(y))
        backward += sign * (digit_sum(target - x) - digit_sum(target - y))
    return forward, backward


def replay(alpha_bound, start, mode, fibonacci, alternating):
    caps, q, tail = build_system(alpha_bound, start, mode)

    @cache
    def digit_sum(value):
        total = 0
        upper_at_cap = False
        for i in range(bisect_right(q, value) - 1, -1, -1):
            digit, value = divmod(value, q[i])
            top = caps[i] if i else caps[i] - 1
            assert digit <= top and not (upper_at_cap and digit)
            upper_at_cap = digit == top
            total += digit
        assert value == 0
        return total

    counts = Counter()
    dirty_terminals = Counter()

    def paired_case(order, kind, incoming, ell, basis, target_word, witnesses):
        m = basis + target_word[-1][0]
        w = m + 1
        outgoing = w + tail
        assert outgoing <= start + 104 + tail
        assert m < start + 104
        terminal_cap = caps[outgoing - 1]
        if outgoing - 1 >= start + 104:
            dirty_terminals[terminal_cap] += 1

        incoming_words = [
            q[incoming - i % 2] - 1 for i in range(order + 1)
        ]
        for terminal in sorted({0, 1, terminal_cap}):
            for far in (outgoing + 16, outgoing + 17, outgoing + 18):
                adjacent = far == outgoing + 18
                if adjacent and (kind == "zero" or caps[w] < 2):
                    continue
                if kind == "zero":
                    guard = w + 8
                    targets = [q[far] - q[incoming], q[far], q[far] + q[incoming] - 1]
                else:
                    guard = w + 10 + (0 if adjacent else ((far - w) & 1))
                    # The anchor can be maximal with arbitrary admissible lower digits.
                    target = (
                        q[far] + caps[ell] * q[ell] + q[ell - 1] - 1
                        + positioned(target_word, basis, q)
                    )
                    targets = [target + (q[w] if adjacent else 0)]
                common = [
                    lower + q[guard] + terminal * q[outgoing - 1] + q[outgoing + 3 + i % 2]
                    for i, lower in enumerate(incoming_words)
                ]
                if kind == "zero":
                    common[0] += q[incoming + 6]
                for item in witnesses:
                    base = positioned(item["base"], basis, q)
                    step = positioned([item["step"]], basis, q)
                    active = [common[0] + base] + [v + step for v in common[1:]]
                    reference = common[:]
                    if kind == "zero":
                        reference[0] += base
                    for N in targets:
                        observed = vertex_differences(order, N, active, reference, digit_sum)
                        assert observed == tuple(item["vector"]), (
                            alpha_bound, mode, order, kind, observed, item
                        )
                        counts[kind] += 1

    for order in range(3, 9):
        ell = start + (62 if mode == "ones" else 57)
        m = ell + 40
        if mode == "ones":
            target, list_for_test = fibonacci[order]["single"]
        else:
            wanted_parity = 2 - caps[m]
            item = next(
                r for r in alternating if r["s"] == order and r["kind"] == "single"
                and r["target"][0][1] == caps[m]
                and (r["phase"] + r["target"][0][0]) % 2 == wanted_parity
            )
            target, list_for_test = item["target"], item["witnesses"]
        basis = m - target[-1][0]
        paired_case(order, "single", start, ell, basis, target, list_for_test)

        ell = start + 47
        if mode == "ones":
            target, list_for_test = fibonacci[order]["short"]
        else:
            item = max(
                (r for r in alternating if r["s"] == order and r["kind"] == "short"
                 and r["phase"] == 2 - caps[ell]),
                key=lambda row: row["target"][-1][0],
            )
            target, list_for_test = item["target"], item["witnesses"]
        paired_case(order, "short", start, ell, ell, target, list_for_test)

        # Use the latest possible shifted start of a zero witness.
        incoming = start + 63
        h = incoming + 8
        if mode == "ones":
            target, list_for_test = fibonacci[order]["zero"]
        else:
            item = next(r for r in alternating if r["s"] == order and r["kind"] == "zero"
                        and r["phase"] == 2 - caps[h])
            target, list_for_test = item["target"], item["witnesses"]
        paired_case(order, "zero", incoming, None, h, target, list_for_test)

    return counts, dirty_terminals


def pell_prefix_check():
    # The reflected integer mask is exactly constant before a dirty-prefix end.
    denominators = [1, 2]
    for _ in range(8):
        denominators.append(2 * denominators[-1] + denominators[-2])
    Q = denominators[-1]
    N = Q - 2

    def digit_parity(value):
        answer = 0
        for q in reversed(denominators):
            digit, value = divmod(value, q)
            answer ^= digit & 1
        assert value == 0
        return answer

    assert len({digit_parity(n) ^ digit_parity(N-n) for n in range(N+1)}) == 1
    print(f"Pell-prefix obstruction: {N+1} reflected parities constant at Q={Q}.")


def main():
    fibonacci = fibonacci_records()
    alternating = read_records("period12_reflection_cube_certificate.jsonl")
    cases = Counter()
    dirty = Counter()
    for bound, start in ((2, 11), (7, 12)):
        for mode in ("ones", "0", "1"):
            counts, terminal = replay(bound, start, mode, fibonacci, alternating)
            cases.update(counts)
            dirty.update(terminal)
            print(f"A={bound}, core={mode}: {dict(counts)}")
    assert 7 in dirty and 6 in dirty
    print(f"{sum(cases.values())} full-integer comparisons; "
          f"outside-core terminal caps {dict(sorted(dirty.items()))}.")
    pell_prefix_check()


if __name__ == "__main__":
    main()
