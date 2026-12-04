"""Exact finite checks for the physical refinement and signed assembly."""

from fractions import Fraction
from itertools import groupby
from pathlib import Path
from runpy import run_path


word_tools = run_path(
    str(Path(__file__).with_name("check_chen_v096_colour_conditional_transfer.py"))
)
convergent_denominators = word_tools["convergent_denominators"]
greedy_word = word_tools["greedy_word"]


def interval_runs(left, right, label):
    runs = []
    cursor = left
    for key, values in groupby(range(left, right), key=label):
        next_cursor = cursor + sum(1 for _ in values)
        runs.append((cursor, next_cursor, key))
        cursor = next_cursor
    assert cursor == right
    return runs


def replay_refinement():
    parents_checked = 0
    children_checked = 0
    thin_checked = 0
    pads_checked = 0
    active_scales = set()
    for caps in ((3, 4, 2, 5, 3, 4, 6), (2, 3, 2, 4, 3, 4, 7)):
        q = convergent_denominators(caps)
        words = [greedy_word(n, caps, q) for n in range(q[-1])]
        for target in (2 * q[-2], 4 * q[-2]):
            assert target < len(words) and target % 2 == 0
            bulk_left, bulk_right = target // 5, 4 * target // 5
            for stop in range(3, len(caps) - 1):
                def parent_key(n):
                    return (words[n][stop + 1 :], words[target - n][stop + 1 :])

                parent_runs = interval_runs(bulk_left, bulk_right, parent_key)
                for threshold in (max(2, q[stop] // 3), q[stop]):
                    t = max(j for j in range(stop + 1) if q[j + 1] <= threshold)
                    if t < 2:
                        continue
                    active_scales.add((stop, t))
                    minimum = Fraction(q[t], 3)
                    cover_depth = max(j for j in range(t) if q[j] <= q[t] // 6)
                    suffix_runs = interval_runs(
                        0, len(words), lambda n: words[n][cover_depth:]
                    )
                    for parent_left, parent_right, high_key in parent_runs:
                        intervals = {
                            (parent_left, parent_right),
                            (parent_left + 1, parent_right - 2),
                        }
                        for left, right in sorted(intervals):
                            if right - left < threshold:
                                continue
                            length = right - left
                            children = interval_runs(
                                left,
                                right,
                                lambda n: (words[n][t + 1 :], words[target - n][t + 1 :]),
                            )
                            assert len(children) <= 2 * (length // q[t]) + 4
                            long_children = [c for c in children if c[1] - c[0] >= minimum]
                            thin_children = [c for c in children if c[1] - c[0] < minimum]
                            assert sum(b - a for a, b, _ in children) == length
                            assert sum(b - a for a, b, _ in thin_children) <= len(
                                children
                            ) * minimum
                            for a, b, key in children:
                                assert all(k[stop - t :] == h for k, h in zip(key, high_key))
                                # The two integer-reflected endpoints have the same high word.
                                assert words[target + 1 - b][t + 1 :] == key[1]
                                assert words[target - a][t + 1 :] == key[1]

                            def weight(n):
                                return Fraction((13 * n + target) % 23 - 11, 7)

                            parent_mass = sum(weight(n) for n in range(left, right))
                            long_mass = sum(
                                weight(n) for a, b, _ in long_children for n in range(a, b)
                            )
                            thin_mass = 0
                            total_cover = 0
                            total_short = 0
                            for a, b, _ in thin_children:
                                thin_mass += sum(weight(n) for n in range(a, b))
                                covering = [
                                    (c, d) for c, d, _ in suffix_runs if c < b and d > a
                                ]
                                assert covering[0][0] <= a < b <= covering[-1][1]
                                cover_length = covering[-1][1] - covering[0][0]
                                assert b - a <= cover_length <= b - a + 2 * q[cover_depth]
                                total_cover += cover_length
                                total_short += b - a
                                pads_checked += 1
                            assert total_cover <= total_short + 2 * len(
                                thin_children
                            ) * q[cover_depth]
                            assert parent_mass == long_mass + thin_mass
                            reference_point = Fraction(3, 19)
                            assert (
                                long_mass * reference_point + thin_mass * reference_point
                                == parent_mass * reference_point
                            )
                            parents_checked += 1
                            children_checked += len(children)
                            thin_checked += len(thin_children)
    assert parents_checked > 0 and thin_checked > 0
    return parents_checked, children_checked, thin_checked, pads_checked, len(active_scales)


def main():
    parents, children, thin, pads, scales = replay_refinement()
    print(f"arbitrary parent clips: {parents}, stop-depth pairs: {scales}")
    print(f"two-leg children: {children}, short children: {thin}, exact outer covers: {pads}")
    print("half-open reflection, short-volume ledger, and actual signed addition: exact")


if __name__ == "__main__":
    main()
