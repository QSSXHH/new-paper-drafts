"""Independently verify uniform reflection witnesses using actual integers."""

from bisect import bisect_right
from functools import cache
from itertools import accumulate, product
from math import comb


def denominators(limit):
    q = [1, 1]
    while len(q) <= limit:
        q.append(q[-1] + q[-2])
    return q


Q = denominators(220)


def evaluate(word, anchor):
    return sum(Q[anchor + i] for i in word)


def zeckendorf(value):
    assert value >= 0
    word = []
    while value:
        index = bisect_right(Q, value) - 1
        word.append(index)
        value -= Q[index]
    return tuple(reversed(word))


@cache
def words_at(anchor, last):
    words = {0: ()}
    for index in range(2, last + 1):
        extensions = {
            value + Q[anchor + index]: word + (index,)
            for value, word in words.items()
            if not word or word[-1] < index - 1
        }
        assert not (extensions.keys() & words.keys())
        words.update(extensions)
    return words


def cube_words(base, step, target, legal):
    words = []
    for level in range(4):
        value = base + level * step
        if value not in legal or target - value not in legal:
            return None
        words.append((legal[value], legal[target - value]))
    return words


def phase_change(vertices):
    return tuple(
        sum((-1)**j * comb(3, j) * len(pair[side]) for j, pair in enumerate(vertices))
        for side in (0, 1)
    )


def search(prefix, anchor):
    target_word = tuple(accumulate(prefix))
    legal = words_at(anchor, target_word[-1])
    target = evaluate(target_word, anchor)
    allowed = sorted(value for value in legal if target - value in legal)
    phases = {}
    for base in allowed:
        for step in allowed[1:]:
            if base + 3 * step > target:
                break
            vertices = cube_words(base, step, target, legal)
            if vertices is None:
                continue
            phase = phase_change(vertices)
            if phase in phases or not 0 < max(map(abs, phase)) <= 7:
                continue
            witness = (legal[base], legal[step], vertices, phase)
            for (u, v), other in phases.items():
                if abs(u * phase[1] - v * phase[0]) == 1:
                    return other, witness
            phases[phase] = witness
    return None


def verify_second_anchor(target_word, witness, anchor):
    base_word, step_word, vertices, phase = witness
    target = evaluate(target_word, anchor)
    base = evaluate(base_word, anchor)
    step = evaluate(step_word, anchor)
    for level, pair in enumerate(vertices):
        forward = base + level * step
        reflected = target - forward
        assert zeckendorf(forward) == tuple(anchor + i for i in pair[0])
        assert zeckendorf(reflected) == tuple(anchor + i for i in pair[1])
    assert phase_change(vertices) == phase


def verify_full_digit_cube(target_word, witness, anchor, tail_sign):
    base_word, step_word, _, phase = witness
    low_depth = anchor - 8
    end = anchor + target_word[-1] + 2
    child_depth = end + 14
    high_guard = Q[end + 4 + tail_sign]
    high_target = Q[end + tail_sign] + Q[child_depth + 25]
    target = Q[anchor - 1] - 1 + Q[anchor] + evaluate(target_word, anchor) + high_target
    lower_words = (0, Q[low_depth - 1] - 1, Q[low_depth] - 1, Q[low_depth] // 2)
    last_bits = (tail_sign, 1, 0, 1 - tail_sign)
    common = [
        lower_words[i] + high_guard + last_bits[i] * Q[child_depth - 1]
        + Q[child_depth + 2 + 2 * i]
        for i in range(4)
    ]
    middle = [evaluate(base_word, anchor)] + [evaluate(step_word, anchor)] * 3
    changed = [a + b for a, b in zip(common, middle)]
    phases = []
    for variables in (common, changed):
        signed_counts = [0, 0]
        for bits in product((0, 1), repeat=3):
            value = variables[0] + sum(
                bit * var for bit, var in zip(bits, variables[1:])
            )
            assert 0 <= value <= target
            signed_counts[0] += (-1)**sum(bits) * len(zeckendorf(value))
            signed_counts[1] += (-1)**sum(bits) * len(zeckendorf(target - value))
        phases.append(signed_counts)
    assert tuple(b - a for a, b in zip(*phases)) == phase


def main():
    anchor = 22
    leaves = {}
    pending = [()]
    counts = []
    checked = 0
    for _ in range(4):
        next_pending = []
        accepted = 0
        for prefix in pending:
            for gap in range(2, 8):
                child = prefix + (gap,)
                result = search(child, anchor)
                if result is None:
                    next_pending.append(child)
                else:
                    leaves[child] = result
                    accepted += 1
        counts.append(accepted)
        pending = next_pending
    assert counts == [0, 26, 52, 48]
    assert not pending
    for branch in product(range(2, 8), repeat=4):
        assert sum(branch[:j] in leaves for j in range(1, 5)) == 1

    for prefix, witnesses in leaves.items():
        target_word = tuple(accumulate(prefix))
        for witness in witnesses:
            verify_second_anchor(target_word, witness, anchor + 1)
            for tail_sign in (0, 1):
                verify_full_digit_cube(target_word, witness, anchor, tail_sign)
                checked += 1

    for gap in range(8, 41):
        target_word = (gap,)
        phases = []
        for base_word in ((), (gap - 6,)):
            step_word = (gap - 3,)
            vertices = []
            for j in range(4):
                value = evaluate(base_word, anchor) + j * evaluate(step_word, anchor)
                reflected = evaluate(target_word, anchor) - value
                pair = tuple(
                    tuple(i - anchor for i in zeckendorf(integer))
                    for integer in (value, reflected)
                )
                assert all(2 <= i <= gap for word in pair for i in word)
                vertices.append(pair)
            phase = phase_change(vertices)
            phases.append(phase)
            witness = (base_word, step_word, vertices, phase)
            verify_second_anchor(target_word, witness, anchor + 1)
            for tail_sign in (0, 1):
                verify_full_digit_cube(target_word, witness, anchor, tail_sign)
                checked += 1
        assert phases == [(1, -1), (-1, 2)]

    print(f"Short-gap leaves by depth: {counts}. All 1296 branches meet one leaf.")
    print("Checked single gaps 8 through 40 and all witnesses at consecutive anchors.")
    print(f"Independent true-digit verification: {checked} paired cubes with nonnegative reflections.")


if __name__ == "__main__":
    main()
