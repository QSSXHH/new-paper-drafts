"""Exact finite dictionary for uniform Fibonacci reflection-window contraction.

A pair of integers records the coefficients of q_ell and q_(ell+1).
The search accepts a target only after finding two cube phase vectors
with determinant +1 or -1. No numerical approximation is used.
"""

from functools import cache
from itertools import accumulate


ZERO = (0, 0)
WEIGHTS = (1, -3, 3, -1)
SHORT_GAPS = range(2, 8)


def fibonacci_coefficients(last):
    result = [(1, 0), (0, 1)]
    for _ in range(2, last + 1):
        result.append(add(result[-2], result[-1]))
    return result


def add(first, second):
    return first[0] + second[0], first[1] + second[1]


def subtract(first, second):
    return first[0] - second[0], first[1] - second[1]


def scale(factor, value):
    return factor * value[0], factor * value[1]


def determinant(first, second):
    return first[0] * second[1] - first[1] * second[0]


@cache
def legal_words(last):
    coefficients = fibonacci_coefficients(last)
    words = {}

    def visit(index, previous_one, value, digits):
        if index > last:
            assert value not in words
            words[value] = digits
            return
        visit(index + 1, False, value, digits)
        if not previous_one:
            visit(index + 1, True, add(value, coefficients[index]), (*digits, index))

    visit(2, False, ZERO, ())
    ordered = sorted(words, key=lambda value: (value[1], value[0]))
    return coefficients, words, ordered


def vertex_words(base, step, target, words):
    pairs = []
    for level in range(4):
        forward = add(base, scale(level, step))
        reflected = subtract(target, forward)
        if forward not in words or reflected not in words:
            return None
        pairs.append((words[forward], words[reflected]))
    return pairs


def phase_vector(pairs):
    return tuple(sum(weight * len(pair[side]) for weight, pair in zip(WEIGHTS, pairs)) for side in (0, 1))


def search(gaps):
    positions = tuple(accumulate(gaps))
    coefficients, words, ordered = legal_words(positions[-1])
    target = ZERO
    for index in positions:
        target = add(target, coefficients[index])
    allowed = [value for value in ordered if subtract(target, value) in words]
    previous = {}
    for base in allowed:
        for step in allowed:
            if step == ZERO:
                continue
            if add(base, scale(3, step))[1] > target[1]:
                break
            pairs = vertex_words(base, step, target, words)
            if pairs is None:
                continue
            phase = phase_vector(pairs)
            if phase == ZERO or phase in previous:
                continue
            witness = words[base], words[step], phase
            for other_phase, other_witness in previous.items():
                if abs(determinant(phase, other_phase)) == 1:
                    return verify_witnesses(positions, (other_witness, witness))
            previous[phase] = witness
    return None


def verify_witnesses(positions, witnesses):
    coefficients, words, _ = legal_words(positions[-1])
    target = ZERO
    for index in positions:
        target = add(target, coefficients[index])
    for base_word, step_word, expected_phase in witnesses:
        values = []
        for word in (base_word, step_word):
            value = ZERO
            for index in word:
                value = add(value, coefficients[index])
            assert words[value] == word
            values.append(value)
        pairs = vertex_words(*values, target, words)
        assert pairs is not None
        assert phase_vector(pairs) == expected_phase
    assert abs(determinant(witnesses[0][2], witnesses[1][2])) == 1
    return witnesses


def main():
    pending = [()]
    accepted_counts = []
    pending_counts = []
    largest_offset = phase_bound = 0
    for length in range(1, 5):
        next_pending = []
        accepted = 0
        for prefix in pending:
            for gap in SHORT_GAPS:
                gaps = (*prefix, gap)
                witnesses = search(gaps)
                if witnesses is None:
                    next_pending.append(gaps)
                    continue
                largest_offset = max(largest_offset, sum(gaps))
                phase_bound = max(phase_bound, *(abs(entry) for record in witnesses for entry in record[2]))
                accepted += 1
        print(f"{length} gaps: accepted {accepted}, unresolved {next_pending}")
        pending = next_pending
        accepted_counts.append(accepted)
        pending_counts.append(len(pending))
    assert not pending
    assert accepted_counts == [0, 26, 52, 48]
    assert pending_counts == [6, 10, 8, 0]
    assert largest_offset == 16 and phase_bound == 7

    single = verify_witnesses((8,), (((), (5,), (1, -1)), ((2,), (5,), (-1, 2))))
    print(f"Single target at offset 8: {single}")
    print(f"Short-gap leaves: {sum(accepted_counts)}; largest offset {largest_offset}; phase bound {phase_bound}.")
    print("Every finite branch passed the exact integer determinant check.")


if __name__ == "__main__":
    main()
