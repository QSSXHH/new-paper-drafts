"""Exact Haar distribution and coupling checks for the square-scale law."""

from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path


geometry = run_path(str(Path(__file__).with_name('check_chen_v086_minus_one_carry_geometry.py')))
continuants, irrational, errors, digits, overlaps, prefix, verify_pair = (
    geometry[key] for key in ('continuants', 'irrational', 'errors', 'digits', 'overlaps',
                              'cylinder_prefix', 'verify_true_pair'))
G, G0, X, W, Y, Z = (geometry[key] for key in ('G', 'G0', 'X', 'W', 'Y', 'Z'))


def magnitude(number):
    return -number if number.sign() < 0 else number


def checked_model(caps, lock, terminal):
    depth = terminal + 2
    q, p = continuants(caps)
    alpha = irrational(caps, tail=4)
    error = errors(alpha, q, p)
    target = q[depth] - 1 - sum(q[lock:depth])
    lower_words = (q[lock] - 1, q[lock - 1])
    tables = {}
    for r in range(lock, terminal + 1):
        table = {}
        for pair, (width, midpoint) in overlaps(alpha, q, error, r, target).items():
            words = [digits(value, q[:r + 1]) for value in pair]
            if tuple(prefix(word, q, lock) for word in words) != lower_words:
                continue
            _, _, kind = verify_pair(alpha, q, error, lock, r, depth, target, pair, width, midpoint)
            table[pair] = (kind, width)
        tables[r] = table
    volume = tables[lock][lower_words][1]
    zero = alpha.lift(0)
    actual = defaultdict(lambda: zero)
    bad = zero
    marks_checked = 0
    baseline = sum(cap - 1 for cap in caps[lock:terminal])
    for pair, (_, width) in tables[terminal].items():
        words = [digits(value, q[:terminal + 1]) for value in pair]
        kinds = [tables[r][tuple(prefix(word, q, r) for word in words)][0]
                 for r in range(lock, terminal + 1)]
        deviation = sum(sum(word[lock:]) for word in words) - baseline
        actual[deviation] += width / volume
        if kinds[-1] not in (G, G0) or Z in kinds:
            bad += width / volume
            continue
        marked = sum(caps[r + 2] - caps[r + 1]
                     for r in range(lock, terminal - 2) if kinds[r + 1 - lock] == X)
        assert deviation == marked
        marks_checked += int(marked != 0)

    candidate = {0: alpha.lift(1)}
    mismatch = zero
    for r in range(lock, terminal - 2):
        e, previous, future = (-1)**r * error[r], (-1)**(r - 1) * error[r - 1], (-1)**(r + 1) * error[r + 1]
        eta = e + (-1)**r * (error[depth] - sum(error[r:depth]))
        next_eta = future + (-1)**(r + 1) * (error[depth] - sum(error[r + 1:depth]))
        prob = (caps[r] - 1) * next_eta / (previous - eta)
        for kind, width in tables[r].values():
            actual_prob = {G: prob, G0: (caps[r] - 1) * next_eta / previous,
                           Y: (caps[r] - 2) * next_eta / (previous - e + eta)}.get(kind, zero)
            mismatch += width * magnitude(actual_prob - prob) / volume
        rate = Fraction(1, caps[r + 1] * caps[r + 2])
        assert magnitude(prob - rate) < Fraction(10, min(caps)) * rate
        mark = caps[r + 2] - caps[r + 1]
        update = defaultdict(lambda: zero)
        for value, mass in candidate.items():
            update[value] += (1 - prob) * mass
            update[value + mark] += prob * mass
        candidate = update

    distance = sum(magnitude(actual[i] - candidate.get(i, zero))
                   for i in actual.keys() | candidate.keys()) / 2
    assert (distance - mismatch - bad).sign() <= 0
    assert marks_checked
    return len(tables[terminal]), marks_checked


def check_alternation():
    count = 0
    for height in (16, 31, 64, 111):
        for second in (height + 1, 2 * height + 1, 5 * height):
            length = height**2
            marks = [0, 0]
            for start in (0, 1):
                for r in range(start, start + length - 2):
                    left, right = ((height, second) if (r + 1) % 2 == 0 else (second, height))
                    marks[int(right > left)] += Fraction(1, left * right)
            assert marks[0] == marks[1] == Fraction(length - 2, height * second)
            count += 1
    return count


if __name__ == '__main__':
    cases = (([4, 7] * 5, 1, 5), ([6, 4, 7, 5, 8, 4, 6, 5, 6], 1, 5))
    checked = [checked_model(*case) for case in cases]
    print(f'{sum(label for label, _ in checked)} exact terminal Haar cells and '
          f'{sum(mark for _, mark in checked)} realized nonzero adjacent marks')
    print(f'{len(cases)} exact marginal total-variation checks and {check_alternation()} alternating rate checks')
