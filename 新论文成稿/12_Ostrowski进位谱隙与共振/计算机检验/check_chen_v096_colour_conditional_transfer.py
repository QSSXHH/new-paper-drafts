"""Exact replay of the end-cell geometry and the upper-word variance cliff."""

from fractions import Fraction
from itertools import groupby


def convergent_denominators(caps):
    q = [1]
    previous = 0
    for cap in caps:
        previous, new = q[-1], cap * q[-1] + previous
        q.append(new)
    return q


def greedy_word(value, caps, denominators):
    remainder = value
    word = [0] * len(caps)
    for i in range(len(caps) - 1, -1, -1):
        word[i], remainder = divmod(remainder, denominators[i])
    assert remainder == 0
    assert word[0] < caps[0]
    for i in range(1, len(caps)):
        assert word[i] <= caps[i]
        assert word[i] < caps[i] or word[i - 1] == 0
    return tuple(word)


def variance(sums):
    mean = Fraction(sum(sums), len(sums))
    second = Fraction(sum(value * value for value in sums), len(sums))
    return second - mean * mean


def replay_boundary_cliffs():
    cases = 0
    word_pairs = 0
    checks = 0
    for caps in (
        (3, 2, 4, 3, 5, 2, 6, 4),
        tuple(range(2, 10)),
        (2, 3, 2, 4, 2, 5, 3, 6, 3),
    ):
        q = convergent_denominators(caps)
        depth = len(caps)
        outside_label = q[depth - 1]
        outside_word = (0,) * (depth - 1) + (1,)
        for v in range(3, depth - 1):
            target = 2 * outside_label + 2 * q[v]
            assert q[depth - 1] <= target < q[depth]
            assert target % 2 == 0
            for k in range(v - 2, 0, -2):
                high_positions = range(k + 1, v, 2)
                assert sum(caps[i] * q[i] for i in high_positions) == q[v] - q[k]
                assert q[v] + q[k] < q[v + 1]
                gap = sum(caps[i] for i in high_positions) - 1
                band_starts = sorted({0, k // 2, k})
                sums = {start: ([], []) for start in band_starts}
                for suffix in range(q[k]):
                    n_left = outside_label + q[v] - q[k] + suffix
                    n_right = outside_label + q[v] + suffix
                    left = greedy_word(n_left, caps, q)
                    right = greedy_word(n_right, caps, q)
                    assert left[:k] == right[:k] == greedy_word(suffix, caps, q)[:k]
                    assert left[k] == 0
                    assert all(left[i] == caps[i] for i in high_positions)
                    assert right[v] == 1
                    assert left[v + 1 :] == right[v + 1 :] == outside_word[v + 1 :]
                    for n in (n_left, n_right):
                        other = greedy_word(target - n, caps, q)
                        assert other[v + 1 :] == outside_word[v + 1 :]
                    for start, (left_sums, right_sums) in sums.items():
                        a = sum(left[start : v + 1])
                        b = sum(right[start : v + 1])
                        assert a - b == gap
                        left_sums.append(a)
                        right_sums.append(b)
                        checks += 1
                    word_pairs += 1
                for a, b in sums.values():
                    assert variance(a + b) - variance(a) == Fraction(gap * gap, 4)
                cases += 1
    return cases, word_pairs, checks


def replay_refined_upper_cells():
    caps = (3, 4, 2, 5, 3, 4, 6)
    q = convergent_denominators(caps)
    words = [greedy_word(n, caps, q) for n in range(q[-1])]
    single_count = 0
    pair_count = 0
    thin_count = 0
    for k in range(2, len(caps) - 1):
        for word, fibre in groupby(words, key=lambda row: row[k:]):
            width = sum(1 for _ in fibre)
            assert width == (q[k - 1] if word[0] == caps[k] else q[k])
            single_count += 1
        for target in (2 * q[-2], 4 * q[-2], q[-1] - 1 - (q[-1] - 1) % 2):
            assert target < len(words)
            lo, hi = target // 5, 4 * target // 5
            pairs = ((words[n][k:], words[target - n][k:]) for n in range(lo, hi))
            widths = [sum(1 for _ in fibre) for _, fibre in groupby(pairs)]
            assert sum(widths) == hi - lo
            assert max(widths) <= q[k]
            assert len(widths) <= 2 * ((hi - lo) // q[k - 1] + 2)
            threshold = max(1, q[k] // 5)
            thin = [width for width in widths if width < threshold]
            assert sum(thin) <= len(widths) * threshold
            pair_count += len(widths)
            thin_count += len(thin)
    return single_count, pair_count, thin_count


def check_exponents():
    lock_exponent = Fraction(1, 10**10)
    discard_exponent = Fraction(1, 10**9)
    angular_comparison_exponent = Fraction(1, 10**5 * 1280)
    marked_bottom, marked_top = Fraction(1, 4), Fraction(1, 2)
    angle_height_exponent = lock_exponent + 3 * discard_exponent
    assert angle_height_exponent < min(marked_bottom, angular_comparison_exponent)
    assert marked_top + discard_exponent < 1
    assert angle_height_exponent + Fraction(16, 10**5) < 1
    fejer_power = 4
    assert (2 * fejer_power - 1) * discard_exponent > angle_height_exponent

    eta = Fraction(6, 25)
    old_exponent = Fraction(5, 2) * eta - Fraction(1, 2)
    revised_exponent = 2 * eta - Fraction(1, 2)
    cliff_ratio_exponent = 2 * eta - eta
    assert old_exponent == Fraction(1, 10)
    assert revised_exponent == -Fraction(1, 50)
    assert cliff_ratio_exponent > 0
    return eta, old_exponent, revised_exponent


def main():
    cases, pairs, variance_checks = replay_boundary_cliffs()
    single, cells, thin = replay_refined_upper_cells()
    eta, old, revised = check_exponents()
    print(f"cliff configurations: {cases}, paired exact words: {pairs}")
    print(f"high-end sum checks: {variance_checks}, variance increments: exact")
    print(f"single-leg upper cells: {single}, two-leg cells: {cells}, thin cells: {thin}")
    print("thin-angle, Fejer-tail and two-excluded-arc exponent checks: passed")
    print(f"eta={eta}, old exponent {old}, conditional exponent {revised} before log factor")


if __name__ == "__main__":
    main()
