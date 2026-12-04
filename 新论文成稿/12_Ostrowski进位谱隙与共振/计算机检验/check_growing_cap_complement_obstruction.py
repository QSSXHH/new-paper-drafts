"""Exact replay of the high-cap complement recurrence and Haar identity."""

from collections import Counter
from fractions import Fraction
from itertools import product


def continuants(caps):
    q, p = [1], [0]
    previous_q, previous_p = 0, 1
    for cap in caps:
        q.append(cap * q[-1] + previous_q)
        p.append(cap * p[-1] + previous_p)
        previous_q, previous_p = q[-2], p[-2]
    return q, p


def word(n, q, caps):
    digits = [0] * len(caps)
    for i in range(len(caps) - 1, -1, -1):
        digits[i], n = divmod(n, q[i])
        assert 0 <= digits[i] <= caps[i] - int(i == 0)
    assert n == 0
    for i in range(1, len(caps)):
        if digits[i] == caps[i]:
            assert digits[i - 1] == 0
    return digits


def direct_laws(l, j, q, caps, sums):
    t, n = q[l] - 2, q[l] + q[l - 1] - 2
    base = sum(caps[j:l]) - (j == 0)
    a = Counter(base - 1 - sums[x] - sums[t - x] for x in range(t + 1))
    b = Counter(base - sums[x] - sums[n - x] for x in range(q[l - 1] - 1, q[l]))
    c = Counter(base - sums[x] - sums[n - x] for x in range(n + 1))
    return a, b, c


def shift(law, scale, step=0):
    return Counter({key + step: scale * count for key, count in law.items()})


def check_integer(caps, counts):
    q, _ = continuants(caps)
    lmax = len(caps) - 1
    largest = q[lmax] + q[lmax - 1] - 2
    digits = [word(n, q, caps) for n in range(largest + 1)]
    for j in range(lmax - 1):
        sums = [sum(a[j:]) for a in digits]
        laws = [None] + [direct_laws(l, j, q, caps, sums) for l in range(1, lmax + 1)]
        for l in range(max(3, j + 2), lmax + 1):
            a, b = caps[l - 1], caps[l - 2]
            earlier_b, earlier_a = laws[l - 1][1], laws[l - 2][0]
            assert laws[l][0] == shift(earlier_b, a) + shift(earlier_a, a + 1, b)
            assert laws[l][1] == shift(earlier_b, a - 1) + shift(earlier_a, a, b) + Counter({0: 2})
            assert laws[l][2] == laws[l][1] + shift(laws[l - 1][0], 2, a)
            counts["signed_exact_integer_law_equalities"] += 3


def circle_open_interval(lo, hi, label):
    assert 0 < hi - lo < 1
    width = hi - lo
    lo %= 1
    hi = lo + width
    if hi <= 1:
        return [(lo, hi, label)]
    return [(lo, Fraction(1), label), (Fraction(0), hi - 1, label)]


def check_haar(h, l, counts):
    # Exact finite rational test of the open cells, with future caps beyond l.
    caps = (1,) + (h,) * l + (2, h + 1, 3)
    q, p = continuants(caps)
    alpha = Fraction(p[-1], q[-1])
    e = abs(q[l] * alpha - p[l])
    ep = abs(q[l - 1] * alpha - p[l - 1])
    u = -2 * alpha
    orientation = (-1) ** l
    n = q[l] + q[l - 1] - 2
    digits = [word(m, q, caps) for m in range(n + 1)]
    sums = [sum(d) for d in digits]
    partition = []
    for m in range(q[l]):
        flag = int(digits[m][l - 1] > 0)
        boundaries = sorted((-orientation * e, orientation * (ep - flag * e)))
        lo, hi = (m * alpha + root for root in boundaries)
        partition.extend(circle_open_interval(lo, hi, sums[m]))
    partition.sort()
    assert partition[0][0] == 0 and partition[-1][1] == 1
    assert all(left[1] == right[0] for left, right in zip(partition, partition[1:]))
    reflected = sorted(
        part for lo, hi, s in partition for part in circle_open_interval(u - hi, u - lo, s)
    )
    exact = Counter()
    i = j = 0
    while i < len(partition) and j < len(reflected):
        lo, hi, a = partition[i]
        lo_r, hi_r, b = reflected[j]
        overlap = min(hi, hi_r) - max(lo, lo_r)
        if overlap > 0:
            exact[a + b] += overlap
        i += hi <= hi_r
        j += hi_r <= hi

    a, b, _ = direct_laws(l, 0, q, caps, sums)
    earlier_a, _, _ = direct_laws(l - 1, 0, q, caps, sums)
    base = h * (l - 1)
    predicted = Counter({base: 2 * e})
    for law, mass, center in ((a, e, base - 1),
                              (b, ep - e, base),
                              (earlier_a, ep, base - h - 1)):
        for defect, multiplicity in law.items():
            predicted[center - defect] += mass * multiplicity
    assert exact == predicted and sum(exact.values()) == 1
    counts["exact_haar_partition_atoms"] += len(partition)
    counts["exact_haar_laws"] += 1


def check_alternating_character(h, counts):
    a0, a1, b1 = 0, h, h + 1
    for l in range(3, 400):
        a = h * b1 - (h + 1) * a0
        b = (h - 1) * b1 - h * a0 + 2
        assert 0 <= a <= 2 * b and b >= (h - 5) * b1
        assert 2 * (b - 2 * a1) >= b
        a0, a1, b1 = a1, a, b
        counts["exact_long_alternating_character_steps"] += 1


def check_even_target(h, counts):
    caps = (2, 3, 1) + (h,) * 9 + ((1,) * 7 + (h,) * 6) * 3 + (h,) * 12
    q, _ = continuants(caps)
    candidates = range(len(caps) - 4, len(caps) - 1)
    even = [l for l in candidates if not (q[l] + q[l - 1]) % 2]
    assert len(even) == 1
    l, = even
    target = q[l] + q[l - 1] - 2
    assert target % 2 == 0 and q[l] <= target < q[l + 1]
    counts["exact_even_physical_target_intervals"] += 1


def main():
    counts = Counter()
    for caps in product((1, 2, 3), repeat=6):
        check_integer(caps, counts)
    for h in (16, 19, 23):
        for l in (3, 4):
            check_haar(h, l, counts)
    for h in (16, 17, 33, 101, 1001):
        check_alternating_character(h, counts)
    for h in (17, 33, 101):
        check_even_target(h, counts)
    for name, count in sorted(counts.items()):
        print(f"{name}: {count}")
    print("All replay inequalities use exact integer or rational arithmetic.")


if __name__ == "__main__":
    main()
