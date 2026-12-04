"""Exact checks for the frequency geometry in the v122 audit."""

from functools import lru_cache
from fractions import Fraction as Q
from itertools import product


def union_length(bands):
    """Return the length of a finite interval union."""
    length = Q(0)
    right = Q(0)
    for start, end in sorted(bands):
        length += max(Q(0), end - max(right, start))
        right = max(right, end)
    return length


def reflected_length(bands):
    """Evaluate reflected coverage directly and by the integral identity."""
    endpoints = sorted({Q(0), *(endpoint for band in bands for endpoint in band)})
    prefix = [Q(0)]
    intervals = []
    for start, end in zip(endpoints, endpoints[1:]):
        count = sum(left <= start and end <= right for left, right in bands)
        intervals.append((start, end, count))
        prefix.append(prefix[-1] + (count - 1) * (end - start))

    reflected = []
    future_peak = prefix[-1]
    for index in reversed(range(len(intervals))):
        start, end, count = intervals[index]
        if count:
            reflected.append((start, end))
        else:
            threshold = max(start, start + prefix[index] - future_peak)
            if threshold < end:
                reflected.append((threshold, end))
        future_peak = max(future_peak, prefix[index])

    length = union_length(reflected)
    total = sum(end - start for start, end in bands)
    assert length == total - max(prefix)
    return length


def maximum_disjoint_pair_length(bands, bases):
    """Try every order of singleton and disjoint overlapping cross-base pairs."""
    clusters = {
        1 << index: interval
        for index, interval in enumerate(bands)
    }
    for first, (left_a, right_a) in enumerate(bands):
        for second, (left_b, right_b) in enumerate(bands[:first]):
            if bases[first] == bases[second]:
                continue
            if max(left_a, left_b) >= min(right_a, right_b):
                continue
            mask = (1 << first) | (1 << second)
            clusters[mask] = (left_a + left_b - min(right_a, right_b),
                              max(right_a, right_b))

    def height(used):
        return max(
            (right for index, (_, right) in enumerate(bands) if used & (1 << index)),
            default=Q(0),
        )

    @lru_cache(maxsize=None)
    def extend(used):
        right = height(used)
        candidates = [Q(0)]
        for mask, (start, end) in clusters.items():
            if not used & mask:
                gain = max(Q(0), end - max(right, start))
                candidates.append(gain + extend(used | mask))
        return max(candidates)

    return extend(0)


def alternate_example():
    lower = Q(19, 12)
    upper = Q(8, 5)
    assert 2**19 < 3**12
    assert 3**5 < 2**8
    for ratio in (lower, (lower + upper) / 2, upper):
        # The signs below are affine in ratio, so the endpoints certify them
        # for the entire bracket around the true irrational logarithm.
        assert 9 * ratio > 14
        assert 9 * ratio < 17 < 12 * ratio
        assert 12 * ratio < 14 * ratio
        assert 17 < 14 * ratio < 17 * ratio < 28
        assert 12 < 17 - 3 * ratio < 14
        bands = [
            (Q(0), Q(9, 28)),
            (9 * ratio / 28, 12 * ratio / 28),
            (Q(12, 28), Q(14, 28)),
            (14 * ratio / 28, 17 * ratio / 28),
            (Q(17, 28), Q(1)),
        ]
        assert maximum_disjoint_pair_length(bands, (2, 3, 2, 3, 2)) == Q(25, 28)
        assert reflected_length(bands) == 1
    print("2-3-2-3-2 example: disjoint pair rate = 25/28, reflected rate = 1")


def small_geometry_checks():
    """Check the coverage and its integral identity over rational partitions."""
    scales = (Q(1), Q(19, 12), Q(8, 5))
    count = 0
    for length in range(1, 8):
        for assignment in product(scales, repeat=length):
            bands = [
                (scale * index / length, scale * (index + 1) / length)
                for index, scale in enumerate(assignment)
            ]
            assert reflected_length(bands) >= 1
            count += 1
    print(f"Reflected rate >= 1 in {count} rational geometries")


def arithmetic_checks():
    """Check coprime separation and the relation after same-base merger."""
    denominators = (2**8, 3**7, 5**5)
    coefficient_values = range(-2, 3)
    groups = 0
    for coefficients in product(coefficient_values, repeat=len(denominators)):
        total = sum(Q(c, d) for c, d in zip(coefficients, denominators))
        assert (total.denominator == 1) == all(c == 0 for c in coefficients)
        groups += 1

    first = Q(1, 2**3)
    second = first + Q(1, 2**8)
    third = second + Q(1, 2**16)
    distinct = (first, second, third, third + Q(1, 2**24))
    repeated = (first, second, second, second + Q(1, 2**24))
    linear_relations = 0
    for coefficients in product(coefficient_values, repeat=len(distinct)):
        if sum(coefficients):
            continue
        unique_sum = sum(c * x for c, x in zip(coefficients, distinct))
        repeated_sum = sum(c * x for c, x in zip(coefficients, repeated))
        assert (unique_sum == 0) == all(c == 0 for c in coefficients)
        a, b, c, d = coefficients
        assert (repeated_sum == 0) == (a == 0 and b + c == 0 and d == 0)
        linear_relations += 1
    print(f"Arithmetic: {groups} coprime groups, {linear_relations} relations per nested system")


if __name__ == "__main__":
    alternate_example()
    small_geometry_checks()
    arithmetic_checks()
