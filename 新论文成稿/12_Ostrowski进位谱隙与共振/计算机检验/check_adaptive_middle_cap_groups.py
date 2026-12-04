"""Exact checks for adaptive cap groups and the deleted-set concentration budget."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path


here = Path(__file__).resolve().parent
single = run_path(str(here / "check_single_middle_cap_colour.py"), run_name="single_site")
EventuallyPeriodic = single["EventuallyPeriodic"]
DefectTiles = single["DefectTiles"]
plus, minus, scale, integer, sign = (single[k] for k in ("plus", "minus", "scale", "integer", "sign"))


def group_by_cutoff(q, sites, ratio):
    groups = []
    for site in sites:
        if not groups or q[site] > ratio * q[groups[-1][-1]]:
            groups.append([site])
        else:
            groups[-1].append(site)
    return tuple(map(tuple, groups))


def transition(caps, first, last):
    u, v = (1, 0), (0, 1)
    for cap in caps[first:last]:
        u, v = tuple(cap * x + y for x, y in zip(u, v)), u
    return u, v


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def group_label(alpha, group, modes, counts):
    first = group[0]
    anchor_q = alpha.q[first], alpha.q[first - 1]
    anchor_p = alpha.p[first], alpha.p[first - 1]
    pullback = [0, 0]
    exact_q, exact_p = 0, 0
    for site, mode in zip(group, modes):
        matrix = transition(alpha.caps, first, site)
        assert abs(matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]) == 1
        actual_q = alpha.q[site], alpha.q[site - 1]
        actual_p = alpha.p[site], alpha.p[site - 1]
        assert tuple(dot(row, anchor_q) for row in matrix) == actual_q
        assert tuple(dot(row, anchor_p) for row in matrix) == actual_p
        for index in (0, 1):
            pullback[index] += dot(mode, (matrix[0][index], matrix[1][index]))
        exact_q += dot(mode, actual_q)
        exact_p += dot(mode, actual_p)
    assert dot(pullback, anchor_q) == exact_q and dot(pullback, anchor_p) == exact_p
    assert bool(exact_q) == any(pullback)
    if not exact_q and any(any(mode) for mode in modes):
        counts["retained nontrivial within-group zero relations"] += 1
    return exact_q, exact_p


def exact_group_test(counts):
    sites = (70, 71, 88, 145, 146)
    caps = tuple(1 if i == 0 or i in sites else 2 for i in range(250))
    alpha = EventuallyPeriodic(caps, (1, 2), depth=255)
    groups = group_by_cutoff(alpha.q, sites, 2**32)
    assert groups == ((70, 71, 88), (145, 146))
    assert 4 * alpha.q[71] < alpha.q[88] < 2**32 * alpha.q[71]
    assert alpha.q[145] > 2**32 * alpha.q[88]
    print("Finite adaptive groups:", groups)
    g = 2
    physical = DefectTiles(alpha, sites[0], g)
    digit_positions = (52, 103, 127, 165)
    mode_set = ((0, 0), (1, 0), (-1, 0), (0, 1), (-1, -1))
    for modes in product(mode_set, repeat=len(sites)):
        group_labels = (group_label(alpha, groups[0], modes[:3], counts),
                        group_label(alpha, groups[1], modes[3:], counts))
        if not any(q for q, _ in group_labels):
            assert all(p == 0 for _, p in group_labels)
            continue
        index = next(i for i, (q, _) in enumerate(group_labels) if q)
        first, last = groups[index][0], groups[index][-1]
        for pattern in ((1, -1, 1, -1), (-1, 0, 1, 0), (0, 1, 0, 1)):
            low_label = sum(v * alpha.q[i] for v, i in zip(pattern, digit_positions) if i < first)
            central_carrier = group_labels[index][0]
            assert 4 * g * abs(low_label) < abs(central_carrier)
            low_phase = physical.mod(scale(alpha.value, F(central_carrier, g) + low_label), 1)
            complement = minus(integer(1), low_phase)
            distance = low_phase if sign(minus(low_phase, complement), alpha.rad) < 0 else complement
            high_error = integer(0)
            for coefficient, site in zip(pattern, digit_positions):
                if site > last:
                    high_error = plus(high_error, scale(physical.error(site), coefficient))
            for q, p in group_labels[index + 1:]:
                high_error = plus(high_error, scale(plus(scale(alpha.value, q), integer(-p)), F(1, g)))
            if sign(high_error, alpha.rad) < 0:
                high_error = scale(high_error, -1)
            assert sign(minus(distance, scale(high_error, 4)), alpha.rad) > 0
            assert sum(q for q, _ in group_labels) + g * sum(
                v * alpha.q[i] for v, i in zip(pattern, digit_positions)) != 0
            counts[f"nonzero phase with earliest nonzero group {index + 1}"] += 1


def exact_subset_test(counts):
    caps = (1, 2, 1, 3, 2, 1, 4, 3, 1, 2, 2)
    alpha = EventuallyPeriodic(caps, (1, 3))
    for mask in product((0, 1), repeat=len(caps) - 1):
        size = sum(mask)
        free, forced = F(0), F(0)
        bounds = []
        for site in range(1, len(caps)):
            selected = mask[site - 1]
            spread = selected * caps[site] + abs(free - forced)
            envelope = 4 * (selected + sum(F(mask[j - 1], 2**(site - j - 1))
                                            for j in range(1, site)))
            assert spread <= envelope
            bounds.append(envelope / 4)
            p = F(alpha.q[site - 1], alpha.q[site + 1])
            assert p <= F(1, 2)
            cap = caps[site]
            first_moment = F(alpha.q[site], alpha.q[site + 1]) * sum(range(cap)) + p * cap
            free, forced = (1 - p) * free + p * forced + selected * first_moment, free
        assert sum(x * x for x in bounds) <= 9 * size
        counts["exact noncontiguous deleted sets tested"] += 1


def parameter_budget():
    # K represents log(3k); these integer models test the theorem's identities.
    for K in (10, 30, 100):
        r, k, omega = K**2, K**12, K**2
        certificate = K**11
        w2 = K**9
        L = (k // w2 + K) * K
        assert omega**2 * r * k * K**4 == certificate**2
        assert w2**2 == r * k * K**2 * omega
        assert F(r * L * K, w2) <= F(1, omega) + F(1, K**3)
        assert (r + 1) * L < k // 10
        assert certificate == w2 * K * K
    print("Growing-exception scale and restoration identities passed.")


def main():
    counts = Counter()
    exact_group_test(counts)
    exact_subset_test(counts)
    parameter_budget()
    for label, count in counts.items():
        assert count > 0
        print(f"{label}: {count}")
    print("Adaptive grouping, exact carrier labels and subset concentration checks passed.")


if __name__ == "__main__":
    main()
