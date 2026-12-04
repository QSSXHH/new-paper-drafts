from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, isqrt


def continuants(caps):
    q = [1]
    p = [0]
    old_q, old_p = 0, 1
    for cap in caps:
        old_q, next_q = q[-1], cap * q[-1] + old_q
        old_p, next_p = p[-1], cap * p[-1] + old_p
        q.append(next_q)
        p.append(next_p)
    return q, p


def word(n, q, caps):
    result = [0] * len(caps)
    for i in reversed(range(len(caps))):
        result[i], n = divmod(n, q[i])
    assert n == 0 and result[0] < caps[0]
    assert all(0 <= a <= cap for a, cap in zip(result, caps))
    assert all(a < caps[i] or result[i - 1] == 0
               for i, a in enumerate(result) if i)
    return result


def high_path_counts(h, caps, j, q, p, v, floor_label):
    paths = Counter({("F", v % h, floor_label % h, 0, 0, 0): 1})
    for i in reversed(range(j, len(caps))):
        c = caps[i]
        edges = {
            "F": (("G", c - 1, range(c)), ("C", c, range(c + 1))),
            "G": (("G", c, range(1, c)), ("C", c + 1, range(1, c + 1))),
            "C": (("F", 0, range(1)),),
        }
        new = Counter()
        for (s, r, t, j0, j1, diff), weight in paths.items():
            for out, pair_sum, first_digits in edges[s]:
                skip = s == "C"
                for a in first_digits:
                    key = (out, (r + a * q[i]) % h, (t + a * p[i]) % h,
                           j0 + (skip and c == h), j1 + (skip and c == h + 1),
                           diff + 2 * a - pair_sum)
                    new[key] += weight
        paths = new
    return Counter({key[1:]: value for key, value in paths.items() if key[0] == "G"})


def check_lock(h, caps, j):
    depth = len(caps)
    q, p = continuants(caps)
    q_ext, p_ext = continuants(caps + (h, h + 1) * 12)
    brackets = ((p_ext[-2], q_ext[-2]), (p_ext[-1], q_ext[-1]))

    def floor_alpha(a):
        left, right = (a * pn // qn for pn, qn in brackets)
        assert left == right
        return left

    def compare(a, b):
        left, right = (a * pn - b * qn for pn, qn in brackets)
        if left == right == 0:
            return 0
        assert left * right >= 0
        return 1 if max(left, right) > 0 else -1

    n_target = q[-1] - 1
    v0, v1 = q[j] - 1, q[j - 1]
    floor0 = sum(a * pi for a, pi in zip(word(v0, q[:j], caps[:j]), p))
    groups = defaultdict(dict)
    observed = Counter()
    for n in range(n_target + 1):
        floors = floor_alpha(n + 1)
        left = compare(n + 1 - q[j] - q[-1], floors - p[j] - p[-1])
        right = compare(-n - 1 - q[j - 1], -floors - p[j - 1])
        in_arc = left > 0 and right > 0
        low_match = False
        if in_arc:
            other = n_target - n
            a = word(n, q[:-1], caps)
            b = word(other, q[:-1], caps)
            low_match = (sum(x * qi for x, qi in zip(a[:j], q)) == v0 and
                         sum(x * qi for x, qi in zip(b[:j], q)) == v1)
            assert low_match
            assert floors == sum(x * pi for x, pi in zip(a, p))
            assert floors + floor_alpha(other + 1) == p[-1]
            j0 = sum(caps[i] == h and a[i] == b[i] == 0 for i in range(j, depth))
            j1 = sum(caps[i] == h + 1 and a[i] == b[i] == 0 for i in range(j, depth))
            assert sum(a[j:]) + sum(b[j:]) + h * j0 + (h + 1) * j1 == sum(caps[j:]) - 1
            r, t = n % h, floors % h
            observed[r, t, j0, j1, sum(a[j:]) - sum(b[j:])] += 1
            groups[r, t].setdefault((sum(a) % h, sum(b) % h), n)
    assert observed == high_path_counts(h, caps, j, q, p, v0, floor0)
    witness = None
    if n_target % 2 == 0:
        for (r, t), colors in groups.items():
            if gcd(r * (n_target - r), h) == 1 and len(colors) >= 2:
                choices = sorted(colors.items())[:2]
                witness = (h, n_target, j, r, t, choices)
                break
    return n_target + 1, sum(observed.values()), len(observed), witness


def check_retained_union(h, radius):
    segments = []
    half = Fraction(1, 2)
    for a in range(-h, h + 1):
        l0 = max(-half, (a - radius) / h)
        r0 = min(half, (a + radius) / h)
        if l0 >= r0:
            continue
        from_b = ((h + 1) * l0 - radius).__floor__()
        to_b = ((h + 1) * r0 + radius).__ceil__()
        for b in range(from_b, to_b + 1):
            l1 = max(l0, (b - radius) / (h + 1))
            r1 = min(r0, (b + radius) / (h + 1))
            if l1 < r1:
                assert -2 * radius <= l1 < r1 <= 2 * radius
                segments.append((l1, r1))
    segments.sort()
    assert all(a[1] <= b[0] for a, b in zip(segments, segments[1:]))
    assert len(segments) <= 3 + 4 * h * radius
    assert sum(b - a for a, b in segments) <= (3 + 4 * h * radius) * 2 * radius / h
    return len(segments)


def main():
    examples = [
        (2, (2, 3) * 3, 2),
        (3, (3, 4) * 3, 2),
        (4, (4, 5) * 3, 2),
        (5, (5, 6) * 3, 2),
        (6, (6, 7) * 2, 2),
        (4, (4, 5, 5, 5, 4, 4), 2),
    ]
    inspected = locked = lattice_entries = 0
    witness = None
    for h, caps, j in examples:
        total, active, entries, example = check_lock(h, caps, j)
        inspected += total
        locked += active
        lattice_entries += entries
        if witness is None and example is not None:
            witness = example
    assert witness is not None
    cases = [check_retained_union(h, radius)
             for h in (8, 47, 101, 301, 601)
             for radius in (Fraction(1, 32 * h), Fraction(1, 5 * h),
                            Fraction(1, h), Fraction(1, 8 * isqrt(h)))]
    print(f"exact physical targets: {len(examples)}")
    print(f"exact integer samples inspected: {inspected}")
    print(f"exact locked labels compared to true path: {locked}")
    print(f"exact physical residue/skip/difference entries: {lattice_entries}")
    print(f"fixed-physical-residue color counterexample: {witness}")
    print(f"exact retained sum-frequency unions: {len(cases)}, {sum(cases)} components")


if __name__ == "__main__":
    main()
