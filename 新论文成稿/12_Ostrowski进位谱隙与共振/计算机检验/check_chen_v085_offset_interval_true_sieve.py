from bisect import bisect_right
from fractions import Fraction
from math import gcd


def convergents(caps):
    q, p = [1], [0]
    prior_q, prior_p = 0, 1
    for a in caps:
        next_q = a * q[-1] + prior_q
        next_p = a * p[-1] + prior_p
        prior_q, prior_p = q[-1], p[-1]
        q.append(next_q)
        p.append(next_p)
    return q, p


def word(n, q):
    digits = [0] * len(q)
    for i in reversed(range(len(q))):
        digits[i], n = divmod(n, q[i])
    assert n == 0
    return tuple(digits)


def high_paths(caps, j, top):
    def paths(i, state, first, second):
        if i < j:
            if state == "G":
                yield first[::-1], second[::-1]
            return
        cap = top if i == len(caps) - 1 else caps[i]
        edges = {
            "F": (("G", cap - 1, range(cap)), ("C", cap, range(cap + 1))),
            "G": (("G", cap, range(1, cap)), ("C", cap + 1, range(1, cap + 1))),
            "C": (("F", 0, range(1)),),
        }
        for target, digit_sum, choices in edges[state]:
            for a in choices:
                yield from paths(i - 1, target, first + (a,), second + (digit_sum - a,))
    return set(paths(len(caps) - 1, "F", (), ()))


def compare_form(a, b, brackets):
    x, y = (a * p - b * q for p, q in brackets)
    assert x * y >= 0
    if x == y == 0:
        return 0
    return 1 if max(x, y) > 0 else -1


def check_family(caps, j, cover, all_offsets):
    q, p = convergents(caps + (cover, cover + 1) * 11)
    brackets = ((p[-2], q[-2]), (p[-1], q[-1]))
    depth = len(caps)
    w = q[j] - q[j - 1] - 1
    target0 = q[depth] - 1
    max_value = target0 + w
    base_digits = [word(n, q[:depth + 1]) for n in range(max_value + 1)]
    low = [sum(x * d for x, d in zip(q[:j], digits[:j])) for digits in base_digits]
    floors = []
    for n in range(max_value + 1):
        first, second = ((n + 1) * pn // qn for pn, qn in brackets)
        assert first == second
        floors.append(first)
    g = gcd(*caps[j:])
    det = q[j] * p[j - 1] - q[j - 1] * p[j]
    row0 = (p[j - 1] - p[j]) // det
    row1 = (q[j] - q[j - 1]) // det
    cases = visited = actual_pairs = color_checks = 0
    for c in range(caps[-1] // 2 + 1):
        top = caps[-1] - c
        desired_paths = high_paths(caps, j, top)
        offset_values = range(-w, w + 1) if all_offsets else (-w, -w + 1, -1, 0, 1, w - 1, w)
        for u in offset_values:
            target = target0 - c * q[depth - 1] + u
            if target % 2:
                continue
            cases += 1
            v0 = q[j] - 1 + min(0, u)
            v1 = q[j - 1] + max(0, u)
            assert q[j - 1] <= v0 < q[j] and q[j - 1] <= v1 < q[j]
            p0, p1 = floors[v0], floors[v1]
            floor_total = p0 + p1 + p[depth] - c * p[depth - 1] - p[j] - p[j - 1]
            e_coeff = q[depth] - c * q[depth - 1]
            e_num = p[depth] - c * p[depth - 1]
            observations = set()
            for n in range(target + 1):
                m = target - n
                a, b = n - v0, floors[n] - p0
                left = compare_form(a - e_coeff, b - e_num, brackets)
                right = compare_form(-q[j - 1] - q[j] - a,
                                     -p[j - 1] - p[j] - b, brackets)
                in_angle = left > 0 and right > 0
                on_words = low[n] == v0 and low[m] == v1
                assert on_words == in_angle
                if on_words:
                    assert floors[n] + floors[m] == floor_total
                    z0, z1 = base_digits[n], base_digits[m]
                    assert z0[-1] == z1[-1] == 0
                    upper0, upper1 = z0[j:-1], z1[j:-1]
                    observations.add((upper0, upper1))
                    skip_loss = sum(caps[i] for i in range(j, depth - 1)
                                    if z0[i] == z1[i] == 0)
                    assert sum(upper0) + sum(upper1) + skip_loss == top - 1 + sum(caps[j:-1])
                    for value, label, plabel, ds in ((n, v0, p0, z0), (m, v1, p1, z1)):
                        color = sum(ds[:j]) + row0 * (value - label) + row1 * (floors[value] - plabel)
                        assert (sum(ds) - color) % g == 0
                        color_checks += 1
                    actual_pairs += 1
                visited += 1
            assert observations == desired_paths
    return cases, visited, actual_pairs, color_checks


def check_shallow_mask(cover, k, depth):
    caps = (cover, cover + 1, cover + 2) * 13
    q, p = convergents(caps)
    alpha = Fraction(p[-1], q[-1])
    e = [abs(qi * alpha - pi) for qi, pi in zip(q, p)]
    starts = []
    for v in range(q[k]):
        is_positive = v >= q[k - 1]
        off = -e[k] if k % 2 == 0 else -e[k - 1] + is_positive * e[k]
        starts.append(((v + 1) * alpha + off) % 1)
    starts.sort()
    assert starts[0] == 0 and len(set(starts)) == q[k]
    checks = 0
    for c in range(caps[depth - 1] // 2 + 1):
        delta = -c * (q[depth - 1] * alpha - p[depth - 1])
        assert abs(delta) * q[depth] <= c
        moved = [((x - delta) % 1) for x in starts]
        cuts = sorted(set(starts + moved + [Fraction(1)]))
        moved_mass = Fraction(0)
        for left, right in zip(cuts, cuts[1:]):
            x = (left + right) / 2
            before = bisect_right(starts, x)
            after = bisect_right(starts, (x + delta) % 1)
            if before != after:
                moved_mass += right - left
        assert moved_mass <= q[k] * abs(delta)
        checks += 1
    return checks


def main():
    cases = (
        ((4, 5, 4, 5), 2, 4, True),
        ((3, 4, 6, 8), 2, 6, True),
        ((5, 6, 7, 5, 6), 2, 5, False),
    )
    checked = [check_family(*case) for case in cases]
    totals = tuple(map(sum, zip(*checked)))
    masks = sum(check_shallow_mask(h, 3, 12) for h in (5, 7, 9))
    print(f"exact even macro/micro targets: {totals[0]}")
    print(f"exact integer angle/word comparisons: {totals[1]}")
    print(f"exact virtual high path pairs: {totals[2]}")
    print(f"exact physical colour congruences: {totals[3]}")
    print(f"exact shallow mask shifts: {masks}")


if __name__ == "__main__":
    main()
