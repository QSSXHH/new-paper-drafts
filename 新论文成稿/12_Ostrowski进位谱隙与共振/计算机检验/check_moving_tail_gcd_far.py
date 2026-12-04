"""Check finite moving-gcd charts, marker intervals and the physical CRT."""

from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction
from functools import reduce
from itertools import cycle, islice
from math import gcd, lcm
from pathlib import Path
from runpy import run_path


here = Path(__file__).resolve().parent
tail_tools = run_path(str(here / "check_arbitrary_word_pointwise.py"), run_name="geometry")
Parameter = tail_tools["Parameter"]
depth_for = tail_tools["depth_for"]
rotate = tail_tools["rotate"]
inverse = tail_tools["inverse"]
plus = tail_tools["plus"]
scale = tail_tools["scale"]
floor = tail_tools["quadratic_floor"]
sign = tail_tools["sign"]
nested_tools = run_path(str(here / "check_conditioned_nested_high.py"), run_name="crt")
combine = nested_tools["combine"]


def continuants(caps):
    q, p = [1], [0]
    old_q, old_p = 0, 1
    for cap in caps:
        q.append(cap * q[-1] + old_q)
        p.append(cap * p[-1] + old_p)
        old_q, old_p = q[-2], p[-2]
    return q, p


class EventuallyPeriodic:
    def __init__(self, prefix, period, depth=36):
        self.prefix = tuple(prefix)
        self.period = period
        self.rad = Parameter(period).rad
        self.value = self.tail(0)
        self.caps = tuple(islice((*prefix, *islice(cycle(period), depth)), depth))
        self.q, self.p = continuants(self.caps)

    def tail(self, place):
        if place >= len(self.prefix):
            return Parameter(rotate(self.period, place - len(self.prefix))).multiple_fraction(0)
        value = Parameter(self.period).multiple_fraction(0)
        for cap in reversed(self.prefix[place:]):
            value = inverse(plus(value, (cap, 0)), self.rad)
        return value

    def digits(self, n, length):
        word = [0] * length
        for i in reversed(range(length)):
            word[i], n = divmod(n, self.q[i])
        assert n == 0 and word[0] < self.caps[0]
        for i in range(1, length):
            assert word[i] <= self.caps[i]
            if word[i] == self.caps[i]:
                assert word[i - 1] == 0
        return word


def rounded_even(n):
    return n - n % 2


def check_chart(alpha, j, target, g, counts):
    k = depth_for(alpha.q, target)
    assert all(cap % g == 0 for cap in alpha.caps[j:k])
    assert any(cap % g for cap in alpha.caps[:j]) or g == 1
    assert any(cap % g for cap in alpha.caps[k:]) or g == 1
    length = k - j + 1
    q, p = continuants((1,) + alpha.caps[j:k + 1])
    assert q[0] == q[1] == 1
    assert all(number % g == 1 % g for number in q[:length + 1])
    beta = alpha.tail(j)
    gamma = inverse(plus(beta, (1, 0)), alpha.rad)
    assert floor(scale(gamma, q[length] + 2), alpha.rad) >= p[length] + 1
    a, b = alpha.q[j - 1], alpha.q[j] - alpha.q[j - 1]
    c, d = alpha.p[j - 1], alpha.p[j] - alpha.p[j - 1]
    det = a * d - b * c
    assert abs(det) == 1
    assert a * q[length] + b * p[length] == alpha.q[k]
    samples = []
    for n in range(target + 1):
        word = alpha.digits(n, k)
        v = sum(x * y for x, y in zip(word[:j], alpha.q))
        pn = sum(x * y for x, y in zip(word[:j], alpha.p))
        digit_sum = sum(word)
        f = floor(scale(alpha.value, n + 1), alpha.rad)
        assert f == sum(x * y for x, y in zip(word, alpha.p))
        m = det * (d * (n - v) - b * (f - pn))
        fm = det * (a * (f - pn) - c * (n - v))
        assert 0 <= m < q[length]
        assert fm == floor(scale(gamma, m + 1), alpha.rad)
        assert m == sum(x * y for x, y in zip(word[j:], q[1:]))
        assert fm == sum(x * y for x, y in zip(word[j:], p[1:]))
        w = plus(scale(gamma, m + 1), (-fm, 0))
        assert 0 < sign(w, alpha.rad) and sign(plus(w, (-1, 0)), alpha.rad) < 0
        regular = sign(plus(plus(w, gamma), (-1, 0)), alpha.rad) > 0
        assert regular == (word[j] < alpha.caps[j])
        assert not word[j - 1] or regular
        sheet = f % g
        predicted = sum(word[:j]) + det * (d * (n % g - v) - b * (sheet - pn))
        assert digit_sum % g == predicted % g
        samples.append((v, pn, digit_sum, f, m, fm, w, sheet, word[j - 1] > 0))
        counts["exact finite-tail digit and physical-colour samples"] += 1
        if g >= 3 and g % 2:
            counts["odd local gcd samples"] += 1
        if a == 1 and b == 0:
            counts["charts with initial repeated denominator"] += 1

    charts = {}
    source = defaultdict(set)
    low_data = {}
    for n, left in enumerate(samples):
        if gcd(n * (target - n), g) > 1:
            continue
        right = samples[target - n]
        v, pn, z, f, m, fm, w, sheet, positive = left
        vv, pp, zz, ff, mm, ffm, ww, second_sheet, positive2 = right
        reduced_target = m + mm
        assert reduced_target < q[length]
        assert fm + ffm == floor(scale(gamma, reduced_target + 2), alpha.rad) - floor(
            plus(w, ww), alpha.rad
        )
        key = v, vv, f + ff, n % g, sheet, second_sheet
        result = reduced_target, fm + ffm, z % g, zz % g
        assert charts.setdefault(key, result) == result
        source[key].add(n)
        assert low_data.setdefault(v, (pn, positive)) == (pn, positive)
        assert low_data.setdefault(vv, (pp, positive2)) == (pp, positive2)
        counts["locked reflected targets and colours"] += 1

    for key, result in charts.items():
        v, vv, fsum, s, sheet, second_sheet = key
        p1, positive1 = low_data[v]
        p2, positive2 = low_data[vv]
        reduced_target, reduced_floor, first_colour, second_colour = result
        images = set()
        for m in range(reduced_target + 1):
            mm = reduced_target - m
            fm = floor(scale(gamma, m + 1), alpha.rad)
            ffm = floor(scale(gamma, mm + 1), alpha.rad)
            if fm + ffm != reduced_floor:
                continue
            w = plus(scale(gamma, m + 2), (-fm - 1, 0))
            ww = plus(scale(gamma, mm + 2), (-ffm - 1, 0))
            if positive1 and sign(w, alpha.rad) <= 0:
                continue
            if positive2 and sign(ww, alpha.rad) <= 0:
                continue
            n = v + a * m + b * fm
            nn = vv + a * mm + b * ffm
            f = p1 + c * m + d * fm
            ff = p2 + c * mm + d * ffm
            if (n % g, f % g, ff % g) != (s, sheet, second_sheet):
                continue
            assert n + nn == target and f + ff == fsum
            assert samples[n][2] % g == first_colour
            assert samples[nn][2] % g == second_colour
            images.add(n)
        assert images == source[key]
        counts["strict last denominator and inverse-image charts"] += 1


def check_geometry(counts):
    examples = (
        ((1,), (2, 4, 2, 2), (1, 3), 2),
        ((1, 2, 1), (3, 3, 6, 3), (2, 5), 3),
        ((2, 1), (4, 8, 4), (1,), 4),
        ((1,), (1, 2, 1, 2, 1, 1), (3, 5), 1),
    )
    for prefix, active, period, g in examples:
        alpha = EventuallyPeriodic(prefix + active, period)
        for k in range(len(prefix) + 1, len(prefix + active) + 1):
            low, high = alpha.q[k - 1], alpha.q[k] - 1
            for value in sorted({low + 1, (low + high) // 2, high}):
                target = rounded_even(value)
                if low <= target <= high:
                    check_chart(alpha, len(prefix), target, g, counts)


def candidate_intervals(caps, lo, hi, cap, distance):
    hits = [i for i in range(lo + distance, hi - distance + 1) if caps[i] == cap]
    intervals = []
    for first in hits:
        previous = first
        for _ in range(3):
            index = bisect_right(hits, previous + distance - 1)
            if index == len(hits):
                break
            previous = hits[index]
        else:
            intervals.append((first - distance, previous + distance))
    return intervals


def certificate_weight(caps, lo, hi, cap, order, distance):
    intervals = sorted(candidate_intervals(caps, lo, hi, cap, distance), key=lambda row: row[1])
    right_ends = [right for left, right in intervals]
    dp = [Fraction(0)]
    for i, (left, right) in enumerate(intervals):
        denominator = 1
        for digit in caps[left:right]:
            denominator *= (1 + digit) ** (order + 1)
        previous = bisect_right(right_ends, left, 0, i)
        dp.append(max(dp[-1], dp[previous] + Fraction(1, denominator)))
    return dp[-1]


def local_certificate(caps, lo, hi, g, order, distance):
    values = sorted({cap // g for cap in caps[lo:hi] if cap % g == 0})
    scores = [(value, certificate_weight(caps, lo, hi, g * value, order, distance))
              for value in values]
    for proposed in sorted({score for value, score in scores if score}, reverse=True):
        if reduce(gcd, (value for value, score in scores if score >= proposed)) == 1:
            return proposed
    return Fraction(0)


def check_certificate(counts):
    scenarios = (
        ((1,) * 11 + (2,) * 2000 + (1,) * 1200, 11, 2011, 2, 1),
        ((1,) * 9 + (6, 10, 15) * 350 + (1,) * 80, 9, 1059, 1, 1),
        ((2,) * 15 + (6, 9) * 560 + (7,) * 100, 15, 1135, 3, 1),
        ((2,) * 2000 + (1,) * 1200, 0, 2000, 1, 0),
    )
    for caps, cut, endpoint, g, positive in scenarios:
        weight = local_certificate(caps, cut + 1, endpoint, g, 5, 116)
        assert bool(weight) == bool(positive)
        counts["finite marker certificates"] += 1
    late = (2,) * 2000 + (1,) * 1200
    assert local_certificate(late, 1, len(late), 1, 5, 116) > 0
    assert local_certificate(late, 1, 2000, 1, 5, 116) == 0
    counts["late markers fail to certify the early cutoff"] += 1


def check_physical_crt(counts):
    for g in (1, 2, 3, 4, 6, 9):
        n_target = 2 * g * 2**30
        for o in (13, 17):
            e1, e2 = 19 * 23, 19 * 29
            k1, k2 = o * e1, o * e2
            first, second = g * k1, g * k2
            common = g * o * gcd(e1, e2)
            joined = lcm(first, second)
            assert joined == g * lcm(k1, k2)
            for switched in (False, True):
                fixed = (n_target - 1 if switched else 1) % g
                t1 = combine(n_target % k1, k1, fixed, g)
                t2 = combine(n_target % k2, k2, fixed, g)
                assert (t2 - t1) % common == 0
                for m in range(1, 36):
                    mp = m + 3 * common
                    if gcd(m, first) * gcd(mp, second) != 1:
                        continue
                    a1 = t1 * pow(m, -1, first) % first
                    a2 = t2 * pow(mp, -1, second) % second
                    start = combine(a1, first, a2, second)
                    assert start is not None
                    for long in (start, start + joined):
                        assert long * m % k1 == n_target % k1
                        assert long * mp % k2 == n_target % k2
                        for short in (m, mp):
                            value = n_target - long * short if switched else long * short
                            assert value % g == 1 % g
                    assert joined * (mp - m) == 3 * common**2 * (e1 // 19) * (e2 // 19)
                    counts["original-variable CRT joins"] += 1
                    if switched:
                        counts["reverse CRT joins for true switches"] += 1


def check_exponents():
    kappa = Fraction(6, 10**10)
    angle = Fraction(1, 10**10)
    unit = Fraction(33199, 100000) * Fraction(2, 10**9)
    nested = Fraction(9, 10**10)
    assert angle < kappa < min(Fraction(1, 10), Fraction(2, 10**7), unit, nested)
    assert 3**8 < 2**13
    assert Fraction(8, 7) * Fraction(13, 8) < 2
    print("Earliest unit log-height:", unit, "> uniform threshold", kappa)
    print("All-two N-range integer exponent and physical cutoff checks passed.")


def main():
    counts = Counter()
    check_geometry(counts)
    check_certificate(counts)
    check_physical_crt(counts)
    for label, number in counts.items():
        print(f"{label}: {number}")
    check_exponents()


if __name__ == "__main__":
    main()
