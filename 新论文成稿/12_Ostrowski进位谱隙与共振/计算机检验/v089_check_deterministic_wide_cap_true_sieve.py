"""Exact finite checks for the deterministic wide-cap Chen transfer."""

from fractions import Fraction as Q
from itertools import groupby, product
from math import gcd


def distance(numerator, denominator):
    residue = numerator % denominator
    return min(residue, denominator - residue)


def test_reserve_driver(D, begin, end, p, reserve, theta):
    num, den = theta.numerator, theta.denominator
    lo = distance(num, den)
    if 16 * D * lo <= den:
        assert all(
            distance((i + 2) * num, den) == (i + 2) * lo
            for i in range(begin, end)
            if i % p in reserve
        )
        return "linear"
    x = distance(p * num, den)
    if 64 * p * D * x < den:
        numerator_at_root = round(p * theta)
        assert numerator_at_root % p
        residue = next(r for r in sorted(reserve) if (r + 2) * numerator_at_root % p)
        assert all(
            2 * p * distance((i + 2) * num, den) >= den
            for i in range(begin, end)
            if i % p == residue
        )
        return "rational"
    residue = min(reserve)
    indices = [i for i in range(begin, end) if i % p == residue]
    length = len(indices)
    lag = min(length // 2, max(1, den // (4 * x)))
    assert 1 <= lag <= length // 2
    separated = distance(lag * p * num, den)
    assert separated == lag * x
    assert 8 * separated >= min(length * x, den)
    drivers = [
        i for i in indices if 2 * distance((i + 2) * num, den) >= separated
    ]
    assert 4 * len(drivers) >= length
    return "lag"


def check_frequencies():
    counts = {"linear": 0, "rational": 0, "lag": 0}
    for D in (521, 1049, 2053):
        for p, reserve in ((4, {3, 0}), (5, {1, 2}), (6, {0, 3}), (5, {1}), (11, {4, 8})):
            assert gcd(p, *(r + 2 for r in reserve)) == 1
            frequencies = {
                Q(n, d) for d in (17, 37, 89, 173) for n in range(d // 2 + 1)
            }
            frequencies.update(
                Q(k, p) + Q(step, 128 * p**2 * D)
                for k in range(p)
                for step in (-3, -1, 0, 1, 3)
            )
            frequencies.update(Q(1, scale * D) for scale in (5, 9, 16, 32, D))
            for begin, end in ((D // 8, D // 2), (D // 3, 5 * D // 6), (D // 2, D - 1)):
                for theta in frequencies:
                    counts[test_reserve_driver(D, begin, end, p, reserve, theta)] += 1
    return counts


def continuants(caps):
    nums = [0]
    dens = [1]
    previous_num, previous_den = 1, 0
    for a in caps:
        previous_num, next_num = nums[-1], a * nums[-1] + previous_num
        previous_den, next_den = dens[-1], a * dens[-1] + previous_den
        nums.append(next_num)
        dens.append(next_den)
    return nums, dens


def perturbed_caps(size):
    return [
        i + 2 + (0 if i % 5 in {0, 1} else 1 - 2 * (i.bit_count() & 1))
        for i in range(size)
    ]


def greedy(n, depth, caps, q):
    digits = [0] * depth
    for i in reversed(range(depth)):
        digits[i], n = divmod(n, q[i])
    assert n == 0
    assert 0 <= digits[0] < caps[0]
    assert all(
        0 <= digits[i] <= caps[i] and (digits[i] < caps[i] or digits[i - 1] == 0)
        for i in range(1, depth)
    )
    return tuple(digits)


def check_integer_words():
    caps = perturbed_caps(12 * 150)
    _, q = continuants(caps)
    blocks = 0
    for depth in range(2, 8):
        all_words = [greedy(n, depth, caps, q) for n in range(q[depth])]
        for cut in range(1, depth):
            seen = set()
            for word, group in groupby(all_words, key=lambda digits: digits[cut:]):
                size = sum(1 for _ in group)
                assert word not in seen
                seen.add(word)
                assert size == q[cut - int(word[0] == caps[cut])]
                blocks += 1
    for depth in range(20, 151):
        assert q[12 * depth] > q[depth] ** 10
        assert q[depth] <= (depth + 3) * q[depth - 1]
    for i in range(10, 240):
        probability = Q(caps[i + 6] * q[i + 6], q[i + 7])
        assert probability >= Q(1, 2)
        for j in range(i, i + 6):
            count = 7 * caps[j] // 8 - (caps[j] + 7) // 8 + 1
            probability *= Q(count * q[j], q[j + 1])
        assert probability >= Q(1, 2 * 3**6)
    return blocks


def check_parity_obstruction():
    caps = [i + 2 + (i & 1) for i in range(20)]
    p, q = continuants(caps)
    assert all(a % 2 == 0 for a in caps)
    assert all((num + den) % 2 == 1 for num, den in zip(p, q))
    lower, upper = sorted((Q(p[-2], q[-2]), Q(p[-1], q[-1])))
    depth = 6
    for n in range(q[depth]):
        left = (n + 1) * lower
        right = (n + 1) * upper
        floor_left = left.numerator // left.denominator
        floor_right = right.numerator // right.denominator
        assert floor_left == floor_right
        assert sum(greedy(n, depth, caps, q)) % 2 == (n + floor_left) % 2
    return q[depth]


def check_wide_bridges():
    checks = 0
    for caps in ((565, 1277, 338), (501, 1503, 503), (800, 531, 2900)):
        moderate = tuple((a // 8, a // 2, 7 * a // 8) for a in caps)
        for start_a, start_b in product((1, 2), repeat=2):
            for target_digits in product(*moderate):
                route_sums = []
                for next_bs in ((1, 1, 1), (2, 1, 1)):
                    state_a, state_b = start_a, start_b
                    route_sum = 0
                    for cap, target, next_b in zip(caps, target_digits, next_bs):
                        total = cap * state_b + next_b - target - state_a
                        lo = max(1, total - cap + 1)
                        hi = min(cap - 1, total - 1)
                        assert lo + hi == total
                        assert 10 * (hi - lo + 1) >= cap
                        route_sum += total
                        state_a, state_b = state_b, next_b
                    assert (state_a, state_b) == (1, 1)
                    route_sums.append(route_sum)
                assert route_sums[1] - route_sums[0] == caps[1]
                checks += 1
    return checks


if __name__ == "__main__":
    for kind, count in check_frequencies().items():
        print(f"{kind}: {count} exact frequency tests")
    print(f"{check_integer_words()} perturbed high-word intervals")
    print("131 finite-horizon and 230 seven-place probability checks")
    print(f"{check_parity_obstruction()} exact integer parity checks")
    print(f"{check_wide_bridges()} exact common-exit bridges with non-affine caps")
    print("PASS")
