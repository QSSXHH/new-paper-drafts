"""Exact reflected suffix support with two low-word locks.

The algebraic tests complete any finite cap word by a constant-4 tail.
The digit and numerator labels below its last convergent do not depend
on this choice of continuation.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from math import gcd, isqrt, lcm
from random import Random


@dataclass(frozen=True)
class Quadratic:
    rational: Fraction = Fraction(0)
    radical: Fraction = Fraction(0)

    def __add__(self, other):
        return Quadratic(self.rational + other.rational, self.radical + other.radical)

    def __neg__(self):
        return Quadratic(-self.rational, -self.radical)

    def __sub__(self, other):
        return self + (-other)

    def scale(self, factor):
        return Quadratic(self.rational * factor, self.radical * factor)

    def divide(self, other):
        norm = other.rational**2 - 5 * other.radical**2
        return Quadratic(
            (self.rational * other.rational - 5 * self.radical * other.radical) / norm,
            (self.radical * other.rational - self.rational * other.radical) / norm,
        )

    def sign(self):
        a, b = self.rational, self.radical
        if a >= 0 and b >= 0:
            return int(a > 0 or b > 0)
        if a <= 0 and b <= 0:
            return -1
        norm = a**2 - 5 * b**2
        return (1 if a > 0 else -1) * (1 if norm > 0 else -1)

    def floor(self):
        q = lcm(self.rational.denominator, self.radical.denominator)
        a = int(q * self.rational)
        b = int(q * self.radical)
        radical_floor = isqrt(5 * b**2)
        if b < 0:
            radical_floor = -radical_floor - 1
        return (a + radical_floor) // q


class Ostrowski:
    def __init__(self, caps):
        self.caps = tuple(caps)
        self.q, self.p = [1], [0]
        previous_q, previous_p = 0, 1
        for cap in self.caps:
            self.q.append(cap * self.q[-1] + previous_q)
            self.p.append(cap * self.p[-1] + previous_p)
            previous_q, previous_p = self.q[-2], self.p[-2]
        tail = Quadratic(Fraction(-2), Fraction(1))
        numerator = Quadratic(Fraction(self.p[-1])) + tail.scale(self.p[-2])
        denominator = Quadratic(Fraction(self.q[-1])) + tail.scale(self.q[-2])
        self.parameter = numerator.divide(denominator)

    def depth(self, value):
        return next(i for i, q in enumerate(self.q) if q > value)

    def word(self, value, depth):
        digits = [0] * depth
        for i in reversed(range(depth)):
            digits[i], value = divmod(value, self.q[i])
        assert value == 0
        if depth:
            assert digits[0] < self.caps[0]
        for i in range(1, depth):
            assert digits[i] <= self.caps[i]
            assert digits[i] != self.caps[i] or digits[i - 1] == 0
        return digits

    def floor_label(self, value):
        return self.parameter.scale(value + 1).floor()

    def angle(self, value):
        return self.parameter.scale(value + 1) - Quadratic(Fraction(self.floor_label(value)))

    def error(self, i):
        if i == -1:
            return Quadratic(Fraction(1))
        return (self.parameter.scale(self.q[i]) - Quadratic(Fraction(self.p[i]))).scale((-1) ** i)

    def cylinder(self, value, depth, last_positive):
        e = self.error(depth)
        previous = self.error(depth - 1)
        center = self.angle(value)
        a = center + e.scale(-((-1) ** depth))
        b = center + (previous - e.scale(last_positive)).scale((-1) ** depth)
        return (a, b) if depth % 2 == 0 else (b, a)

    def boundary_word(self, endpoint, depth):
        """The word containing an endpoint and the sample's sign in that word."""
        value = 0
        previous = 1
        word = []
        for i in range(depth):
            for digit in range(self.caps[i] + 1 - int(previous > 0)):
                child = value + digit * self.q[i]
                low, high = self.cylinder(child, i + 1, int(digit > 0))
                if (endpoint - low).sign() >= 0 and (high - endpoint).sign() >= 0:
                    value = child
                    previous = digit
                    word.append(digit)
                    break
            else:
                raise AssertionError("No child cylinder for this endpoint")
        return word, (self.angle(value) - endpoint).sign()


def allowed_digits(cap, index, forced_zero, masks):
    values = (0,) if forced_zero else range(cap + int(index > 0))
    mask = masks.get(index)
    return values if mask is None else tuple(d for d in values if d in mask)


def update_comparison(state, digit, boundary_digit, index):
    return state if digit == boundary_digit else ((-1) ** index) * (1 if digit > boundary_digit else -1)


def support_dp(system, target, common_floor, modulus, left_masks=None, right_masks=None, arc=None):
    """Counts by (x, floor label x, left digit sum, right digit sum), modulo modulus."""
    left_masks = left_masks or {}
    right_masks = right_masks or {}
    depth = system.depth(target)
    for masks in (left_masks, right_masks):
        if any(i >= depth and 0 not in subset for i, subset in masks.items()):
            return Counter()
    target_word = system.word(target, depth)
    delta = common_floor - system.floor_label(target)
    limit = 4 * max(system.caps) + 2
    if arc is not None:
        lower_word, lower_tie = system.boundary_word(arc[0], depth)
        upper_word, upper_tie = system.boundary_word(arc[1], depth)
    states = Counter({(0, 0, False, False, 0, 0, 0, 0, 0, 0): 1})
    for i in reversed(range(depth)):
        next_states = Counter()
        cap = system.caps[i]
        for (a, b, force_left, force_right, x, p, s, t, low_cmp, high_cmp), count in states.items():
            for d in allowed_digits(cap, i, force_left, left_masks):
                next_x = (x + d * system.q[i]) % modulus
                next_p = (p + d * system.p[i]) % modulus
                next_low, next_high = low_cmp, high_cmp
                if arc is not None:
                    next_low = update_comparison(low_cmp, d, lower_word[i], i)
                    next_high = update_comparison(high_cmp, d, upper_word[i], i)
                for e in allowed_digits(cap, i, force_right, right_masks):
                    next_a = cap * a + b + target_word[i] - d - e
                    if abs(next_a) > limit:
                        continue
                    key = (next_a, a, d == cap, e == cap, next_x, next_p,
                           (s + d) % modulus, (t + e) % modulus, next_low, next_high)
                    next_states[key] += count
        states = next_states
    result = Counter()
    for (a, b, _, _, x, p, s, t, low_cmp, high_cmp), count in states.items():
        if (a, b) != (0, -delta):
            continue
        if arc is not None and ((low_cmp or lower_tie) <= 0 or (high_cmp or upper_tie) >= 0):
            continue
        result[x, p, s, t] += count
    return result


def support_direct(system, target, common_floor, modulus, left_masks=None, right_masks=None, arc=None):
    result = Counter()
    left_masks = left_masks or {}
    right_masks = right_masks or {}
    depth = system.depth(target)
    for x in range(target + 1):
        y = target - x
        p = system.floor_label(x)
        if p + system.floor_label(y) != common_floor:
            continue
        if arc is not None:
            angle = system.angle(x)
            if (angle - arc[0]).sign() <= 0 or (arc[1] - angle).sign() <= 0:
                continue
        first = system.word(x, depth)
        second = system.word(y, depth)
        if any((first[i] if i < depth else 0) not in subset for i, subset in left_masks.items()):
            continue
        if any((second[i] if i < depth else 0) not in subset for i, subset in right_masks.items()):
            continue
        result[x % modulus, p % modulus, sum(first) % modulus, sum(second) % modulus] += 1
    return result


def check_subarcs():
    random = Random(1701)
    check_count = 0
    for _ in range(20):
        system = Ostrowski(random.choices((2, 4), k=5))
        target = random.randrange(system.q[2], system.q[4])
        top_floor = system.floor_label(target + 1)
        lower = system.angle(random.randrange(1, target))
        upper = Quadratic(Fraction(1))
        if (lower - Quadratic(Fraction(1, 2))).sign() > 0:
            lower, upper = Quadratic(Fraction(0)), lower
        for common_floor in (top_floor, top_floor - 1):
            for masks in (({}, {}), ({0: {0}}, {1: {0, 1}})):
                arguments = (system, target, common_floor, 4, *masks, (lower, upper))
                assert support_dp(*arguments) == support_direct(*arguments)
                check_count += 1
    return check_count


def check_asymmetric_locks():
    alpha = Ostrowski((2, 4, 2, 4, 4, 2, 4))
    j, modulus = 2, 4
    left_lock = 0
    right_lock = alpha.q[1]
    beta = Ostrowski(alpha.caps[j:])
    total = 0
    used_branches = set()
    for n_target in range(60, 171, 2):
        top_floor = alpha.floor_label(n_target + 1)
        for carry in (0, 1):
            expected = Counter()
            for n in range(n_target + 1):
                left = alpha.word(n, alpha.depth(n_target))
                right = alpha.word(n_target - n, alpha.depth(n_target))
                if left[:j] != [0, 0] or right[:j] != [0, 1]:
                    continue
                p = alpha.floor_label(n)
                if p + alpha.floor_label(n_target - n) != top_floor - carry:
                    continue
                expected[n % modulus, p % modulus, sum(left) % modulus, sum(right) % modulus] += 1
            actual = Counter()
            for left_full in (0, 1):
                cap_shift = left_full * alpha.caps[j]
                left_offset = left_lock + cap_shift * alpha.q[j]
                left_label = cap_shift * alpha.p[j]
                right_label = alpha.p[1]
                target_q = n_target - left_offset - right_lock
                target_p = top_floor - carry - left_label - right_label
                target = alpha.p[j - 1] * target_q - alpha.q[j - 1] * target_p
                common_floor = -alpha.p[j] * target_q + alpha.q[j] * target_p
                if target < 0:
                    continue
                masks = {0: {0}, 1: set(range(beta.caps[1]))} if left_full else {}
                for (x, p, s, t), count in support_dp(beta, target, common_floor, modulus, masks).items():
                    original_n = (left_offset + alpha.q[j] * x + alpha.q[j - 1] * p) % modulus
                    original_p = (left_label + alpha.p[j] * x + alpha.p[j - 1] * p) % modulus
                    actual[original_n, original_p, (s + cap_shift) % modulus, (t + 1) % modulus] += count
                    used_branches.add(left_full)
            assert expected == actual
            total += sum(actual.values())
    assert used_branches == {0, 1}
    return total


def check_long_tails():
    lines = []
    for depth in (4, 6, 12, 48, 128):
        for periodic in (False, True):
            caps = (4, 2) * (depth // 2) if periodic else (4, 2) + (4,) * (depth - 2)
            system = Ostrowski(caps + (2, 4))
            target = system.q[depth] - 1
            common_floor = system.p[depth]
            assert gcd(*caps[1:-1]) == 2
            count = support_dp(system, target, common_floor, 4)
            if depth <= 6:
                assert count == support_direct(system, target, common_floor, 4)
            odd_left_support = sorted({(s, t) for (x, _, s, t), n in count.items() if x % 2 and n})
            if periodic and depth >= 12:
                assert odd_left_support == [(s, t) for s in range(4) for t in range(4) if (s + t) % 2 == 0]
            if not periodic:
                assert odd_left_support == [(0, 2), (1, 1), (2, 0), (3, 3)]
                beta = system.parameter
                e1 = system.error(1)
                xi = beta + system.error(depth)
                assert (xi - e1).sign() > 0
                assert (beta + e1 - xi).sign() > 0
            if depth in (4, 128):
                label = "periodic [4,2]" if periodic else "one internal 2"
                mass = sum(n for (x, _, _, _), n in count.items() if x % 2)
                lines.append(f"D={depth:3}, {label}: mass={mass}, odd class residues={odd_left_support}")
    return lines


if __name__ == "__main__":
    print(f"Exact DP/direct comparisons with an angular cut: {check_subarcs()}")
    print(f"Samples with asymmetric locks, exercising both saturated and ordinary continuations: {check_asymmetric_locks()}")
    print(*check_long_tails(), sep="\n")
