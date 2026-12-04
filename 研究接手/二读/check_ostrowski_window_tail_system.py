"""Exact finite audits for the two-leg Ostrowski tail reduction."""

from collections import defaultdict
from functools import cache


class Numeration:
    def __init__(self, cap):
        self.cap = cap

    @cache
    def convergent(self, j):
        if j == -1:
            return (0, 1)
        if j == 0:
            return (1, 0)
        q, p = self.convergent(j - 1)
        q0, p0 = self.convergent(j - 2)
        a = self.cap(j - 1)
        return a * q + q0, a * p + p0

    def q(self, j):
        return self.convergent(j)[0]

    @cache
    def floor_multiple(self, n):
        if n == 0:
            return 0
        if n < 0:
            return -1 - self.floor_multiple(-n)
        j = 1
        while True:
            q, p = self.convergent(j)
            q0, p0 = self.convergent(j - 1)
            left, right = n * p // q, n * p0 // q0
            if left == right:
                return left
            j += 1

    def sign(self, coefficient, intercept):
        if coefficient == 0:
            return (intercept < 0) - (intercept > 0)
        return 1 if self.floor_multiple(coefficient) >= intercept else -1

    def beatty(self, n):
        return self.floor_multiple(n + 1)

    @cache
    def digits(self, n):
        j = 1
        while self.q(j) <= n:
            j += 1
        digits = [0] * j
        for i in range(j - 1, -1, -1):
            digits[i], n = divmod(n, self.q(i))
            assert digits[i] <= self.cap(i)
        assert n == 0 and digits[0] < self.cap(0)
        assert all(
            digits[i] < self.cap(i) or digits[i - 1] == 0
            for i in range(1, j)
        )
        return tuple(digits)

    def digit(self, n, j):
        digits = self.digits(n)
        return digits[j] if j < len(digits) else 0

    def z(self, n):
        return sum(self.digits(n))


def periodic(values):
    return Numeration(lambda j: values[j % len(values)])


def high_label(original, tail, n, a):
    digits = original.digits(n)
    low = sum(d * original.q(j) for j, d in enumerate(digits[:a]))
    delta = int(original.digit(n, a) == original.cap(a))
    r = sum(d * tail.q(j) for j, d in enumerate(digits[a:])) - delta
    return low, delta, r


def join(original, tail, a, low, delta, r):
    return low + original.q(a) * (r + delta) + original.q(a - 1) * tail.beatty(r)


def admissible(original, tail, a, low, delta, r):
    return not delta or (
        low < original.q(a - 1) and tail.beatty(r + 1) - tail.beatty(r) == 1
    )


def verify_branches(original, maximum=144):
    checked_locks = 0
    checked_samples = 0
    for a in range(2, 8):
        tail = Numeration(lambda j, a=a: original.cap(a + j))
        edges = [high_label(original, tail, n, a) for n in range(maximum + 1)]
        for n, (low, delta, r) in enumerate(edges):
            assert admissible(original, tail, a, low, delta, r)
            assert join(original, tail, a, low, delta, r) == n
            assert original.z(n) == original.z(low) + tail.z(r) + delta
            assert original.beatty(n) == (
                original.beatty(low) + original.convergent(a)[1] * (r + delta)
                + original.convergent(a - 1)[1] * tail.beatty(r)
            )
        for target in range(0, maximum + 1, 2):
            observed = defaultdict(list)
            for n in range(target + 1):
                v, delta, r = edges[n]
                w, epsilon, s = edges[target - n]
                observed[v, w, delta, epsilon].append(n)
            for (v, w, delta, epsilon), samples in observed.items():
                residual = target - v - w - original.q(a) * (delta + epsilon)
                options = [
                    (radius, carry)
                    for radius in range(residual // original.q(a) + 1)
                    for carry in (0, 1)
                    if residual == original.q(a) * radius
                    + original.q(a - 1) * (tail.floor_multiple(radius + 2) - carry)
                ]
                assert len(options) == 1
                radius, carry = options[0]
                predicted = [
                    join(original, tail, a, v, delta, r)
                    for r in range(radius + 1)
                    if tail.floor_multiple(radius + 2) - tail.beatty(r)
                    - tail.beatty(radius - r) == carry
                    and admissible(original, tail, a, v, delta, r)
                    and admissible(original, tail, a, w, epsilon, radius - r)
                ]
                assert samples == predicted
                checked_locks += 1
                checked_samples += len(samples)
    return checked_locks, checked_samples


def in_original_window(original, sample, centre, depth):
    """Distance on the orbit circle is < e_(depth-1)/16."""
    q, p = original.convergent(depth - 1)
    sign_error = (-1) ** (depth - 1)
    difference = sample - centre
    integer = original.floor_multiple(difference)
    return (
        original.sign(16 * difference - sign_error * q, 16 * integer - sign_error * p) < 0
        or original.sign(-16 * difference - sign_error * q, -16 * (integer + 1) - sign_error * p) < 0
    )


def verify_jumps():
    original = periodic((1, 2))
    for s in range(1, 25):
        depth = 2 * s + 1
        v, w = original.q(depth - 1) - 1, original.q(depth) - 1
        assert (v - original.q(depth - 1)) % original.q(depth) == w
        assert v == sum(2 * original.q(2 * i - 1) for i in range(1, s + 1))
        assert w == sum(original.q(2 * i) for i in range(1, s + 1))
        assert (original.z(v), original.z(w)) == (2 * s, s)
    return 24


def verify_empty_classes():
    intervals = []
    original = Numeration(lambda j: 2 if any(a <= j < 2 * a for a in intervals) else 1)
    for lower_bound in (7, 28):
        a = next(
            j for j in range(lower_bound, lower_bound + 3)
            if original.q(j) % 2 == original.q(j - 1) % 2 == 1
        )
        intervals.append(a)
    output = []
    for a in intervals:
        # The instance has all cap-2 coefficients needed by every tail word tested.
        tail = Numeration(lambda j, a=a: original.cap(a + j))
        b = min(a // 2, 7)
        r0 = next(
            r for r in range(tail.q(b), tail.q(b) + 64)
            if tail.floor_multiple(8 * (r + 1)) - 8 * tail.beatty(r) in (1, 2)
        )
        v = (1 - join(original, tail, a, 0, 0, r0)) % 2
        n0 = join(original, tail, a, v, 0, r0)
        target = 2 * n0
        assert n0 % 2 == 1 and target < original.q(2 * a)
        samples = []
        for r in range(2 * r0 + 1):
            if tail.floor_multiple(16 * (r - r0)) - 16 * (tail.beatty(r) - tail.beatty(r0)) not in (-1, 0):
                continue
            s = 2 * r0 - r
            assert tail.beatty(r) + tail.beatty(s) == 2 * tail.beatty(r0)
            n = join(original, tail, a, v, 0, r)
            assert in_original_window(original, n, n0, a)
            assert original.z(n) % 2 == original.z(target - n) % 2
            assert original.z(n) % 2 == (original.z(v) + n - v) % 2
            samples.append(n)
        if len(output) == 0:
            physical = [n for n in range(target + 1) if in_original_window(original, n, n0, a)]
            assert samples == physical
        assert len(samples) > 1
        output.append((a, r0, len(samples)))
    return output


def main():
    indicators = ((1,), (1, 2), (3, 1, 4, 2), (2, 5, 1, 3))
    counts = [verify_branches(periodic(period)) for period in indicators]
    print(f"nonempty branches and raw sample occurrences: {tuple(map(sum, zip(*counts)))}")
    print(f"alternating-cap neighbour jumps: {verify_jumps()}")
    print(f"even targets with an entire forbidden parity pair, (a,r0,window count): {verify_empty_classes()}")


if __name__ == "__main__":
    main()
