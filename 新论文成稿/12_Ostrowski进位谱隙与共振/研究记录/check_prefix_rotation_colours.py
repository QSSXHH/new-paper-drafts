from dataclasses import dataclass


@dataclass(frozen=True)
class Value:
    """An exact value constant + coefficient * (17 - sqrt(2)) / 41."""

    constant: int
    coefficient: int = 0

    def __add__(self, other):
        return Value(self.constant + other.constant, self.coefficient + other.coefficient)

    def __sub__(self, other):
        return Value(self.constant - other.constant, self.coefficient - other.coefficient)

    def __lt__(self, other):
        difference = self - other
        rational = 41 * difference.constant + 17 * difference.coefficient
        radical = -difference.coefficient
        if rational >= 0 and radical >= 0:
            return False
        if rational <= 0 and radical <= 0:
            return rational != 0 or radical != 0
        if rational > 0:
            return rational**2 < 2 * radical**2
        return rational**2 > 2 * radical**2


ZERO, ONE, TWO = Value(0), Value(1), Value(2)
ALPHA = Value(0, 1)
CAPS = (2, 1, 1, 1, 2)


def continued_fraction():
    q, p = [1], [0]
    previous_q, previous_p = 0, 1
    for cap in CAPS:
        q.append(cap * q[-1] + previous_q)
        p.append(cap * p[-1] + previous_p)
        previous_q, previous_p = q[-2], p[-2]
    assert all((q[i] + p[i]) % 2 == 1 for i in (3, 4, 5))
    return q, p


def low_intervals(q, p):
    correction = [(1 - q[i] - p[i]) % 2 for i in range(4)]
    assert correction == [0, 0, 1, 0]
    colours = []
    for word in range(q[4]):
        value = word
        digits = [0] * 4
        for i in reversed(range(4)):
            digits[i], value = divmod(value, q[i])
        center = ALPHA
        for i, digit in enumerate(digits):
            center += Value(-digit * p[i], digit * q[i])
        left = center - Value(-p[4], q[4])
        right = center + Value(p[3], -q[3])
        if digits[3]:
            right -= Value(-p[4], q[4])
        if digits[2]:
            colours.append((word, left, right))
    assert colours == [(3, Value(2, -4), Value(1, -1)), (4, Value(2, -3), ONE)]


def overlap(intervals, shift):
    result = ZERO
    for left, right in intervals:
        for other_left, other_right in intervals:
            for period in (Value(-2), ZERO, TWO):
                translated = shift + period
                width = min(right, translated - other_left) - max(left, translated - other_right)
                result += max(ZERO, width)
    return result


def wrap(value):
    return value - TWO if not value < TWO else value


def check_possible_shifts():
    a = Value(-1, 3)
    intervals = ((ZERO, a), (ALPHA, ONE), (ONE + a, ONE + ALPHA))
    endpoints = [x for interval in intervals for x in interval]
    shifts = sorted({wrap(x + y) for x in endpoints for y in endpoints})
    expected = [
        Value(2, -4), Value(1, -1), Value(4, -10), Value(2, -5),
        Value(-1, 4), Value(-2, 6), Value(-1, 4), ALPHA,
        Value(-3, 10), Value(-1, 5), Value(2, -4), Value(3, -6),
    ]
    lengths = [overlap(intervals, shift) for shift in shifts]
    assert lengths == expected
    assert min(lengths) == Value(2, -5) and ZERO < min(lengths)
    assert shifts[lengths.index(min(lengths))] == ALPHA
    print("Eight depth-four words give the two correction intervals exactly.")
    print("Twelve folded endpoint sums verify the four parity overlaps.")
    print("Minimum length on the doubled circle: 2 - 5*alpha = (5*sqrt(2)-3)/41.")


if __name__ == "__main__":
    low_intervals(*continued_fraction())
    check_possible_shifts()
