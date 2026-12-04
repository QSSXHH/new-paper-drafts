"""Exact Pell prefix moments and the power margins of the native-window proof."""

from fractions import Fraction
from math import ceil, sqrt


def qseq(length):
    q = [1, 2]
    while len(q) <= length:
        q.append(2 * q[-1] + q[-2])
    return q


def low_sum(n, length, cut, q):
    result = 0
    for j in reversed(range(length)):
        digit, n = divmod(n, q[j])
        if j < cut:
            result += digit
    return result


def add_moments(*terms):
    return tuple(sum(column) for column in zip(*terms))


def shifted(moments, shift):
    count, total, square = moments
    return count, total + shift * count, square + 2 * shift * total + shift**2 * count


def low_moments(length, cut):
    earlier = (1, 0, 0)
    previous = (2, int(cut >= 1), int(cut >= 1))
    if length == 0:
        return earlier
    for d in range(2, length + 1):
        scale = int(d - 1 < cut)
        earlier, previous = previous, add_moments(
            previous, shifted(previous, scale), shifted(earlier, 2 * scale)
        )
    return previous


# Elements of Q(sqrt(2)) are represented by their two rational coefficients.
def pair(a, b=0):
    return Fraction(a), Fraction(b)


def plus(x, y):
    return x[0] + y[0], x[1] + y[1]


def times(x, y):
    return x[0] * y[0] + 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def inverse(x):
    det = x[0] ** 2 - 2 * x[1] ** 2
    return x[0] / det, -x[1] / det


def variance_coefficient():
    eigen = pair(1, 1)
    linear_den_inv = inverse(pair(0, 2))
    first = times(plus(eigen, pair(2)), linear_den_inv)
    second_rhs = plus(
        plus(eigen, pair(4)),
        plus(times(pair(2), first), times(pair(-2), times(first, first))),
    )
    second = times(second_rhs, linear_den_inv)
    mean = times(first, inverse(eigen))
    variance = plus(times(second, inverse(eigen)), times(pair(-1), times(mean, mean)))
    assert mean == pair(1, Fraction(-1, 4))
    assert variance == pair(0, Fraction(3, 16))
    return mean, variance


def check_windows():
    eps = Fraction(1, 100)
    for beta in map(Fraction, ("0.501", "0.55", "0.6", "0.75", "0.9", "0.99")):
        modulation = Fraction(1, 4) + eps
        restoration = ((1 + 2 * eps - 2 * modulation) / 2) - modulation
        assert restoration == -eps
        assert modulation + (beta - 1) / 2 > 0
        sigma = (2 * beta - 1) / 8
        order = ceil(8 / (1 - beta))
        reciprocal_saving = Fraction(1, 2**order) * min(
            sigma / 8, Fraction(1, 32 * order)
        )
        margin = min(
            eps / 2, (2 * beta - 1) / 8, reciprocal_saving * (1 - beta) / 2
        )
        delta = margin / 16
        mod_exponent = (1 - beta) / 2 + delta
        assert (1 + sigma) * mod_exponent + 4 * delta < modulation
        assert 4 * delta < eps / 2
        assert 4 * delta < reciprocal_saving * (1 - beta) / 2
    return 6


def main():
    q = qseq(10)
    cases = 0
    for length in range(1, 11):
        for cut in range(length + 1):
            values = [low_sum(n, length, cut, q) for n in range(q[length])]
            exact = (q[length], sum(values), sum(x * x for x in values))
            assert low_moments(length, cut) == exact
            cases += 1
    print(f"verified {cases} exhaustive prefix moments")
    mean, variance = variance_coefficient()
    print(f"mean in Q(sqrt(2)): {mean}; variance in Q(sqrt(2)): {variance}")
    for cut in (8, 32, 128, 512):
        count, first, second = low_moments(4 * cut, cut)
        per_digit = (Fraction(second, count) - Fraction(first, count) ** 2) / cut
        print(f"cut {cut}: exact-moment variance/cut = {float(per_digit):.9f}")
    print(f"verified all inequalities at {check_windows()} sample beta values")
    print(f"Perron variance benchmark = {3 * sqrt(2) / 16:.9f}")


if __name__ == "__main__":
    main()
