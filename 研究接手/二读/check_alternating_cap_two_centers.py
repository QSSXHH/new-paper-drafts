#!/usr/bin/env python3
"""Exact certificate for the two adjacent [0; overline{2,4}] words."""

from math import isqrt


def cap(i):
    return 2 if i % 2 == 0 else 4


def convergents(max_index):
    p, q = [0, 1], [1, 2]
    for i in range(1, max_index):
        p.append(cap(i) * p[i] + p[i - 1])
        q.append(cap(i) * q[i] + q[i - 1])
    return p, q


def sign(value):
    """Exact sign of a+b*alpha for alpha=sqrt(6)-2."""
    a, b = value
    real = a - 2 * b
    if real == 0:
        return (b > 0) - (b < 0)
    if b == 0 or (real > 0) == (b > 0):
        return (real > 0) - (real < 0)
    difference = real * real - 6 * b * b
    assert difference
    return ((real > 0) - (real < 0)) * ((difference > 0) - (difference < 0))


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def subtract(left, right):
    return left[0] - right[0], left[1] - right[1]


def scale(coefficient, value):
    return coefficient * value[0], coefficient * value[1]


def floor_alpha(m):
    return isqrt(6 * m * m) - 2 * m


def legal(digits):
    return 0 <= digits[0] < 2 and all(
        0 <= d < cap(i) or (d == cap(i) and digits[i - 1] == 0)
        for i, d in enumerate(digits[1:], 1)
    )


def verify_words(a, p, q):
    assert a >= 2 and a % 2 == 0
    left = [2 if i >= 2 and i % 2 == 0 else 0 for i in range(a)]
    right = [1, 3] + [4 if i % 2 else 0 for i in range(2, a)]
    assert legal(left) and legal(right)
    assert sum(left) == a - 2 and sum(right) == 2 * a

    prior_error = (p[a - 1], -q[a - 1])
    current_error = (-p[a], q[a])
    assert sign(prior_error) > 0 and sign(current_error) > 0
    assert sign(subtract(prior_error, current_error)) > 0

    def origin(word):
        return (-sum(d * r for d, r in zip(word, p)),
                1 + sum(d * r for d, r in zip(word, q)))

    endpoint = (1, -1)
    assert add(origin(left), prior_error) == endpoint
    assert subtract(origin(right), current_error) == endpoint
    # The two widths are e_(a-1)+e_a and e_(a-1), respectively.
    assert sign(subtract(scale(4, add(prior_error, current_error)), prior_error)) > 0
    assert sign(subtract(scale(4, prior_error), prior_error)) > 0
    return left, right


def greedy(n, q, k):
    digits = [0] * k
    for i in range(k - 1, -1, -1):
        digits[i], n = divmod(n, q[i])
    assert n == 0 and legal(digits)
    return digits


def verify_target(k, a, p, q):
    left, right = verify_words(a, p, q)
    endpoint = (1, -1)
    threshold = (p[a - 1], -q[a - 1])
    for target in range(q[k - 1] + q[k - 1] % 2, q[k], 2):
        m = target // 2 + 1
        theta = (-floor_alpha(m), m)
        test = subtract(scale(8, theta), scale(4, endpoint))
        if sign(subtract(test, (1, 0))) > 0 and sign(subtract((2, 0), test)) > 0:
            break
    else:
        raise AssertionError(f"no target at depth {k}")

    counts = [0, 0]
    for n in range(1, target + 1, 2):
        floor_n = floor_alpha(n + 1)
        if floor_n % 2:
            continue
        test = scale(4, subtract((-floor_n, n + 1), endpoint))
        if sign(subtract(threshold, test)) <= 0 or sign(add(threshold, test)) <= 0:
            continue
        side = int(sign(test) > 0)
        first = greedy(n, q, k)
        second = greedy(target - n, q, k)
        assert first[:a] == (right if side else left)
        assert sum(first) % 2 == sum(second) % 2 == 1
        counts[side] += 1
    assert min(counts) > 0
    return target, tuple(counts)


def main():
    p, q = convergents(1024)
    for a in [2, 4, 6, 16, 64, 256, 1024]:
        verify_words(a, p, q)
        print(f"a={a:4d}: exact adjacent endpoints, word sums {(a - 2, 2 * a)}")
    for k, a in [(6, 2), (8, 4), (10, 6)]:
        target, counts = verify_target(k, a, p, q)
        print(f"k={k:2d} a={a}: N={target}, two odd native-colour counts {counts}")
    print("PASS: 7 symbolic depth anchors and 3 complete target enumerations")


if __name__ == "__main__":
    main()
