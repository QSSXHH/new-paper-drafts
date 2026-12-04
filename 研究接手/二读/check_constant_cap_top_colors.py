#!/usr/bin/env python3
"""Exact checks for the constant-cap reflected transfer and its top colours."""

from collections import Counter
from fractions import Fraction


def denominators(cap, depth):
    q = [1, cap]
    for _ in range(2, depth + 1):
        q.append(cap * q[-1] + q[-2])
    return q


def digits(n, q, depth):
    word = [0] * depth
    for i in range(depth - 1, -1, -1):
        word[i], n = divmod(n, q[i])
    assert n == 0
    return word


def add_shifts(destination, source, shifts, active, modulus):
    for a, b in shifts:
        for (x, y), count in source.items():
            key = (x + active * a, y + active * b)
            if modulus is not None:
                key = (key[0] % modulus, key[1] % modulus)
            destination[key] += count


def recursive_polynomials(cap, depth, top, modulus=None):
    first_active = int(top == depth)
    f_prevprev = Counter({(0, 0): 1})
    f_prev, g_prev = Counter(), Counter()
    add_shifts(f_prev, f_prevprev, [(a, cap - 1 - a) for a in range(cap)],
               first_active, modulus)
    add_shifts(g_prev, f_prevprev, [(a, cap - a) for a in range(1, cap)],
               first_active, modulus)
    f_to_f = [(a, cap - a) for a in range(cap + 1)]
    g_to_f = [(a, cap - 1 - a) for a in range(cap)]
    f_to_g = [(a, cap + 1 - a) for a in range(1, cap + 1)]
    g_to_g = [(a, cap - a) for a in range(1, cap)]
    for d in range(2, depth + 1):
        f, g = Counter(), Counter()
        active = int(d - 1 >= depth - top)
        add_shifts(f, f_prevprev, f_to_f, active, modulus)
        add_shifts(f, g_prev, g_to_f, active, modulus)
        add_shifts(g, f_prevprev, f_to_g, active, modulus)
        add_shifts(g, g_prev, g_to_g, active, modulus)
        f_prevprev, f_prev, g_prev = f_prev, f, g
    return f_prev, g_prev


def direct_polynomials(q, depth, top, digit_words):
    cutoff = depth - top
    sums = [sum(word[cutoff:]) for word in digit_words]
    normal_target = q[depth] - 1
    upper_target = q[depth] + q[depth - 1] - 1
    f = Counter((sums[x], sums[normal_target - x]) for x in range(q[depth]))
    g = Counter((sums[x], sums[upper_target - x])
                for x in range(q[depth - 1], q[depth]))
    return f, g


def check_top_lines(cap, depth, top, q):
    assert 0 <= top < depth
    f, _ = recursive_polynomials(cap, depth, top, modulus=cap)
    masses = Counter()
    for (x, y), count in f.items():
        masses[(x + y) % cap] += count
    assert set(masses) <= {0, cap - 1}
    assert sum(masses.values()) == q[depth]
    first_row = (1, 0, 0)
    for _ in range(top):
        a, b, d = first_row
        first_row = d, cap * a + (cap - 1) * b, (cap + 1) * a + cap * b
    m = depth - top
    assert masses[cap - 1] == first_row[1] * (q[m] - q[m - 1])


def check_pell_derivatives():
    # Arithmetic in Q(sqrt(2)), with rationals stored exactly.
    def add(x, y):
        return x[0] + y[0], x[1] + y[1]

    def sub(x, y):
        return x[0] - y[0], x[1] - y[1]

    def mul(x, y):
        return x[0] * y[0] + 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0]

    def div(x, y):
        conjugate = y[0], -y[1]
        norm = y[0] ** 2 - 2 * y[1] ** 2
        a, b = mul(x, conjugate)
        return Fraction(a, norm), Fraction(b, norm)

    lam = (1, 1)
    h = mul((4, 0), lam)
    first = div(add(mul((10, 0), lam), (6, 0)), h)
    second = div(sub(
        add(add(mul((20, 0), lam), (20, 0)),
            mul(mul((2, 0), add(mul((4, 0), lam), (6, 0))), first)),
        mul(sub(mul((6, 0), lam), (2, 0)), mul(first, first))
    ), h)
    one_leg_mean = div(first, mul((2, 0), lam))
    sum_variance = sub(div(second, lam), mul(div(first, lam), div(first, lam)))
    difference_variance = div((8, 0), h)
    assert one_leg_mean == (1, Fraction(-1, 4))
    assert sum_variance == (2, Fraction(-5, 4))
    assert difference_variance == (-2, 2)
    assert div(add(sum_variance, difference_variance), (4, 0)) == (0, Fraction(3, 16))
    assert div(sub(sum_variance, difference_variance), (4, 0)) == (1, Fraction(-13, 16))


def main():
    for cap in (2, 3, 4):
        q = denominators(cap, 256)
        for depth in range(1, 7):
            digit_words = [digits(x, q, depth) for x in range(q[depth])]
            for top in range(depth + 1):
                assert recursive_polynomials(cap, depth, top) == direct_polynomials(
                    q, depth, top, digit_words
                )
                if top < depth:
                    check_top_lines(cap, depth, top, q)
        for depth, top in [(64, 1), (64, 31), (96, 95), (256, 128), (256, 255)]:
            check_top_lines(cap, depth, top, q)
        print(f"c={cap}: 27 complete two-domain polynomial checks; 5 large top cuts")
    check_pell_derivatives()
    print("PASS: exact sum/difference derivatives and covariance in Q(sqrt(2))")


if __name__ == "__main__":
    main()
