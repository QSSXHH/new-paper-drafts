from fractions import Fraction
from itertools import product
from math import gcd, log
from random import Random


def covering_rectangles(a, b, lo, hi):
    """Return disjoint rectangles, leaving lo <= p*m < hi as a true cut."""
    width = hi - lo
    scale = min(Fraction(1), Fraction(width, a * b))
    a_step = max(1, int(scale * a))
    b_step = max(1, int(scale * b))
    for amin in range(a, 2 * a, a_step):
        amax = min(2 * a, amin + a_step) - 1
        bmin = max(b, (lo + amax - 1) // amax)
        bmax = min(2 * b - 1, (hi - 1) // amin)
        if bmin <= bmax:
            for j in range((bmin - b) // b_step, (bmax - b) // b_step + 1):
                left = b + j * b_step
                yield range(amin, amax + 1), range(left, min(left + b_step, 2 * b))


def check_product_windows():
    random = Random(20261203)
    for _ in range(220):
        a, b = (random.randrange(8, 75) for _ in range(2))
        lo = random.randrange(a * b - 4, 4 * a * b + 4)
        hi = lo + random.randrange(1, a * b + 4)
        d = random.randrange(2, 26)
        target = random.randrange(1, d)
        while gcd(target, d) != 1:
            target = random.randrange(1, d)
        cover = [pair for aa, bb in covering_rectangles(a, b, lo, hi)
                 for pair in product(aa, bb)]
        assert len(cover) == len(set(cover))
        def retained(pair):
            p, m = pair
            return lo <= p * m < hi and p * m % d == target
        expected = {p for p in product(range(a, 2 * a), range(b, 2 * b)) if retained(p)}
        assert {p for p in cover if retained(p)} == expected
        n = 20 * a * b
        assert all(n - hi < n - p * m <= n - lo for p, m in expected)


def check_normalizations():
    for j, qo, e, g, r, u in product(
            [2, 8], [3, 5], [4, 12], [2, 4], [72, 114], [6, 9]):
        m = j * qo * u
        vo = qo * e**2
        qg, eg, ug = qo * g, Fraction(e, g), Fraction(u, g)
        kg, dg = Fraction(r * g, vo), Fraction(vo, g)
        labels = qg * eg**2 * m * ug
        for lam in [Fraction(1), Fraction(1, 3), Fraction(7, 81)]:
            short_r, short_k = lam * r, lam * kg
            assert j * qo * short_r * (lam**2 * labels) * short_k == lam**4 * Fraction((r*m)**2, g)
            assert short_r * m / short_k == m * dg
            assert short_r / short_k == dg
    unit_level_gap = 1 - Fraction(99981, 100000)
    assert Fraction(33199, 100000) * unit_level_gap / 600_000 > Fraction(1, 10**10)
    assert Fraction(8, 100000) / 600_000 > Fraction(1, 10**10)
    assert 1 - Fraction(1, 200) - Fraction(1, 100) > Fraction(98, 100)


def fibre(n, start, caps, q):
    rem = n
    least_digit = None
    for i in range(len(caps)-1, start-1, -1):
        digit, rem = divmod(rem, q[i])
        assert digit <= caps[i]
        least_digit = digit
    low = n - rem
    high = low + q[start - (least_digit == caps[start])]
    assert low <= n < high
    return low, high


def check_isolated_terminal_strips():
    for k in (144, 576, 2304):
        j = 6 * (int(k**.75) // 6)
        caps = [2] * (k-j) + [3] * j
        q = [1, caps[0]]
        for c in caps[1:]:
            q.append(c*q[-1] + q[-2])
        n = q[-1] - 1
        assert n % 2 == 0
        depth = k-j
        probe = n // 2
        best = 0
        for _ in range(30):
            alo, ahi = fibre(probe, depth, caps, q)
            blo, bhi = fibre(n-probe, depth, caps, q)
            lo, hi = max(alo, n-bhi+1), min(ahi, n-blo+1)
            assert lo <= probe < hi
            assert fibre(lo, depth, caps, q) == fibre(hi-1, depth, caps, q)
            assert fibre(n-lo, depth, caps, q) == fibre(n-hi+1, depth, caps, q)
            best = max(best, hi-lo)
            probe = hi
        assert best * 4 >= q[depth] and best <= q[depth]
        sigma = log(n)-log(best)
        assert .1*j <= sigma <= 2*j
        print(f'k={k}, J={j}, sigma/J={sigma/j:.6f}, max sampled fibre/q_(k-J)={best/q[depth]:.6f}')


if __name__ == '__main__':
    check_product_windows()
    check_normalizations()
    check_isolated_terminal_strips()
    print('Exact product cuts, local opening factors and terminal fibres verified.')
