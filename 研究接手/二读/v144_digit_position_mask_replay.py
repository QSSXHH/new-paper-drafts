"""Exact finite checks for quotient digit masks and the parity countermodel."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd


def verify_denominator_grid():
    count = 0
    for q, u, v in ((2, 3, 5), (3, 2, 4), (4, 2, 3), (6, 2, 3)):
        period = q**v
        block = q**u
        gap = q**(u // 2)
        middle = period // block
        for x, y in product(range(period), repeat=2):
            if x == y:
                continue
            den = period // gcd(x - y, period)
            j, b = divmod(x, middle)
            j_other, b_other = divmod(y, middle)
            geometric = b == b_other and (j - j_other) % gap == 0
            assert ((block // gap) % den == 0) == geometric
            count += 1
    return count


def select_word(n, q, mode, side):
    code = 0
    for use in mode:
        n, digit = divmod(n, q)
        if use == side:
            code = q * code + digit
    return code


def verify_disjoint_observations():
    count = 0
    for q, v in ((2, 6), (3, 4), (4, 3)):
        m = q**v
        for mode in product((0, 1, 2), repeat=v):
            left = [select_word(x, q, mode, 1) for x in range(m)]
            right = [select_word(y, q, mode, 2) for y in range(m)]
            target = q ** (v - mode.count(0))
            for k in range(m):
                table = Counter((left[i], right[(k - i) % m]) for i in range(m))
                assert len(table) == target
                assert set(table.values()) == {m // target}
                count += 1
    return count


def tm(n):
    return (-1)**n.bit_count()


def low_sign_histogram(h, m):
    r = (1 << h) - 2
    state = Counter({(0, 1, 1, 1, 1): 1})
    for j in range(h):
        nxt = Counter()
        bit_r = (r >> j) & 1
        for (borrow, left, right, gap_left, gap_right), count in state.items():
            for a in ((1,) if j == 0 else (0, 1)):
                diff = bit_r - a - borrow
                b = diff % 2
                assert j > 0 or b == 1
                nxt[(int(diff < 0), left * (-1)**a, right * (-1)**b,
                     gap_left * ((-1)**a if j >= m else 1),
                     gap_right * ((-1)**b if j >= m else 1))] += count
        state = nxt
    return state


def verify_low_signs():
    span = 0
    for h in range(4, 13):
        for m in range(1, h):
            d = 1 << h
            flow = Counter()
            for a in range(1, d, 2):
                b = (d - 2 - a) % d
                borrow = (a + b - d + 2) // d
                flow[(borrow, tm(a), tm(b), tm(a >> m), tm(b >> m))] += 1
            assert low_sign_histogram(h, m) == flow
            span += 1
    return span


def parity_model(L, h, m, k):
    y = 1 << (L - h)
    hist = low_sign_histogram(h, m)
    moments = []
    for c in (0, 1):
        z = k - c
        xs = range(max(0, z - y + 1), min(y - 1, z) + 1)
        moments.append((len(xs), sum(tm(x) for x in xs), sum(tm(x) * tm(z - x) for x in xs)))
    total = num = 0
    # With epsilon=1/2, all weights are multiplied by 4 in both sums.
    for (c, la, lb, ga, gb), count in hist.items():
        length, single, both = moments[c]
        da, db = la * ga, lb * gb
        total += count * (4 * length + 2 * (da + db) * single + da * db * both)
        num += count * (4 * la * lb * both + 2 * (la * gb + lb * ga) * single + ga * gb * length)
    return total, num


def verify_parity_model():
    checks = 0
    for L, h, m in ((10, 7, 5), (12, 9, 7), (14, 10, 8)):
        X = 1 << L
        r = (1 << h) - 2
        for k in range(1, (2 << (L - h)) - 1):
            N = r + (k << h)
            total = num = 0
            for a in range(1, X, 2):
                b = N - a
                if not 0 <= b < X:
                    continue
                wa = 2 + tm(a) * tm((a % (1 << h)) >> m)
                wb = 2 + tm(b) * tm((b % (1 << h)) >> m)
                total += wa * wb
                num += tm(a) * tm(b) * wa * wb
            assert parity_model(L, h, m, k) == (total, num)
            checks += 1
    return checks


if __name__ == "__main__":
    print("Exact nonzero-denominator tests:", verify_denominator_grid())
    print("Exact simultaneous disjoint-digit tables:", verify_disjoint_observations())
    print("Low-word sign histograms versus enumeration:", verify_low_signs())
    print("Parity-weighted target counts versus enumeration:", verify_parity_model())
    total, num = parity_model(32, 23, 21, 431)
    print("Power target parity sample (L=32, h=23, m=21, k=431):", Fraction(num, total))
