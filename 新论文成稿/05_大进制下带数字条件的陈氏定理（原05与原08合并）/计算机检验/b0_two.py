# b0_two.py -- V9, task 69: b_0 for the conditions alpha < omega/2, one summand (alpha'_b = log(log b + 3)/log b, CG Table 2) and
# two summands (alpha*_b = log(2 log b + 4 - 2 log 2)/log b, notes_t39).  y = ln b; bisection in Decimal arithmetic (60 digits).
# Usage: python -I b0_two.py > b0_two.log
from decimal import Decimal as Dm, getcontext

getcontext().prec = 60
LN2 = Dm(2).ln()
LN10 = Dm(10).ln()


def alpha1(y):
    return (y + 3).ln() / y


def alpha2(y):
    return (2 * y + 4 - 2 * LN2).ln() / y


def alpha3(y):                            # 2 alpha'_b: two summands without the matrix form (notes_t39, Remark b0)
    return 2 * (y + 3).ln() / y


def alpha4(y):                            # alpha^md_b = log(2 log b + 10)/log b: missing digit on both summands (V10 t46, Lemma weighted)
    return (2 * y + 10).ln() / y


def solve(alpha, target):
    lo, hi = Dm(10), Dm(10) ** 7          # alpha is decreasing in y on this range
    assert alpha(lo) > target > alpha(hi)
    for _ in range(200):
        mid = (lo + hi) / 2
        if alpha(mid) > target:
            lo = mid
        else:
            hi = mid
    return lo, hi


print('condition alpha < omega/2; y = ln b_0; columns: ln b_0 interval, log10 b_0')
for delta in (Dm('0.001'), Dm('0.01')):
    for name_w, omega in (('omega=delta/2', delta / 2), ('omega=delta', delta)):
        for name_a, alpha in (("alpha' (one summand)", alpha1), ('alpha* (two summands)', alpha2), ("2 alpha' (no matrices)", alpha3),
                             ('alpha^md (missing digit)', alpha4)):
            lo, hi = solve(alpha, omega / 2)
            print('delta=%s %-14s %-22s ln b0 in [%.4f, %.4f]  log10 b0 = %.2f' % (delta, name_w, name_a, lo, hi, hi / LN10))
