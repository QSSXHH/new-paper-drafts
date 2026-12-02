# V10 task 38: b0 with interval arithmetic. alpha(L) = log((1+3/L) L)/L + log(b/(b-1))/L, L = ln b; the last term is < 1/((b-1)L), negligible.
# Find L with alpha(L) = target by bisection on rigorous intervals; report log10 b0 = L/ln 10.
from mpmath import iv, mpf
iv.dps = 30
def alpha(L):
    L = iv.mpf(L)
    return iv.log((1 + 3 / L) * L) / L
def solve(target):
    lo, hi = mpf(10), mpf(10) ** 9
    for _ in range(200):
        mid = (lo + hi) / 2
        a = alpha(mid)
        if a.b < target: hi = mid          # certainly below target
        elif a.a > target: lo = mid        # certainly above
        else: break
    return lo, hi
for delta in ("1e-3", "1e-2"):
    for name, om in (("omega=delta/2", mpf(delta) / 2), ("omega=delta", mpf(delta))):
        lo, hi = solve(om / 2)
        print("delta=%s %s: ln b0 in [%s, %s], log10 b0 in [%s, %s]" % (delta, name, iv.mpf(lo), iv.mpf(hi), (iv.mpf(lo) / iv.log(10)).a, (iv.mpf(hi) / iv.log(10)).b))
