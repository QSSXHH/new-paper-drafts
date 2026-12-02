"""Numerics for the internal draft cg_chen_gelfond.tex (V9, task 13).

Chen bracket in units of X V(z):
  B = f(10 thA) - (1/2) int_{1/10}^{ty} F(10(thA - t)) dt/t - (1/2) e^g I3/(5 thB) - e^g I3'/(5 thB),
  I3  = int int_{1/10<=t1<ty<=t2<=(1-t1)/2} dt1 dt2 /(t1 t2 (1-t1-t2)),
  I3' = int int_{ty<=t1<=t2<=(1-t1)/2}        dt1 dt2 /(t1 t2 (1-t1-t2)),
  linear sieve F, f (beta = 2), z = N^{1/10}, y = N^{ty}.
Also: rho(b,m) (Gelfond) versus 1 - 1/(7 m^2) for b >= 8m, and b_0 from alpha'_b < delta/4 with C1(b) = 1 + 3/log b.
"""
import math

EG = math.exp(0.5772156649015329)

def simpson(fun, a, b, n=2000):
    if b <= a:
        return 0.0
    if n % 2:
        n += 1
    h = (b - a) / n
    s = fun(a) + fun(b)
    for i in range(1, n):
        s += (4 if i % 2 else 2) * fun(a + i * h)
    return s * h / 3

def inner(u):  # int_2^{u} log(v-1)/v dv
    return simpson(lambda v: math.log(v - 1) / v, 2.0, u, 400) if u > 2 else 0.0

def F(s):
    if s <= 3:
        return 2 * EG / s
    if s <= 5:
        return 2 * EG / s * (1 + inner(s - 1))
    raise ValueError(s)

def f(s):
    if s <= 2:
        return 0.0
    if s <= 4:
        return 2 * EG / s * math.log(s - 1)
    if s <= 6:
        return 2 * EG / s * (math.log(s - 1) + simpson(lambda u: inner(u - 1) / u, 3.0, s - 1, 400))
    raise ValueError(s)

def I3(t_lo, t_hi, ty):
    # t1 in [t_lo, t_hi), t2 in [max(ty, t1), (1-t1)/2]
    def g(t1):
        lo = max(ty, t1)
        hi = (1 - t1) / 2
        if hi <= lo:
            return 0.0
        return simpson(lambda t2: 1.0 / (t1 * t2 * (1 - t1 - t2)), lo, hi, 400) / 1.0
    return simpson(g, t_lo, t_hi, 400)

def bracket(thA, thB, ty):
    t1 = f(10 * thA)
    t2 = 0.5 * simpson(lambda t: F(10 * (thA - t)) / t, 0.1, ty, 800)
    i3 = I3(0.1, ty, ty)
    i3p = I3(ty, 1.0 / 3, ty)
    t3 = 0.5 * EG * i3 / (5 * thB)
    t4 = EG * i3p / (5 * thB)
    return t1, t2, t3, t4, t1 - t2 - t3 - t4

out = []
def log(s):
    print(s)
    out.append(s)

log("Chen bracket B in units of X V(z);  also B * 10 e^{-gamma} (units of kappa nu U N/log^2 N)")
for (lab, thA, thB, ty) in [
        ("classical: level 1/2, y = N^{1/3}", 0.5, 0.5, 1.0 / 3),
        ("level 1/2, y-shift only, delta = 1e-3", 0.5, 0.5, 1.0 / 3 - 3e-3),
        ("delta = 1e-3: thA = 1/2-d, thB = 1/2-2d, y = N^{1/3-3d}", 0.5 - 1e-3, 0.5 - 2e-3, 1.0 / 3 - 3e-3),
        ("delta = 1e-2: thA = 1/2-d, thB = 1/2-2d, y = N^{1/3-3d}", 0.5 - 1e-2, 0.5 - 2e-2, 1.0 / 3 - 3e-2)]:
    t1, t2, t3, t4, B = bracket(thA, thB, ty)
    log("  %-58s f=%.5f  Om1=%.5f  Om3/2=%.5f  Om3'=%.6f  B=%.5f  B*10e^-g=%.5f"
        % (lab, t1, t2, t3, t4, B, B * 10 / EG))

# Gelfond rho
def S_abs(x, b):
    return abs(math.sin(math.pi * b * x) / math.sin(math.pi * x))

log("rho(b,m) = sup_{||alpha|| >= 1/(m(b+1))} |S(alpha)|/b  versus 1 - 1/(7m^2)  (claimed for b >= 8m)")
worst = 0.0
for m in [2, 3, 5, 10, 30]:
    for b in [8 * m, 8 * m + 1, 10 * m, 100 * m, 1000 * m]:
        x0 = 1.0 / (m * (b + 1))
        M = 40000
        r = max(S_abs(x0 + (0.5 - x0) * t / M, b) / b for t in range(M + 1))
        ok = r <= 1 - 1.0 / (7 * m * m)
        worst = max(worst, (r - (1 - 1.0 / (7 * m * m))) * m * m)
        log("   m=%3d b=%6d rho=%.6f  1-1/(7m^2)=%.6f  ok=%s  m^2(1-rho)=%.4f" % (m, b, r, 1 - 1.0 / (7 * m * m), ok, m * m * (1 - r)))

# b_0
log("b_0: alpha'_b = log(C1 log b)/log b, C1 = 1 + 3/log b; need alpha'_b < delta/4 (omega = delta/2) or < delta/2 (omega = delta)")
for delta in [1e-3, 1e-2]:
    for target in [delta / 4, delta / 2]:
        lo, hi = 10.0, 1e9
        for _ in range(300):
            mid = math.sqrt(lo * hi)
            if math.log((1 + 3 / mid) * mid) / mid < target:
                hi = mid
            else:
                lo = mid
        log("   delta=%.0e target=%.2e : log b_0 = %.4e, log10 b_0 = %.4e" % (delta, target, hi, hi / math.log(10)))

# one-digit constant check: sup_beta sum_u |S(beta+u/b)| <= b log b + (3 - log 2) b
log("one-digit L1: sup_beta sum_u |S(beta+u/b)| / (b log b + (3-log2) b)")
for b in [3, 5, 10, 31, 100, 1000]:
    best = 0.0
    M = 2000
    for t in range(M):
        beta = (t + 0.5) / (M * b)
        tot = 0.0
        for u in range(b):
            x = beta + u / b
            tot += S_abs(x, b)
        best = max(best, tot)
    log("   b=%5d  ratio=%.4f" % (b, best / (b * math.log(b) + (3 - math.log(2)) * b)))

with open(__file__.replace(".py", ".log"), "w") as fh:
    fh.write("\n".join(out) + "\n")
