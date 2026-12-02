# Independent recomputation of the Chen bracket Phi_2 (linear sieve functions f, F by the delay-differential equations).
import math
EG = math.exp(0.5772156649015329)  # e^gamma

H = 1e-4
# grid for s in [0, 8]
NS = int(8 / H) + 1
Fv = [0.0] * NS
fv = [0.0] * NS
def idx(s):
    return int(round(s / H))
# F(s) = 2e^g/s on (0,3]; f(s)=0 on [0,2]; f(s) = 2e^g log(s-1)/s on [2,4]
for i in range(1, NS):
    s = i * H
    if s <= 3 + 1e-12:
        Fv[i] = 2 * EG / s
    if 2 <= s <= 4 + 1e-12:
        fv[i] = 2 * EG * math.log(s - 1) / s
# F on (3, 7]: (sF)' = f(s-1); f on (4, 8]: (sf)' = F(s-1). March by trapezoid.
i3 = idx(3.0)
i4 = idx(4.0)
sF = 3 * Fv[i3]
sf = 4 * fv[i4]
# need simultaneous marching: F at s uses f at s-1 (<= s-1 <= ...), f at s uses F at s-1.
for i in range(i3 + 1, NS):
    s = i * H
    # F
    sF += 0.5 * H * (fv[i - 1 - idx(1.0)] + fv[i - idx(1.0)])
    Fv[i] = sF / s
    if i > i4:
        sf += 0.5 * H * (Fv[i - 1 - idx(1.0)] + Fv[i - idx(1.0)])
        fv[i] = sf / s

def F(s):
    j = s / H
    k = int(j)
    t = j - k
    return Fv[k] * (1 - t) + Fv[k + 1] * t
def f(s):
    j = s / H
    k = int(j)
    t = j - k
    return fv[k] * (1 - t) + fv[k + 1] * t

def simpson(g, a, b, n=20000):
    if b <= a:
        return 0.0
    h = (b - a) / n
    tot = g(a) + g(b)
    for i in range(1, n):
        tot += g(a + i * h) * (4 if i % 2 else 2)
    return tot * h / 3

def bracket(v, delta, thA=None, thB=None):
    if thA is None:
        thA = 0.5 - delta
    if thB is None:
        thB = 0.5 - 2 * delta
    beta = 1 / 3 - delta
    t1 = f(thA * v)
    t2 = 0.5 * simpson(lambda a: F((thA - a) * v) / a, 1 / v, beta)
    I3 = simpson(lambda a: math.log((1 - a - beta) / beta) / (a * (1 - a)), 1 / v, beta)
    I3p = simpson(lambda a: math.log((1 - 2 * a) / a) / (a * (1 - a)), beta, 1 / 3)
    t3 = EG * I3 / (thB * v)
    t4 = 2 * EG * I3p / (thB * v)
    return t1, t2, I3, I3p, t3, t4, t1 - t2 - t3 - t4

print("checks f(4), F(3), F(5), f(5):", f(4.0), F(3.0), F(5.0), f(5.0))
r = bracket(10.5, 0.005)
print("v=10.5 delta=0.005: f=%.5f half=%.5f I3=%.6f I3p=%.6f t3=%.5f t4=%.5f Phi2=%.5f" % r)
r = bracket(10.5, 0.0)
print("v=10.5 delta=0: f=%.5f half=%.5f I3=%.6f I3p=%.6f t3=%.5f t4=%.5f Phi2=%.5f" % r)
r = bracket(10.0, 0.0)
print("v=10 delta=0: f=%.5f half=%.5f I3=%.6f I3p=%.6f t3=%.5f t4=%.5f Phi2=%.5f" % r)
# threshold: thA=thB=theta, with y = N^{1/3-delta}; the source threshold uses theta_A=theta_B=0.476 at v=10.5, delta=0.005?
for th in (0.475, 0.476, 0.477):
    r = bracket(10.5, 0.005, th, th)
    print("theta_A=theta_B=%.3f (v=10.5, delta=0.005): Phi2=%.5f" % (th, r[-1]))
for th in (0.475, 0.476, 0.477):
    r = bracket(10.5, 0.0, th, th)
    print("theta_A=theta_B=%.3f (v=10.5, delta=0): Phi2=%.5f" % (th, r[-1]))
lam2 = 3 - math.log(4 / (1 + 3 ** -2)) / math.log(3)
print("Lambda_2 =", lam2)
