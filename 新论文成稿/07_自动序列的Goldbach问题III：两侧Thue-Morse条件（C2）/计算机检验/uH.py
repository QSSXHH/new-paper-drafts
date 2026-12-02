# Task 26: the window functions u_{H,c}(y) = t_rho(y) t_rho(y+H+c) on Z/2^rho, which carry the whole non-stationary part.
# (1) identity: prod_{i<rho} (-1)^{H_i + c_i(y)} (carries of y + H with input carry c) = t_rho(y) t_rho(y + H + c);
# (2) cyclic U^2, U^3 norms of u_{H,c} against the activity A(H) = #{i < rho-1: H_i != H_{i+1}};
# (3) the Fourier sup of u_H at odd-denominator frequencies a/d (d odd <= 63) versus all frequencies.
# Integer data int64.
import numpy as np

I64 = np.int64
rng = np.random.default_rng(26)

def tvec(R):
    n = np.arange(R, dtype=I64); s = np.zeros(R, dtype=I64); x = n.copy()
    while x.any():
        s += x & 1; x >>= 1
    return np.where(s % 2 == 0, 1, -1).astype(I64)

def u(rho, H, c):
    R = 1 << rho
    t = tvec(R)
    y = np.arange(R, dtype=I64)
    return t[y] * t[(y + H + c) % R]

def prod_form(rho, H, c):
    R = 1 << rho
    out = np.ones(R, dtype=I64)
    for y in range(R):
        car = c; e = 0
        for i in range(rho):
            yi = (y >> i) & 1; hi = (H >> i) & 1
            e += hi + car
            car = 1 if yi + hi + car >= 2 else 0
        out[y] = -1 if e % 2 else 1
    return out

def u2(f):
    F = np.fft.fft(f) / len(f)
    return float(np.sum(np.abs(F) ** 4) ** 0.25)

def u3(f):
    N = len(f); tot = 0.0
    for h in range(N):
        g = np.roll(f, -h) * f
        F = np.fft.fft(g) / N
        tot += float(np.sum(np.abs(F) ** 4))
    return (tot / N) ** 0.125

def activity(H, rho):
    return sum(((H >> i) & 1) != ((H >> (i + 1)) & 1) for i in range(rho - 1))

rho = 10
bad = 0
for H in rng.integers(0, 1 << rho, size=40):
    for c in (0, 1):
        bad += int(np.any(prod_form(rho, int(H), c) != u(rho, int(H), c)))
print("(1) product formula = t_rho(y) t_rho(y+H+c): mismatches %d (40 random H, c = 0,1, rho = %d)" % (bad, rho))

for rho in (10, 12):
    print("(2) rho = %d: cyclic U^2 (and U^3 for rho = 10) of u_{H,0} grouped by activity A(H)" % rho)
    R = 1 << rho
    rows = {}
    for H in range(R):
        A = activity(H, rho)
        rows.setdefault(A, []).append(H)
    for A in sorted(rows):
        Hs = rows[A]
        sel = Hs if len(Hs) <= 12 else list(rng.choice(Hs, size=12, replace=False))
        v2 = [u2(u(rho, int(H), 0)) for H in sel]
        line = "   A=%2d (%4d H): U2 max %.3f mean %.3f" % (A, len(Hs), max(v2), np.mean(v2))
        if rho == 10 and A in (0, 1, 2, 4, 6, 9):
            v3 = [u3(u(rho, int(H), 0)) for H in sel[:4]]
            line += " ; U3 max %.3f" % max(v3)
        print(line)

print("(3) Fourier sup of u_H (rho = 12) over all frequencies vs over odd-denominator points a/d, d <= 63 odd")
rho = 12; R = 1 << rho
pts = sorted({(a % d) / d for d in range(3, 64, 2) for a in range(1, d)})
y = np.arange(R, dtype=I64)
for H in (0, 1, R - 1, 0b101, 0b111111, 0b101101101101, int(rng.integers(0, R)), int(rng.integers(0, R))):
    f = u(rho, H, 0).astype(float)
    full = float(np.abs(np.fft.fft(f, 8 * R)).max()) / R
    odd = max(abs(np.sum(f * np.exp(-2j * np.pi * y * p))) for p in pts) / R
    print("   H=%-14s A=%2d : sup_all |hat u|/R = %.3f ; max over a/d (d odd <= 63) = %.3f" % (bin(H), activity(H, rho), full, odd))
