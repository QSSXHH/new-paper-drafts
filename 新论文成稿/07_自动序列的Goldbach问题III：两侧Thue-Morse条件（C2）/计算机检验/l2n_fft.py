# X1 task 21: window functions of the cross term g_N = t(n) t(N-n) on Z/2^rho.
#  For a window word w (digits of N, LSB first) and incoming borrow c:  G_{w,c}(x) = (-1)^{#borrows in w - x (mod 2^rho)}.
#  (Exact recursion: G_{w,c}(2y+j) = (-1)^{b'} G_{w',b'}(y), b' = [w_0 - j - c < 0].)
#  We compute cyclic U^2, U^3 norms (FFT on int64 data; U^2 via |f^|^4, U^3 via sum_h ||Delta_h f||_{U^2}^4).
import numpy as np, sys
def G(w, c=0):
    rho = len(w); Q = 1 << rho
    x = np.arange(Q, dtype=np.int64); b = np.full(Q, c, dtype=np.int64); nb = np.zeros(Q, dtype=np.int64)
    for i in range(rho):
        xi = (x >> i) & 1
        b = ((w[i] - xi - b) < 0).astype(np.int64); nb += b
    return (1 - 2 * (nb & 1)).astype(np.int64)
def U2(f):
    F = np.fft.fft(f) / len(f)
    return (np.abs(F) ** 4).sum() ** 0.25
def U3(f):
    Q = len(f); tot = 0.0
    for h in range(Q):
        d = f * np.roll(f, -h)
        F = np.fft.fft(d) / Q; tot += (np.abs(F) ** 4).sum()
    return (tot / Q) ** 0.125
def changes(w): return sum(1 for i in range(1, len(w)) if w[i] != w[i - 1])
rng = np.random.default_rng(11)
if __name__ == "__main__":
    for rho in (8, 10, 12):
        print("rho=%d" % rho)
        cases = [("all 0 (N=2^K window)", [0] * rho), ("all 1", [1] * rho), ("0^(rho-3)101 (5*2^j top)", [0] * (rho - 3) + [1, 0, 1]),
                 ("1 0^(rho-2) 1 ((2^k+1) pattern)", [1] + [0] * (rho - 2) + [1]), ("alternating 01", [i % 2 for i in range(rho)]),
                 ("runs of 3", [(i // 3) % 2 for i in range(rho)])]
        for t in range(3): cases.append(("random #%d" % t, list(rng.integers(0, 2, rho))))
        for name, w in cases:
            vals = []
            for c in (0, 1):
                f = G(w, c).astype(float); m = f.mean(); fu = f - m
                vals.append((m, U2(f), U2(fu), U3(fu) if rho <= 10 else float('nan')))
            m, u2, u2u, u3u = max(vals, key=lambda v: v[2])
            print("   %-34s changes=%2d  mean=%+.3f  U2=%.4f  U2(f-mean)=%.4f  U3(f-mean)=%.4f" % (name, changes(w), m, u2, u2u, u3u))
        sys.stdout.flush()
