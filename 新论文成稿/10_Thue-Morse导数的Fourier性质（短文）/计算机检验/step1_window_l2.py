# X1 task4: short-window L^2 mass of the DFT of the window derivative g_c(x) = g(x) g(x+c),
# g(x) = t(floor(x/2^j) mod 2^W) on Z/2^M, M = j + W.  Quantity (RS Lemma 11 shape):
#   Q_c(lambda) = sup_t sum_{0<=k<2^{M-lambda}} |G_c(k+t)|^2 ,  G_c(t) = 2^-M sum_x g_c(x) e(-x t / 2^M)
# sup over t approximated on the grid t in (1/4)Z (4x zero padding).  Average over c and controls.
import numpy as np, sys
rng = np.random.default_rng(2027)
def tm(n):
    n = np.asarray(n, dtype=np.int64).copy(); s = np.zeros_like(n)
    while np.any(n):
        s ^= (n & 1); n >>= 1
    return 1 - 2*s
def window_fn(j, W):
    M = j + W; x = np.arange(1 << M)
    return tm((x >> j) & ((1 << W) - 1)).astype(float)
def Q(gc, M, lam, pad=4):
    N = 1 << M
    F = np.fft.fft(gc, pad*N) / N          # F[i] = G_c(i/pad)
    P = np.abs(F)**2
    K = (1 << (M - lam)) * pad               # window of 2^{M-lam} integer steps = K grid points
    cs = np.concatenate([[0.0], np.cumsum(np.concatenate([P, P[:K]]))])
    win = cs[K:K+len(P)] - cs[:len(P)]
    return win.max() / pad                   # each integer step contains pad grid points
j, W = 2, 16
M = j + W
g = window_fn(j, W); N = 1 << M; x = np.arange(N)
print("window g: j=%d W=%d M=%d ; trivial bound for Q is 1" % (j, W, M))
print("lam | E_c Q (uniform c) | c = 2^a*odd, a=lam-3 | c = 2^a*odd, a=lam+2 | c=2^(lam//2) | c=0 | bound 8pi^2(2+lam ln2)^2 rho_10^{(lam-j)/10}")
for lam in [6, 8, 10, 12, 14]:
    vals = []
    for _ in range(12):
        c = int(rng.integers(1, N))
        vals.append(Q(g * g[(x + c) % N], M, lam))
    def ctrl(a):
        c = ((int(rng.integers(0, N >> (a+1)))*2 + 1) << a) % N
        return Q(g * g[(x + c) % N], M, lam)
    c_pow = 1 << (lam // 2)
    bound = 8*np.pi**2*(2 + lam*np.log(2))**2 * 0.25449**((lam - j)/10)
    print("%3d | %.4f | %.4f | %.4f | %.4f | %.4f | %.1f" % (lam, np.mean(vals), ctrl(max(lam-3, 0)), ctrl(lam+2),
          Q(g * g[(x + c_pow) % N], M, lam), Q(g * g, M, lam), bound))
    sys.stdout.flush()
