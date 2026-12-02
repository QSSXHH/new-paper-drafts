# X1 task3: observed E_c sup_theta |DFT(Delta_c t)| vs bound, plus negative controls (structured c).
import numpy as np
rng = np.random.default_rng(31)
def tm_table(w):
    N = 1 << w; t = np.ones(N)
    for b in range(w): t[((np.arange(N) >> b) & 1) == 1] *= -1
    return t
def supdft(t, c, N):
    u = np.arange(N); f = t * t[(u + c) % N]
    return np.abs(np.fft.fft(f, 8*N)).max()/N   # 8x zero padding (Bernstein: true sup <= 1.25 x this)
print("lam | uniform c: mean sup (exp) | c=2^j (j=lam/2) | c=2^lam-1 | c=2^lam-2^(lam/2) | c=2^a*odd, a=lam/4: mean sup | c=0101..: sup")
for lam in [8, 12, 16, 20]:
    N = 1 << lam; t = tm_table(lam)
    S = [supdft(t, int(rng.integers(1, N)), N) for _ in range(24 if lam < 20 else 8)]
    a = lam//4
    S2 = [supdft(t, (int(rng.integers(0, N >> (a+1)))*2 + 1) << a, N) for _ in range(24 if lam < 20 else 8)]
    alt = int('01'*(lam//2), 2)
    print("%3d | %.4f (2^-%.3f lam) | %.4f | %.4f | %.4f | %.4f (2^-%.3f (lam-a)) | %.4f" % (
        lam, np.mean(S), -np.log2(np.mean(S))/lam, supdft(t, 1 << (lam//2), N), supdft(t, N-1, N),
        supdft(t, N - (1 << (lam//2)), N), np.mean(S2), -np.log2(np.mean(S2))/(lam-a), supdft(t, alt, N)))
# DFT at theta=0 equals cyclic autocorrelation gamma(c): check c=2^j gives -1/3
lam = 16; N = 1 << lam; t = tm_table(lam); u = np.arange(N)
for j in [0, 3, 8]:
    c = 1 << j
    print("gamma_lam(2^%d) = %.5f (expect ~ -1/3)" % (j, (t*t[(u+c)%N]).mean()))
