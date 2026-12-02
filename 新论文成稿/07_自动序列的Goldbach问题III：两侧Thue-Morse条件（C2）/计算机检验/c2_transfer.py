# Task 31 (C2_transfer): numerics.
# (1) Lemma 1.1 (uniform odd-denominator bound): max over ALL windows eta of length lam of ||B^(eta)_lam(a/d')||_1 / 2^lam,
#     d' in {3,5,7,9,15}; exhaustive over eta (vectorised doubling), complex128 matrices M_0, M_1 of C2_lemmas.
# (2) Incompatibility of the original (K_x) with (PNT_x): kappa_N = (log^2 N / N) * sum_{a odd < N} 2 (t(a)t(N-a) - m_N)/log a
#     for N = 3*2^k and 5*2^k (m_N = mean of t(a)t(N-a) over odd a < N); exact integer t-values (int64).
# (3) Fourier l^1 exponents of the window functions u_{H,0}(y) = t(y) t(y+H) on Z/2^rho (random H), versus t_rho itself:
#     beta = log2(sum_xi |u^(xi)|) / rho  (the Mauduit-Rivat l^1 quantity; Parseval gives beta <= 1/2).
import numpy as np, math, sys

def tm(n):  # Thue-Morse +-1, int64 array
    n = np.asarray(n, dtype=np.int64); s = np.zeros_like(n)
    m = n.copy()
    while np.any(m):
        s ^= (m & 1); m >>= 1
    return (1 - 2 * s).astype(np.int64)

def M(b, phi):
    e = np.exp(2j * np.pi * phi)
    if b == 0: return np.array([[1 + e, -1], [0, -e]], dtype=complex)
    return np.array([[-1, 0], [-e, 1 + e]], dtype=complex)

print("(1) max_eta ||B^(eta)_lam(a/d')||_1 / 2^lam  (all windows eta of length lam)")
for dprime in (3, 5, 7, 9, 15):
    a = 1
    theta = a / dprime
    B = np.array([np.eye(2, dtype=complex)])
    row = []
    for lam in range(1, 17):
        phi = (2 ** (lam - 1)) * theta % 1.0
        M0, M1 = M(0, phi), M(1, phi)
        B = np.concatenate([np.einsum('ij,njk->nik', M0, B), np.einsum('ij,njk->nik', M1, B)])
        if lam in (4, 8, 12, 16):
            colsum = np.abs(B).sum(axis=1).max(axis=1)        # ||.||_1 = max column sum
            row.append((lam, colsum.max() / 2 ** lam))
    rates = [(-math.log2(v) / lam) for lam, v in row]
    print(f"  d'={dprime:2d}: " + "  ".join(f"lam={lam}: {v:.4f}" for lam, v in row) + "   decay exponent -log2/lam: " + " ".join(f"{r:.3f}" for r in rates))
sys.stdout.flush()

print("(2) kappa_N = (log^2 N/N) sum_{a odd<N} 2(t(a)t(N-a)-m_N)/log a")
for base in (3, 5):
    for k in range(14, 23, 2):
        N = base * 2 ** k
        a = np.arange(3, N, 2, dtype=np.int64)
        g = tm(a) * tm(N - a)
        mN = g.mean()
        kap = (math.log(N) ** 2 / N) * float(np.sum(2.0 * (g - mN) / np.log(a.astype(float))))
        # prime-free check of the local means on 8 blocks
        blocks = [float(g[i * len(g) // 8:(i + 1) * len(g) // 8].mean()) for i in range(8)]
        print(f"  N={base}*2^{k}: m_N={mN:+.4f}  kappa_N={kap:+.4f}  block means " + " ".join(f"{b:+.2f}" for b in blocks))
sys.stdout.flush()

print("(3) l^1 exponents beta = log2(sum|u^|)/rho")
rng = np.random.default_rng(31)
for rho in (10, 12, 14, 16):
    y = np.arange(2 ** rho, dtype=np.int64)
    t = tm(y)
    lt = math.log2(np.abs(np.fft.fft(t) / 2 ** rho).sum()) / rho
    bets = []; bmax = []
    for _ in range(20):
        H = int(rng.integers(0, 2 ** rho))
        u = t * tm((y + H) % (2 ** rho))
        bets.append(math.log2(np.abs(np.fft.fft(u) / 2 ** rho).sum()) / rho)
        bmax.append(math.log2(np.abs(np.fft.fft(u) / 2 ** rho).max()) / rho)
    print(f"  rho={rho}: t_rho beta={lt:.3f} | u_H (20 random H): beta mean {np.mean(bets):.3f} max {np.max(bets):.3f}; "
          f"log2 max|u^|/rho mean {np.mean(bmax):.3f} max {np.max(bmax):.3f}")
