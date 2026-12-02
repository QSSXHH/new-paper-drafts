# X1 task7: uniform Fourier property ("matrix Gelfond") for pattern sequences f_w(n) = (-1)^{e_w(n)}.
# Transfer matrices: digits read from position 0 upward; state s = (n_{i-1},...,n_{i-r}), r = |w|-1.
# Reading digit b at position i: window (b, s_1..s_r) (MSB-first) is compared with w; weight (-1)^{[window==w]} e(b*2^i*theta).
# M(phi)[s'][s] with s' = (b, s_1..s_{r-1}).  Column abs sums of products are <= 2^L (one path per digit string).
# beta_L(w) = sup_x ||M(2^{L-1}x)...M(x)||_1 ;  certified: grid max + Lipschitz (pi 2^L (2^L-1)) * h/2.
# Uniform decay exponent: c_w >= -log2(beta_L/2^L)/L.
import numpy as np, sys, itertools
def build(w):
    r = len(w) - 1
    states = list(itertools.product([0, 1], repeat=r))
    idx = {s: i for i, s in enumerate(states)}
    trans = []   # list of (s_index, b, s'_index, sign)
    wt = tuple(int(ch) for ch in w)
    for s in states:
        for b in (0, 1):
            window = (b,) + s
            sign = -1 if window == wt else 1
            s2 = ((b,) + s)[:r] if r > 0 else ()
            trans.append((idx[s], b, idx[s2], sign))
    return len(states), trans
def products(w, L, X):
    S, trans = build(w)
    P = np.zeros((len(X), S, S), dtype=complex)
    for i in range(S): P[:, i, i] = 1
    for l in range(L):
        z = np.exp(2j*np.pi*((2**l)*X % 1.0))
        M = np.zeros((len(X), S, S), dtype=complex)
        for (s, b, s2, sg) in trans:
            M[:, s2, s] += sg * (z if b == 1 else 1.0)
        P = np.einsum('xij,xjk->xik', M, P)
    return P
def beta_cert(w, L, chunk=1 << 15):
    Lip = np.pi * 2**L * (2**L - 1)
    M = 1 << int(np.ceil(np.log2(Lip / (0.004 * 2**L))))
    h = 1.0 / M; err = Lip * h / 2
    gm = 0.0
    for st in range(0, M, chunk):
        X = np.arange(st, min(M, st + chunk)) * h
        P = products(w, L, X)
        cs = np.abs(P).sum(axis=1).max()
        gm = max(gm, cs)
    return gm, min(gm + err, 2.0**L), M
if __name__ == "__main__":
    ws = sys.argv[1].split(",") if len(sys.argv) > 1 else ["1", "11", "111", "101", "1001", "110", "011", "10", "01", "1011", "0110", "1111"]
    Ls = [int(a) for a in sys.argv[2].split(",")] if len(sys.argv) > 2 else [4, 6, 8]
    for w in ws:
        row = []
        for L in Ls:
            gm, cert, M = beta_cert(w, L)
            c = -np.log2(cert / 2**L) / L
            row.append("L=%d: grid %.4f cert %.4f c>=%.4f" % (L, gm / 2**L, cert / 2**L, c))
        print("w=%-5s states=%d | " % (w, 2**(len(w)-1)) + " | ".join(row))
        sys.stdout.flush()
