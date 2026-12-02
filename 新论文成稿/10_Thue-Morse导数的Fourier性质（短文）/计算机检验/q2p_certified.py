# X1 task3: certified upper bounds for beta_1(w) = sup_x ||B_w(x)||_1  (max column abs sum), all w in {0,1}^L.
# Certification: g_w(x) = max_eps sum_eps' |B_w(x)[eps'][eps]| is Lipschitz with constant Lip = pi*2^L*(2^L-1)
# (each k-string in [0,2^L) gives one path from a fixed start carry; |d/dx e(-Kx)| = 2 pi K; sum_K K = 2^L(2^L-1)/2).
# On a uniform grid of spacing h, sup g <= max_grid g + Lip*h/2.
import numpy as np, sys, time
def run(L, M, chunk=1<<16):
    Lip = np.pi * 2**L * (2**L - 1)
    h = 1.0/M
    err = Lip*h/2
    gridmax = np.zeros(2**L)
    for start in range(0, M, chunk):
        X = (np.arange(start, min(M, start+chunk)) ) * h
        zs = [np.exp(-2j*np.pi*((2**l)*X % 1.0)) for l in range(L)]
        for idx in range(2**L):
            # propagate both columns: P = product, start identity
            p00 = np.ones_like(X, dtype=complex); p01 = np.zeros_like(p00)
            p10 = np.zeros_like(p00); p11 = np.ones_like(p00)
            for l in range(L):
                z = zs[l]
                if (idx >> l) & 1 == 0:
                    # A0 = [[1+z, -1],[0,-z]] ; new = A0 @ P
                    n00 = (1+z)*p00 - p10; n01 = (1+z)*p01 - p11
                    n10 = -z*p10;          n11 = -z*p11
                else:
                    # A1 = [[1,0],[z,-(1+z)]]
                    n00 = p00; n01 = p01
                    n10 = z*p00 - (1+z)*p10; n11 = z*p01 - (1+z)*p11
                p00, p01, p10, p11 = n00, n01, n10, n11
            col0 = np.abs(p00) + np.abs(p10); col1 = np.abs(p01) + np.abs(p11)
            gridmax[idx] = max(gridmax[idx], col0.max(), col1.max())
    cert = np.minimum(gridmax + err, 2.0**L)
    return gridmax, cert, err
Ls = [int(a) for a in sys.argv[1:]] or [3,4,5,6]
for L in Ls:
    Lip = np.pi * 2**L * (2**L - 1)
    M = 1 << int(np.ceil(np.log2(Lip/ (0.01*2**L))))   # error <= 0.005 * 2^L
    t0 = time.time()
    gm, cert, err = run(L, M)
    Eg = gm.mean()/2**L; Ec = cert.mean()/2**L
    exc = [format(i, '0%db' % L)[::-1] for i in range(2**L) if gm[i] > 2**L*(1-1e-9)]
    print("L=%d grid=2^%d err=%.4f  E beta/2^L: grid %.5f certified %.5f -> gamma'_cert = %.4f ; exceptional (w_0..w_{L-1}): %s  [%.0fs]"
          % (L, int(np.log2(M)), err, Eg, Ec, -np.log2(Ec)/L, exc, time.time()-t0))
    sys.stdout.flush()
