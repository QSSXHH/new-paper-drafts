# X1 task 24: check of the expansion used in Lemma B, route 1:
#   for odd n, e(n b/2^e) = sum_{psi mod 2^e} c_psi psi(n), c_psi = tau(conj psi, b)/phi(2^e), and |c_psi| <= 2^{1-e/2}.
import numpy as np, cmath
def chars(e):
    """all Dirichlet characters mod 2^e as arrays on residues 0..2^e-1 (0 on even)"""
    M = 1 << e; out = []
    if e == 1: return [np.array([0, 1], dtype=complex)]
    if e == 2:
        a = np.zeros(4, complex); a[1] = 1; a[3] = 1; b = np.zeros(4, complex); b[1] = 1; b[3] = -1; return [a, b]
    # (Z/2^e)^* = <-1> x <5>, order of 5 is 2^{e-2}
    ind = {}
    for s in (0, 1):
        x = 1 if s == 0 else M - 1
        for t in range(1 << (e - 2)):
            ind[(x * pow(5, t, M)) % M] = (s, t)
    for u in (0, 1):
        for v in range(1 << (e - 2)):
            a = np.zeros(M, complex)
            for n, (s, t) in ind.items():
                a[n] = (-1) ** (u * s) * cmath.exp(2j * cmath.pi * v * t / (1 << (e - 2)))
            out.append(a)
    return out
for e in range(1, 10):
    M = 1 << e; X = chars(e); n = np.arange(M); odd = (n % 2 == 1)
    worst = 0.0; maxerr = 0.0
    for b in range(1, M, 2):
        target = np.exp(2j * np.pi * n * b / M)
        cs = [(np.conj(psi) * target).sum() / (M // 2) for psi in X]
        recon = sum(c * psi for c, psi in zip(cs, X))
        maxerr = max(maxerr, np.abs(recon[odd] - target[odd]).max())
        worst = max(worst, max(abs(c) for c in cs) / 2 ** (1 - e / 2))
    print("e=%d: #chars=%d  max reconstruction error %.1e   max |c_psi| / 2^{1-e/2} = %.3f" % (e, len(X), maxerr, worst))
