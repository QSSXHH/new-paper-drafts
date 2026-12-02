# v16_g3_l2n_consts.py -- V16: follow-up of check (4) of v16_g3_checks.py. The bound of Lemma tr:lmm:L2Nu,
#   ||u_{omega,c}||_{U^k}^{2^k} <= C_k 2^{-2^k c_k A(omega)}, A = number of digit changes of the rho-digit word of omega,
# with (c_2, C_2) = (0.0760, 1.111), (c_3, C_3) = (0.0419, 1.091), fails at omega = 2^{rho-1}, c = 0 (u == -1, A = 1).
# Here: (a) the required constants max_{omega,c} ||u||^{2^k} 2^{2^k c_k A} and the same with A' = changes without the top digit;
#       (b) the worst omega for each rho; (c) Lemma F2, ||B^{(eta)}_lambda(theta)||_1 <= 2 C_2 (3+lambda) 2^{lambda - c_2 A}, on a theta grid.
# Run: python -I v16_g3_l2n_consts.py   (numpy)
import math
import numpy as np

c2, C2, c3, C3 = 0.0760, 1.111, 0.0419, 1.091


def tv(r):
    n = np.arange(1 << r)
    s = np.zeros(1 << r, dtype=np.int64)
    x = n.copy()
    while x.any():
        s += x & 1
        x >>= 1
    return 1 - 2 * (s & 1)


def act(omega, rho, top=True):
    w = [(omega >> i) & 1 for i in range(rho)]
    L = rho if top else rho - 1
    return sum(1 for i in range(L - 1) if w[i] != w[i + 1])


def u2p(f):
    F = np.fft.fft(f) / len(f)
    return float((np.abs(F) ** 4).sum())


def u3p(f):
    P = len(f)
    idx = (np.arange(P)[None, :] + np.arange(P)[:, None]) % P
    D = f[None, :] * f[idx]
    F = np.fft.fft(D, axis=1) / P
    return float((np.abs(F) ** 4).sum(axis=1).mean())


for k, ck, Ck, rmax, fn in ((2, c2, C2, 14, u2p), (3, c3, C3, 9, u3p)):
    print("k=%d: required constant max ||u||^{2^k} 2^{2^k c_k A}; stated C_k=%.3f" % (k, Ck))
    for rho in range(2, rmax + 1):
        P = 1 << rho
        t = tv(rho)
        best, bestw, best2, bestw2 = 0.0, None, 0.0, None
        for omega in range(P):
            A = act(omega, rho, True)
            A2 = act(omega, rho, False)
            for c in (0, 1):
                f = (t * t[(np.arange(P) + omega + c) % P]).astype(float)
                g = fn(f)
                v = g * 2 ** (2 ** k * ck * A)
                v2 = g * 2 ** (2 ** k * ck * A2)
                if v > best:
                    best, bestw = v, (omega, c, A)
                if v2 > best2:
                    best2, bestw2 = v2, (omega, c, A2)
        print("  rho=%2d: with A: %.4f at (omega,c,A)=%s;  with A' (no top digit): %.4f at %s" % (rho, best, bestw, best2, bestw2))


def Bnorm1(eta_bits, theta):
    B = np.eye(2, dtype=complex)
    for i, b in enumerate(eta_bits):
        ph = np.exp(2j * np.pi * (2 ** i) * theta)
        Mi = np.array([[1 + ph, -1], [0, -ph]]) if b == 0 else np.array([[-1, 0], [-ph, 1 + ph]])
        B = Mi @ B
    return np.abs(B).sum(axis=0).max()


print("Lemma F2: max over windows eta (all, length lambda) and theta in a grid of ||B||_1 / (2 C_2 (3+lambda) 2^{lambda - c_2 A})")
for lam in range(2, 11):
    worst = 0.0
    thetas = np.linspace(0, 1, 129)[:-1]
    for H in range(1 << lam):
        bits = [(H >> i) & 1 for i in range(lam)]
        A = act(H, lam, True)
        bound = 2 * C2 * (3 + lam) * 2 ** (lam - c2 * A)
        m = max(Bnorm1(bits, th) for th in thetas)
        worst = max(worst, m / bound)
    print("  lambda=%2d: %.4f" % (lam, worst))
