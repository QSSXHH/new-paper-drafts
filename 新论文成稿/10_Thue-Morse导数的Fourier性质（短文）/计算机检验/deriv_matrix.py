# X1 task2: transfer-matrix form of the truncated DFT of the TM derivative Delta_c t (mod 2^lam).
# Claim: t(k) t((k+c) mod 2^lam) = (-1)^{s(c)} (-1)^{#carries in k+c below lam}.
# DFT_c(theta) = 2^-lam sum_k Delta_c t(k) e(-k theta) = 2^-lam (-1)^{s(c)} (1,1) A_{c_{lam-1}}(2^{lam-1}theta)...A_{c_0}(theta) e_0
import numpy as np
rng = np.random.default_rng(99)
def tm(n):  # vectorised Thue-Morse +-1
    n = np.asarray(n, dtype=np.int64); s = np.zeros_like(n)
    while np.any(n):
        s ^= (n & 1); n >>= 1
    return 1 - 2*s
def A(b, phi):
    z = np.exp(-2j*np.pi*phi)
    if b == 0:
        return np.array([[1+z, -1],[0, -z]], dtype=complex)
    return np.array([[1, 0],[z, -(1+z)]], dtype=complex)
def dft_matrix(c, lam, theta):
    v = np.array([1, 0], dtype=complex)
    for i in range(lam):
        v = A((c >> i) & 1, (2**i)*theta) @ v
    sc = bin(c).count('1')
    return ((-1)**sc) * v.sum() / 2**lam
# check identity
lam = 10; N = 1 << lam; k = np.arange(N)
for trial in range(5):
    c = int(rng.integers(0, N))
    f = tm(k) * tm((k + c) % N)
    for theta in [0.0, 0.1234, 0.3333, 0.77]:
        direct = (f * np.exp(-2j*np.pi*k*theta)).sum()/N
        mat = dft_matrix(c, lam, theta)
        assert abs(direct - mat) < 1e-9, (c, theta, direct, mat)
print("matrix identity verified (lam=10, 5 random c, 4 thetas)")
# sup over theta (fine grid incl. dyadic points) averaged over random c
for lam in [8, 12, 16, 20, 24]:
    sups = []
    grid = np.concatenate([np.linspace(0, 1, 4097, endpoint=False), (np.arange(2**min(lam,12)) + 0.5)/2**min(lam,12)])
    for _ in range(40):
        c = int(rng.integers(1, 1 << lam))
        sups.append(max(abs(dft_matrix(c, lam, th)) for th in grid))
    m = np.mean(sups)
    print("lam=%2d  mean_c sup_theta |DFT(Delta_c t)| ~ %.4f  (=2^{-%.3f lam})  max over c sample %.4f" % (lam, m, -np.log2(m)/lam, max(sups)))
