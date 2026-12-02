# X1 task 23 (route (b)): (1) exact run-chain formula for chi_N(n) = t(n) t(N-n), all n < N (int64);
#                         (2) Fourier mass by dyadic level of the run functions (Lemma 2.1: M_j <= 2).
import numpy as np, sys
def t(x): return 1 - 2 * (np.vectorize(lambda v: bin(int(v)).count("1"))(x) & 1)
def runs(N):
    K = N.bit_length(); bits = [(N >> i) & 1 for i in range(K)]; out = []; s = 0
    for i in range(1, K + 1):
        if i == K or bits[i] != bits[s]: out.append((s, i - s, bits[s])); s = i
    return out
def chain(N, n):
    """borrow count of N - n via the run automaton; returns (-1)^kappa"""
    b = np.zeros_like(n); kap = np.zeros_like(n)
    for (s, L, d) in runs(N):
        z = (n >> s) & ((1 << L) - 1)
        zz = z if d == 0 else ((~z) & ((1 << L) - 1))           # break = first 1 of zz
        has = zz != 0
        low = zz & (-zz); m = np.where(has, np.log2(np.where(has, low, 1)).astype(np.int64), L)
        act = (b == d)
        # inactive
        kin = np.full_like(n, L if d == 0 else 0)
        # active
        kac = np.where(has, (L - m) if d == 0 else m, 0 if d == 0 else L)
        kap += np.where(act, kac, kin)
        b = np.where(act, np.where(has, 1 - d, d), b)
    return 1 - 2 * (kap & 1)
if __name__ == "__main__":
    print("(1) exact run chain vs direct t(n)t(N-n)*t(N):")
    rng = np.random.default_rng(23)
    tests = [2 ** 16, 5 * 2 ** 12, (2 ** 7 + 1) * 2 ** 6, (2 ** 9 - 1) * 2 ** 5, 0b1100111000011110 * 2, int(rng.integers(2 ** 14, 2 ** 15)) * 2]
    for N in tests:
        n = np.arange(1, N, dtype=np.int64)
        direct = t(n) * t(N - n) * t(np.array([N]))[0]
        ok = np.array_equal(direct, chain(N, n))
        print("   N=%d (runs %d): %s" % (N, len(runs(N)), "exact, 0 mismatches" if ok else "MISMATCH"))
    print("\n(2) Fourier mass by exact dyadic level j of run functions on Z/2^L (L=12)")
    L = 12; Q = 1 << L; z = np.arange(Q, dtype=np.int64)
    def first_break(zz):
        has = zz != 0; low = zz & (-zz)
        return np.where(has, np.log2(np.where(has, low, 1)).astype(np.int64), L), has
    funcs = {}
    for d in (0, 1):
        zz = z if d == 0 else ((~z) & (Q - 1))
        m, has = first_break(zz)
        funcs["active d=%d, sign" % d] = np.where(has, 1 - 2 * (((L - m) if d == 0 else m) & 1), 0).astype(float)
        funcs["active d=%d, no-break indicator" % d] = (~has).astype(float)
    k = np.arange(Q); lev = np.where(k == 0, 0, L - np.log2((k & -k).clip(1)).astype(int))
    for name, f in funcs.items():
        F = np.abs(np.fft.fft(f) / Q)
        Mj = [F[lev == j].sum() for j in range(0, L + 1)]
        print("   %-32s  mass at level j=0..12: %s  (max over j>=1: %.3f)" % (name, " ".join("%.2f" % x for x in Mj), max(Mj[1:])))
