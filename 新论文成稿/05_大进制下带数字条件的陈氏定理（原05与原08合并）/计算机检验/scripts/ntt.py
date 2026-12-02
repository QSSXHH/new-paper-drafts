# X1 task 39: exact integer convolution by the number-theoretic transform (mod 998244353), numpy int64 only.
# Products of two residues are < 2^60, so int64 never overflows.  Used for counts <= 10^6 (< the modulus), hence exact.
import numpy as np

MOD = 998244353
G = 3

def _roots(n):
    # w^0, ..., w^{n/2-1} for a primitive n-th root w, computed by vectorised doubling
    w = pow(G, (MOD - 1) // n, MOD)
    r = np.ones(n // 2, dtype=np.int64)
    k = 1
    while k < n // 2:
        step = pow(w, k, MOD)
        r[k:2 * k] = r[:min(k, n // 2 - k)] * step % MOD
        k *= 2
    return r

_cache = {}
def _bitrev(n):
    if n not in _cache:
        bits = n.bit_length() - 1
        idx = np.arange(n, dtype=np.int64)
        rev = np.zeros(n, dtype=np.int64)
        for i in range(bits):
            rev |= ((idx >> i) & 1) << (bits - 1 - i)
        _cache[n] = rev
    return _cache[n]

def ntt(a, invert=False):
    n = a.shape[0]
    a = a[_bitrev(n)] % MOD
    roots = _roots(n)
    if invert:
        roots = np.concatenate(([1], roots[1:][::-1] * 0 + 0))  # placeholder, replaced below
        winv = pow(pow(G, (MOD - 1) // n, MOD), MOD - 2, MOD)
        roots = np.ones(n // 2, dtype=np.int64)
        k = 1
        while k < n // 2:
            step = pow(winv, k, MOD)
            roots[k:2 * k] = roots[:min(k, n // 2 - k)] * step % MOD
            k *= 2
    h = 1
    while h < n:
        tw = roots[:: n // (2 * h)][:h]
        a = a.reshape(-1, 2, h)
        u = a[:, 0, :].copy()
        v = a[:, 1, :] * tw % MOD
        a[:, 0, :] = (u + v) % MOD
        a[:, 1, :] = (u - v) % MOD
        a = a.reshape(n)
        h *= 2
    if invert:
        ninv = pow(n, MOD - 2, MOD)
        a = a * ninv % MOD
    return a

def convolve_many(A_list, B_list, pairs, n):
    """Exact convolutions A_i * B_j for (i, j) in pairs; inputs are int arrays of length <= n/2."""
    FA = [ntt(np.pad(x.astype(np.int64), (0, n - x.shape[0]))) for x in A_list]
    FB = [ntt(np.pad(x.astype(np.int64), (0, n - x.shape[0]))) for x in B_list]
    out = {}
    for (i, j) in pairs:
        out[(i, j)] = ntt(FA[i] * FB[j] % MOD, invert=True)
    return out

if __name__ == '__main__':
    rng = np.random.default_rng(1)
    for n in (8, 64, 1024):
        x = rng.integers(0, 50, n // 2); y = rng.integers(0, 50, n // 2)
        c = ntt(ntt(np.pad(x, (0, n // 2))) * ntt(np.pad(y, (0, n // 2))) % MOD, invert=True)
        d = np.convolve(x, y)
        assert np.array_equal(c[:len(d)], d), n
    print('ntt self-test ok')
