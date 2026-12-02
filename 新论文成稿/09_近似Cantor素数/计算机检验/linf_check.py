# X1 task6 (P1u): L-infinity saving for characters mod 3^k on the 0/1-digit set
#   D_k = { d = 1 + sum_{1<=i<k} eps_i 3^i : eps_i in {0,1} }   (|D_k| = 2^{k-1})
# For each conductor 3^i (2 <= i <= k) report  max |sum_{d in D_k} chi(d)| / |D_k|  over characters of that conductor,
# and compare with the proven bound sqrt(2) (sqrt(3)/2)^{floor(i/2)}.  Negative control: conductor 3 (ratio 1),
# and a random subset of units of the same size (expected ratio ~ sqrt(log)/sqrt(|D|)).
import numpy as np, sys
rng = np.random.default_rng(3)
def run(k):
    q = 3**k; phi = 2*3**(k-1)
    # discrete log table base 2 (2 is a primitive root mod 3^k)
    ind = np.full(q, -1, dtype=np.int64)
    x = 1
    for e in range(phi):
        ind[x] = e
        x = (x*2) % q
    # D_k
    D = np.array([1], dtype=np.int64)
    for i in range(1, k):
        D = np.concatenate([D, D + 3**i])
    H = np.bincount(ind[D], minlength=phi).astype(float)
    S = np.fft.fft(H)            # S[c] = sum_d e(-c ind(d)/phi): conj of chi_c sum, same modulus
    A = np.abs(S) / len(D)
    out = {}
    c = np.arange(phi)
    v3 = np.zeros(phi, dtype=int)
    cc = c.copy()
    for _ in range(k):
        m = (cc % 3 == 0) & (cc > 0)
        v3[m] += 1; cc[m] //= 3
    for i in range(2, k+1):
        mask = (c > 0) & (v3 == k - i)
        out[i] = A[mask].max()
    cond3 = A[3**(k-1)]            # c = 3^{k-1}: quadratic character mod 3
    # random control: random units of the same size
    U = rng.choice(np.array([u for u in range(1, min(q, 10**7)) if u % 3 != 0] if q <= 10**6 else []), len(D), replace=False) if q <= 10**6 else None
    rnd = None
    if U is not None:
        Hr = np.bincount(ind[U], minlength=phi).astype(float)
        Ar = np.abs(np.fft.fft(Hr))/len(U)
        rnd = Ar[(c > 0) & (v3 == 0)].max()
    return out, cond3, rnd
for k in range(4, int(sys.argv[1]) + 1 if len(sys.argv) > 1 else 14):
    out, cond3, rnd = run(k)
    i = k
    bound = np.sqrt(2) * (np.sqrt(3)/2)**(i//2)
    print("k=%2d |D|=%6d  primitive max ratio = %.4f (= 3^{-%.4f k})  proven bound %.4f  sqrt-cancel 2^{-(k-1)/2}=%.4f  cond-3 ratio=%.3f  random-set=%s"
          % (k, 2**(k-1), out[k], -np.log(out[k])/np.log(3)/k, bound, 2**(-(k-1)/2), cond3,
             "%.4f" % rnd if rnd is not None else "-"))
    sys.stdout.flush()
print("per-conductor max ratios for the last k:", {i: round(v, 4) for i, v in out.items()})
