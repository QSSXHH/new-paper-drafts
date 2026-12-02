# V10 task 19: independent numeric check of routeb Lemma 4.1 (digit stripping), one form and two forms (Prop T).
# chi_N(X) = t(X) t(N-X).  X = q(2^t n' + n0) + a.  Claim: chi_N(X) = sig(c) * H_{b(c)}(q n' + floor(c/2^t)), c = q n0 + a,
# with H_b(Y) = t(Y) t(N' - b - Y), N' = floor(N/2^t), b(c) = [N mod 2^t < c mod 2^t], sig(c) = t(c mod 2^t) t((N-c) mod 2^t).
# Modulus q unchanged; inner length N_in -> ~N_in/2^t.  Exact integers.
import random
def t(n): return -1 if bin(n).count("1") & 1 else 1
def chi(N, X): return t(X) * t(N - X)
def H(Np, b, Y): return t(Y) * t(Np - b - Y)
rng = random.Random(1919)
bad = tested = 0
for _ in range(400):
    K = rng.randint(16, 40); N = rng.getrandbits(K) | (1 << (K - 1)); N -= N & 1
    q = rng.randint(1, 1 << (K // 3)) | 1; Nin = N // (2 * q); 
    if Nin < 4: continue
    tt = rng.randint(0, max(0, Nin.bit_length() - 2)); a = rng.randint(0, q - 1)
    gam = rng.randint(1, 1 << (K // 3)); dlt = rng.randint(0, gam)
    Np = N >> tt; M = 1 << tt
    for _ in range(40):
        n = rng.randint(0, Nin - 1); n1, n0 = n >> tt, n & (M - 1)
        X = q * n + a
        if X > N: continue
        c = q * n0 + a; b = 1 if (N & (M - 1)) < (c & (M - 1)) else 0
        sig = t(c & (M - 1)) * t((N - c) & (M - 1))
        lhs = chi(N, X); rhs = sig * H(Np, b, q * n1 + (c >> tt))
        tested += 1; bad += (lhs != rhs)
        # second form gamma*n + delta with the same t (Prop T): low t digits again depend only on n0
        Z = gam * n + dlt
        if Z <= N:
            c2 = gam * n0 + dlt; b2 = 1 if (N & (M - 1)) < (c2 & (M - 1)) else 0
            sig2 = t(c2 & (M - 1)) * t((N - c2) & (M - 1))
            lhs2 = chi(N, X) * chi(N, Z); rhs2 = rhs * sig2 * H(Np, b2, gam * n1 + (c2 >> tt))
            tested += 1; bad += (lhs2 != rhs2)
print("Lemma 4.1 stripping (one form + two-form product): tested %d, mismatches %d" % (tested, bad))
