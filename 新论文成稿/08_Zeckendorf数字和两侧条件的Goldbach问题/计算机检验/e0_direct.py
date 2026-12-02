# e0_direct.py -- direct computation of the two-sided Zeckendorf local obstruction set E_0(m) up to a bound
# (second implementation; shares no code with e0_automaton.py or lc_zeros.py).
#
# For even N and residues (a, a') mod m: is there an odd n, 1 <= n < N, with z(n) = a and z(N - n) = a' (mod m)?
# E_0(m) = even N for which some pair (a, a') is missing.  z = Zeckendorf sum of digits (F_0 = 1, F_1 = 2, ...).
#
# Method: mask[N] = bitmask (m^2 bits) of attained pairs.  Phase 1: for all odd n <= n1, update all even N at once
# (vectorised over N).  Phase 2: continue n upward only on the N that are still incomplete.  Exact integer arithmetic.
# Run: python -I e0_direct.py m B   (needs numpy; all arrays are 64-bit integers)
import sys
import time
import random
import numpy as np

m = int(sys.argv[1])
B = int(sys.argv[2])
n1 = int(sys.argv[3]) if len(sys.argv) > 3 else 4001
t0 = time.time()

# Fibonacci numbers F_0 = 1, F_1 = 2
F = [1, 2]
while F[-1] <= 4 * B:
    F.append(F[-1] + F[-2])

# z by blocks: for F_k <= n < F_{k+1}, z(n) = 1 + z(n - F_k), and n - F_k < F_{k-1}
z = np.zeros(B + 1, dtype=np.int64)
for k in range(len(F) - 1):
    lo, hi = F[k], min(F[k + 1], B + 1)
    if lo > B:
        break
    z[lo:hi] = 1 + z[0:hi - lo]


def z_greedy(n):
    s = 0
    while n:
        f = max(x for x in F if x <= n)
        n -= f
        s += 1
    return s


rng = random.Random(12345)
for n in list(range(0, 2000)) + [rng.randrange(B + 1) for _ in range(3000)] + [f - 1 for f in F if f - 1 <= B]:
    assert z[n] == z_greedy(n), n
# z is subadditive-type check: z(F_k - 1) = ceil(k/2) for k >= 1 (word 1010...)
for k in range(1, len(F)):
    if F[k] - 1 <= B:
        assert z[F[k] - 1] == (k + 1) // 2, k

zm = z % m
FULL = (1 << (m * m)) - 1
H = B // 2                          # even N = 2i, 0 <= i <= H
zm_odd = zm[1::2]                   # zm_odd[j] = z(2j + 1) mod m
bits = [np.left_shift(np.int64(1), (a * m + zm_odd).astype(np.int64)) for a in range(m)]
mask = np.zeros(H + 1, dtype=np.int64)

# phase 1
for n in range(1, min(n1, B) + 1, 2):
    i0 = (n + 1) // 2               # smallest even N > n is N = n + 1 = 2 i0; N - n = 2(i - i0) + 1
    L = H - i0 + 1
    if L <= 0:
        break
    mask[i0:] |= bits[zm[n]][:L]
t1 = time.time()
last_n = min(n1, B) if min(n1, B) % 2 == 1 else min(n1, B) - 1
# N with N - 1 <= last_n are finished
idx = np.nonzero(mask != FULL)[0]
done_bad = [int(2 * i) for i in idx if 2 * i - 1 <= last_n and i >= 1]
act = np.array([i for i in idx if 2 * i - 1 > last_n], dtype=np.int64)
print("m=%d B=%d: phase 1 (odd n <= %d) %.1fs; incomplete N still active: %d" % (m, B, last_n, t1 - t0, len(act)), flush=True)

n = last_n + 2
it = 0
while len(act) and n < B:
    sel = act[2 * act > n]                               # these N still have this n available
    if len(sel) == 0:
        break
    i0 = (n + 1) // 2
    mask[sel] |= bits[zm[n]][sel - i0]
    it += 1
    if it % 64 == 0:
        mk = mask[act]
        fin = (2 * act - 1) <= n                         # all odd n < N processed
        for i in act[fin & (mk != FULL)]:
            done_bad.append(int(2 * i))
        act = act[(~fin) & (mk != FULL)]
    n += 2
# flush
for i in act:
    if mask[i] != FULL:
        done_bad.append(int(2 * i))
E0 = sorted(set(done_bad))
t2 = time.time()
print("phase 2 %.1fs" % (t2 - t1))
print("RESULT m=%d: even N <= %d with a missing residue pair: %d; largest %s" % (m, B, len(E0), E0[-1] if E0 else None))
print("count in [6, 600000]: %d" % sum(1 for x in E0 if 6 <= x <= 600000))
print("largest 8:", E0[-8:])
fibm1 = {f - 1: k for k, f in enumerate(F)}
print("F_K - 1 among them:", [(x, "F_%d-1" % fibm1[x]) for x in E0 if x in fibm1])
# missing pairs for the 5 largest
for x in E0[-5:]:
    mk = int(mask[x // 2])
    miss = [(a, b) for a in range(m) for b in range(m) if not (mk >> (a * m + b)) & 1]
    print("  N=%d z(N)=%d missing pairs (z(n), z(N-n)) mod %d: %s" % (x, z[x], m, miss))
print("elements:", E0)
