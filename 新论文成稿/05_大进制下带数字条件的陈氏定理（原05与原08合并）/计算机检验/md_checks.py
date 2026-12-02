# md_checks.py -- V10 task 46: integer checks for the two-sided missing-digit module (v2).
# Run: /e/Anaconda/python -I md_checks.py > md_checks.log
import random


def cm(Ni, b, a0):
    A = [[0, 0], [0, 0]]
    for beta in (0, 1):
        for d in range(b):
            if d == a0:
                continue
            bp = 1 if d + beta > Ni else 0
            if Ni - d - beta + b * bp == a0:
                continue
            A[beta][bp] += 1
    return A


def balanced(x, y):
    return x > 0 and y > 0 and 2 * x >= y and 2 * y >= x


# (1) mediant lemma: digits N_i for which both columns have positive entries with ratio in [1/2,2]
#     ("self-balancing digits"); then position i is balanced for EVERY non-zero h_{i+1}.
print("(1) self-balancing digits: complement listed (digits t for which some column fails)")
for b in list(range(5, 41)) + [101, 1000]:
    out = {}
    for a0 in (range(1, b) if b <= 40 else (1, 2)):
        bad = []
        for t in range(b):
            A = cm(t, b, a0)
            ok = all(balanced(A[0][c], A[1][c]) for c in (0, 1))
            if not ok:
                bad.append(t)
        out[a0] = bad
    if b <= 12 or b in (101, 1000):
        print(f"   b={b}: a0=1 -> {out[1]}; a0=2 -> {out[2]}; max #bad over the a0 tested = {max(len(v) for v in out.values())}")
    assert out[1] == [0, 1, 2, b - 1], (b, out[1])
print("   a0 = 1: complement is exactly {0,1,2,b-1} for every 5 <= b <= 40 and b = 101, 1000 (asserted)")

# (2) every column has a positive entry (so h_i != 0 whenever h_{i+1} != 0), all b, a0, t
okcol1 = True
fails = set()
for b in range(5, 61):
    for a0 in range(1, b):
        for t in range(b):
            A = cm(t, b, a0)
            for c in (0, 1):
                if A[0][c] == 0 and A[1][c] == 0:
                    fails.add((a0 == b - 1, t == b - 1, c))
                    if a0 == 1:
                        okcol1 = False
print("(2) a0 = 1: every column of every A_i has a positive entry (5<=b<=60):", okcol1,
      "; all zero columns found are of type (a0=b-1, t=b-1, column):", sorted(fails))

# (3) L_top <= K-1 - max{i <= K-2: N_i self-balancing} when N_{K-1} in {1,2} (a0 = 1), random N, exact
rng = random.Random(46)
viol = 0
tot = 0
for b in (7, 11, 31, 101):
    for _ in range(3000):
        K = rng.randrange(5, 30)
        top = rng.choice((1, 2))
        Nd = [rng.choice((0, 1, 2, b - 1, rng.randrange(b))) for _ in range(K - 1)] + [top]
        h = (1, 0)
        istar = None
        for i in range(K - 1, 0, -1):
            A = cm(Nd[i], b, 1)
            h = (A[0][0] * h[0] + A[0][1] * h[1], A[1][0] * h[0] + A[1][1] * h[1])
            if balanced(*h):
                istar = i
                break
        Ltop = K - 1 - istar if istar is not None else K - 1
        cand = [i for i in range(1, K - 1) if 3 <= Nd[i] <= b - 2]
        bound = K - 1 - max(cand) if cand else K - 1
        tot += 1
        if Ltop > bound:
            viol += 1
print(f"(3) a0=1, top digit in {{1,2}}: L_top <= K-1-max{{i: 3<=N_i<=b-2}}: {tot} N, {viol} violations")


# (4) Proposition 2.3 by brute force: N = 2b^{K-1} +- 2 has no p + P2 with p, P2 free of the digit 1
def has1(n, b):
    while n:
        if n % b == 1:
            return True
        n //= b
    return False


def omega(n):
    c = 0
    p = 2
    while p * p <= n:
        while n % p == 0:
            n //= p
            c += 1
        p += 1
    if n > 1:
        c += 1
    return c


def isprime(n):
    if n < 2:
        return False
    p = 2
    while p * p <= n:
        if n % p == 0:
            return False
        p += 1
    return True


for b in (3, 5, 7, 10):
    for K in (4, 5):
        for N in (2 * b ** (K - 1) + 2, 2 * b ** (K - 1) - 2):
            reps = 0
            for p in range(2, N):
                if isprime(p) and not has1(p, b) and not has1(N - p, b) and N - p >= 1 and omega(N - p) <= 2:
                    reps += 1
            print(f"(4) b={b} K={K} N={N}: representations p+P2 with p, P2 free of digit 1: {reps}")
