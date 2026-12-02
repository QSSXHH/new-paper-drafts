# X1 task 41: for a0 = 1, check  L_top(N) <= 1 + (length of the run of N_{K-2}, N_{K-3}, ... in {0,1,2,b-1}), and L_top = 0 if N_{K-1} not in {1,2}
import random
def digits(N, b):
    d = []
    while N: d.append(N % b); N //= b
    return d
def cm(Ni, b, a0):
    A = [[0, 0], [0, 0]]
    for beta in (0, 1):
        for d in range(b):
            if d == a0: continue
            bp = 1 if d + beta > Ni else 0
            if Ni - d - beta + b * bp == a0: continue
            A[beta][bp] += 1
    return A
def ltop(N, b, a0):
    Nd = digits(N, b); K = len(Nd); h = (1, 0)
    for i in range(K - 1, 0, -1):
        A = cm(Nd[i], b, a0)
        h = (A[0][0] * h[0] + A[0][1] * h[1], A[1][0] * h[0] + A[1][1] * h[1])
        x, y = h
        if x > 0 and y > 0 and 2 * x >= y and 2 * y >= x: return K - 1 - i, Nd
    return K - 1, Nd
rng = random.Random(41); bad = 0; tot = 0; mx = 0
for b in (7, 11, 31, 101):
    for _ in range(4000):
        K = rng.randrange(5, 30)
        top = rng.choice((1, 2, rng.randrange(1, b)))
        N = top * b ** (K - 1) + sum(rng.choice((0, 1, 2, b - 1, b - 1, rng.randrange(b))) * b ** i for i in range(K - 1))
        L, Nd = ltop(N, b, 1)
        run = 0
        for i in range(len(Nd) - 2, 0, -1):
            if Nd[i] in (0, 1, 2, b - 1): run += 1
            else: break
        bound = 0 if Nd[-1] not in (1, 2) else 1 + run
        tot += 1; mx = max(mx, L)
        if L > bound: bad += 1
print('(E) a0 = 1: L_top(N) <= [N_{K-1} in {1,2}](1 + run of {0,1,2,b-1}): %d N (b = 7, 11, 31, 101), %d violations, max L_top %d' % (tot, bad, mx))
