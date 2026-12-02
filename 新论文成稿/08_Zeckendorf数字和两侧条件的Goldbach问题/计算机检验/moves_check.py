# moves_check.py -- random test of the local moves (T), (S_1), (S_t) of the finiteness proof: for random Zeckendorf words b, choose
# disjoint sites greedily, apply random moves and a random split of the other ones; check that x and y are Zeckendorf words (no adjacent
# ones), that val(x)+val(y)=N, and that kappa equals the number of carry-loss units claimed.  Run: python -I moves_check.py
import random
rng = random.Random(11)
F = [1, 2]
while len(F) < 200:
    F.append(F[-1] + F[-2])


def zeck(n):
    d = {}
    for j in range(len(F) - 1, -1, -1):
        if F[j] <= n:
            d[j] = 1
            n -= F[j]
    return d


fails = tests = 0
for it in range(20000):
    L = rng.randrange(8, 60)
    b = [0] * L
    j = L - 1
    while j >= 0:               # random Zeckendorf word: after a one, at least one zero
        if rng.random() < 0.5:
            b[j] = 1
            j -= 2 + (rng.randrange(0, 6) if rng.random() < 0.3 else 0)
        else:
            j -= 1
    N = sum(F[i] for i in range(L) if b[i])
    used = set()
    x = [0] * (L + 1)
    y = [0] * (L + 1)
    units = 0
    for p in range(L - 1, -1, -1):
        if not b[p] or p in used:
            continue
        r = rng.random()
        # triple
        if r < 0.4 and p >= 4 and b[p - 2] and b[p - 4] and not ({p - 2, p - 4} & used):
            used |= {p, p - 2, p - 4}
            x[p - 1] = x[p - 4] = y[p - 1] = y[p - 4] = 1
            units += 1
            continue
        gap = 0
        while p - gap - 1 >= 0 and b[p - gap - 1] == 0:
            gap += 1
        clean = p >= 2 and gap >= 2 and (p == 2 or gap >= 3)
        if r < 0.7 and clean and (gap < 5 or rng.random() < 0.5):
            used.add(p)
            if rng.random() < 0.5:
                x[p - 1] = y[p - 2] = 1
            else:
                x[p - 2] = y[p - 1] = 1
            units += 1
            continue
        if r < 0.9 and gap >= 3:
            t = rng.randrange(1, (gap - 1) // 2 + 1)
            used.add(p)
            outs = [p - 2 * i + 1 for i in range(1, t + 1)] + [p - 2 * t]
            last_pair = (outs[-2], outs[-1])
            side = rng.randrange(2)
            (x if side else y)[last_pair[0]] = 1
            (y if side else x)[last_pair[1]] = 1
            for q in outs[:-2]:
                (x if rng.random() < 0.5 else y)[q] = 1
            units += t
            continue
        used.add(p)
        (x if rng.random() < 0.5 else y)[p] = 1
    tests += 1
    ok = all(not (x[i] and x[i + 1]) for i in range(L)) and all(not (y[i] and y[i + 1]) for i in range(L))
    n = sum(F[i] for i in range(L + 1) if x[i])
    n2 = sum(F[i] for i in range(L + 1) if y[i])
    ok = ok and n + n2 == N
    kappa = sum(x) + sum(y) - sum(b)
    ok = ok and kappa == units and len(zeck(n)) == sum(x) and len(zeck(n2)) == sum(y)
    if not ok:
        fails += 1
print("random words: %d, failures (validity, value, kappa, z) = %d" % (tests, fails))
