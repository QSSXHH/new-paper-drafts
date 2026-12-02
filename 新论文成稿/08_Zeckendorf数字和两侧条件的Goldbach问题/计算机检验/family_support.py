# family_support.py -- exact joint support of (z(n), kappa_N(n)), n odd, for N = F_K - 1 (alternating word), K <= Kmax,
# computed by running the carry automaton along 1010... with INTEGER pairs (z of the x-prefix, z of the y-prefix) per state.
# Checks the triangle shape T(K):
#   K even (z(N) = K/2):   row kappa=0: z in [1, z(N)-1];  row k>=1: z in [2k-1, z(N)+1-k]   (all integers, no gaps)
#   K odd  (z(N)=(K+1)/2): row kappa=0: z in [1, z(N)-1];  row k>=1: z in [2k,   z(N)-k]
# (rows present as long as the interval is non-empty, except the one-point row k=(K+1)/6 when K = 5 mod 6, which is empty).
# This is the base of the induction in the proof of the triangle theorem.  Run: python -I family_support.py Kmax
import sys


def live_set(box):
    step = lambda s, e: (s[0] + s[1] + e, s[0] + e)
    allp = [(a, b) for a in range(-box, box + 1) for b in range(-box, box + 1)]
    inbox = lambda s: abs(s[0]) <= box and abs(s[1]) <= box
    reach, stack = {(0, 0)}, [(0, 0)]
    while stack:
        s = stack.pop()
        for e in (-1, 0, 1, 2):
            t = step(s, e)
            if inbox(t) and t not in reach:
                reach.add(t)
                stack.append(t)
    co = {s for s in allp if s[0] == 0}
    grow = True
    while grow:
        grow = False
        for s in allp:
            if s not in co and any(inbox(step(s, e)) and step(s, e) in co for e in (-1, 0, 1, 2)):
                co.add(s)
                grow = True
    return reach & co


LIVE = live_set(10)
Kmax = int(sys.argv[1]) if len(sys.argv) > 1 else 120
state = {(0, 0, 0, 0, 0, 0): {(0, 0)}}
zN = 0
uN = wN = 0
bad_shapes = 0
checked = 0
for K in range(1, Kmax + 1):
    b = 1 if K % 2 == 1 else 0
    new = {}
    for (D, Dp, px, py, u, w), pairs in state.items():
        for x in (0, 1):
            if x and px:
                continue
            for y in (0, 1):
                if y and py:
                    continue
                e = x + y - b
                nD, nDp = D + Dp + e, D + e
                if (nD, nDp) not in LIVE:
                    continue
                key = (nD, nDp, x, y, (x + u + w) & 1, (x + u) & 1)
                s = new.setdefault(key, set())
                for (a, c) in pairs:
                    s.add((a + x, c + y))
    state = new
    zN += b
    uN, wN = (b + uN + wN) & 1, (b + uN) & 1
    if uN != 0:
        continue
    supp = set()
    for (D, Dp, px, py, u, w), pairs in state.items():
        if D == 0 and u == 1:
            for (a, c) in pairs:
                supp.add((a, a + c - zN))
    # expected triangle
    exp = set()
    for k in range(0, K):
        if k == 0:
            lo, hi = 1, zN - 1
        elif K % 2 == 0:
            lo, hi = 2 * k - 1, zN + 1 - k
        else:
            lo, hi = 2 * k, zN - k
        if K % 6 == 5 and k == (K + 1) // 6:
            continue                      # observed: for K = 5 (mod 6) the one-point row k=(K+1)/6 is empty
        for zz in range(lo, hi + 1):
            exp.add((zz, k))
    checked += 1
    if supp != exp:
        bad_shapes += 1
        print("K=%d: support differs from the triangle; extra %s missing %s" % (K, sorted(supp - exp)[:6], sorted(exp - supp)[:6]))
print("checked even N = F_K - 1 for K <= %d: %d values of K; support == triangle except %d" % (Kmax, checked, bad_shapes))
