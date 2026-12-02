# support_dp.py -- exact support of (z(n), z(N-n)) over odd n, 1 <= n < N, for an even N given by its Zeckendorf word.
# Carry automaton of Section 4 (live carry pairs (D, D'), last digits of x and y, parities (val, val') of the x-prefix), with the
# set of pairs (z of the x-prefix, z of the y-prefix) stored as a bitmask: bit a + B*c  <->  (a, c).
# Library (used by m8_recheck.py); run alone it compares with brute force for all even N <= 3000:  python -I support_dp.py
import sys

F = [1, 2]
while len(F) < 400:
    F.append(F[-1] + F[-2])


def live_set(box=10):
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


def word_of(N):
    """Zeckendorf word of N >= 1, most significant digit first."""
    j = max(i for i in range(len(F)) if F[i] <= N)
    w = []
    for i in range(j, -1, -1):
        if F[i] <= N:
            w.append(1); N -= F[i]
        else:
            w.append(0)
    return w


def value(w):
    L = len(w)
    return sum(F[L - 1 - i] for i in range(L) if w[i])


def support(w):
    """w: Zeckendorf word (MSB first) of an even N. Returns (B, mask): bit a + B*c set iff some odd n < N has z(n) = a, z(N-n) = c."""
    Z = sum(w)
    B = 2 * Z + 4                     # z(n) + z(N-n) <= 2Z + O(1) is far more than enough: z(n), z(n') <= len(w)/2 + 1
    B = len(w) + 3
    state = {(0, 0, 0, 0, 0, 0): 1}
    for b in w:
        new = {}
        for (D, Dp, px, py, u, v), msk in state.items():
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
                    key = (nD, nDp, x, y, (x + u + v) & 1, (x + u) & 1)
                    new[key] = new.get(key, 0) | (msk << (x + B * y))
        state = new
    out = 0
    for (D, Dp, px, py, u, v), msk in state.items():
        if D == 0 and u == 1:
            out |= msk
    return B, out


def pairs(B, mask):
    res = []
    i = 0
    while mask:
        if mask & 1:
            res.append((i % B, i // B))
        mask >>= 1
        i += 1
    return res


def obstructed(prs, m):
    """True iff some (a, a') mod m is missing among the pairs."""
    seen = set((a % m, c % m) for a, c in prs)
    return len(seen) < m * m


if __name__ == "__main__":
    # self-test against brute force for all even N <= 3000 and m = 2..5
    def z(n):
        c = 0
        while n:
            j = max(i for i in range(len(F)) if F[i] <= n)
            n -= F[j]; c += 1
        return c
    bad = 0
    for N in range(2, 3001, 2):
        B, msk = support(word_of(N))
        got = set(pairs(B, msk))
        exp = set((z(n), z(N - n)) for n in range(1, N, 2))
        if got != exp:
            bad += 1
            print("mismatch", N)
    print("self-test even N <= 3000: mismatches", bad)
