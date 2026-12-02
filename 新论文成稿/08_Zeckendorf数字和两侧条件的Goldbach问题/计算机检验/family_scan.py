# family_scan.py -- the family N = F_K - 1 (Zeckendorf word 1010..., alternating, length K) for many m.
# Every prefix of the infinite alternating word 101010... is the word of some F_K - 1, so ONE run of the deterministic automaton A_m
# along this word decides "F_K - 1 in E_0(m)" for all K <= Kmax at once. Same carry/parity automaton as e0_automaton_alt.py.
# Output, for each m: the K (with F_K - 1 even) for which F_K - 1 lies in E_0(m), the largest such K, and the number of missing
# residue pairs along K.   Run: python -I family_scan.py mmax Kmax
import sys

mmax = int(sys.argv[1]) if len(sys.argv) > 1 else 20
Kmax = int(sys.argv[2]) if len(sys.argv) > 2 else 400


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

# NFA over keys (D, D', px, py, u, w); transitions with (x, y) increments; for each m we carry sets of residue pairs as Python sets
# of (a, a') -> use bitmask of m*m bits.
KEYS = {}
NT = {}
for D, Dp in LIVE:
    for px in (0, 1):
        for py in (0, 1):
            for u in (0, 1):
                for w in (0, 1):
                    k = (D, Dp, px, py, u, w)
                    for b in (0, 1):
                        out = []
                        for x in (0, 1):
                            if x and px:
                                continue
                            for y in (0, 1):
                                if y and py:
                                    continue
                                e = x + y - b
                                nD, nDp = D + Dp + e, D + e
                                if (nD, nDp) in LIVE:
                                    out.append(((nD, nDp, x, y, (x + u + w) & 1, (x + u) & 1), x, y))
                        NT[(k, b)] = out

word = [1 if i % 2 == 0 else 0 for i in range(Kmax)]     # 1010...
F = [1, 2]
while len(F) < Kmax + 2:
    F.append(F[-1] + F[-2])

for m in range(2, mmax + 1):
    MM = m * m
    FULL = (1 << MM) - 1

    def rot_row(x):
        return ((x << m) | (x >> (MM - m))) & FULL

    LOW = sum(((1 << (m - 1)) - 1) << (a * m) for a in range(m))

    def rot_col(x):
        return ((x & LOW) << 1) | ((x & (FULL ^ LOW)) >> (m - 1))

    state = {(0, 0, 0, 0, 0, 0): 1}
    uN = wN = 0
    inE0 = []
    missing = []
    for K in range(1, Kmax + 1):
        b = word[K - 1]
        new = {}
        for k, mask in state.items():
            for k2, x, y in NT[(k, b)]:
                mk = mask
                if x:
                    mk = rot_row(mk)
                if y:
                    mk = rot_col(mk)
                new[k2] = new.get(k2, 0) | mk
        state = new
        uN, wN = (b + uN + wN) & 1, (b + uN) & 1
        assert uN == (F[K] - 1) % 2
        if uN == 0:
            got = 0
            for k, mask in state.items():
                if k[0] == 0 and k[4] == 1:
                    got |= mask
            nm = MM - bin(got).count("1")
            missing.append((K, nm))
            if nm:
                inE0.append(K)
    print("m=%2d: F_K-1 in E_0(m) for K = %s ; largest K = %s ; z(F_K-1)=ceil(K/2)" % (m, inE0[-12:], inE0[-1] if inE0 else None),
          flush=True)
    print("      missing pairs (K:count) for K >= %d: %s" % (max(2, (inE0[-1] if inE0 else 0) - 20),
          " ".join("%d:%d" % (K, c) for K, c in missing if K >= (inE0[-1] if inE0 else 0) - 20 and K <= (inE0[-1] if inE0 else 0) + 4)),
          flush=True)
