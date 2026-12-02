# e0_automaton_alt.py -- second, separately written implementation of the automaton decision procedure for the finiteness of
# the two-sided Zeckendorf local obstruction set E_0(m) (even N such that some (a, a') mod m is not attained by (z(n), z(N-n)),
# n odd). It shares no code with e0_automaton.py. Differences in the bookkeeping:
#  * the carry set is not taken from the eigen-coordinate lemma but computed as reach/co-reach inside boxes |D|,|D'| <= 6, 10, 14,
#    and it is checked that the three sets coincide;
#  * parities: c_j = parity of #{i : x_i = 1, (length - i) = j mod 3}; F_j is even iff j = 1 mod 3, so value mod 2 = c_0 + c_2.
#    Appending a digit x maps (c_0, c_1, c_2) -> (x + c_2, c_0, c_1). Only the two linear forms u = c_0 + c_2, w = c_0 + c_1 are
#    needed (they are closed under this map: u -> x + u + w, w -> x + u), so the state keeps (u, w);
#  * NFA elements are packed into integers; the DFA state is a sorted tuple of packed (element, residue-pair mask) integers;
#  * the set of words leading to a bad state is decided by peeling states of in-degree 0 (Kahn), not by Tarjan's SCC;
#    the finite list is enumerated by depth-first search through the peeled (acyclic) part.
# Python standard library only, exact integer arithmetic. Run: python -I e0_automaton_alt.py m
import sys
import time

m = int(sys.argv[1])
MAXSTATES = int(sys.argv[2]) if len(sys.argv) > 2 else 3000000
T0 = time.time()


def live_set(box):
    step = lambda s, e: (s[0] + s[1] + e, s[0] + e)
    allp = [(a, b) for a in range(-box, box + 1) for b in range(-box, box + 1)]
    inbox = lambda s: abs(s[0]) <= box and abs(s[1]) <= box
    reach = {(0, 0)}
    stack = [(0, 0)]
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


L6, L10, L14 = live_set(6), live_set(10), live_set(14)
assert L6 == L10 == L14, "carry set not stable"
LIVE = L10
print("live carry pairs (box 6/10/14 agree): %d, max|D| = %d, max|D'| = %d" % (
    len(LIVE), max(abs(a) for a, b in LIVE), max(abs(b) for a, b in LIVE)), flush=True)

MM = m * m
FULL = (1 << MM) - 1
ROW = (1 << m) - 1


def bump_n(mask):          # a -> a + 1 (rows)
    out = 0
    for a in range(m):
        out |= ((mask >> (a * m)) & ROW) << (((a + 1) % m) * m)
    return out


def bump_np(mask):         # a' -> a' + 1 (inside each row, cyclic)
    out = 0
    for a in range(m):
        row = (mask >> (a * m)) & ROW
        out |= (((row << 1) | (row >> (m - 1))) & ROW) << (a * m)
    return out


BN, BNP = {}, {}


def bn(x):
    r = BN.get(x)
    if r is None:
        r = BN[x] = bump_n(x)
    return r


def bnp(x):
    r = BNP.get(x)
    if r is None:
        r = BNP[x] = bump_np(x)
    return r


# element = (D, D', px, py, u, w) packed: ((((D+4)*8 + D'+3)*2 + px)*2 + py)*4 + u*2 + w ; item = element << MM | mask
def pack(D, Dp, px, py, u, w):
    return (((((D + 4) * 8 + Dp + 3) * 2 + px) * 2 + py) * 4 + u * 2 + w)


def unpack(k):
    w = k & 1; k >>= 1
    u = k & 1; k >>= 1
    py = k & 1; k >>= 1
    px = k & 1; k >>= 1
    Dp = k % 8 - 3; k //= 8
    D = k - 4
    return D, Dp, px, py, u, w


assert all(abs(D) <= 4 and abs(Dp) <= 3 for D, Dp in LIVE)   # packing range
for t in [(D, Dp, px, py, u, w) for D, Dp in LIVE for px in (0, 1) for py in (0, 1) for u in (0, 1) for w in (0, 1)]:
    assert unpack(pack(*t)) == t

# precomputed NFA transitions: for element e and N digit b -> list of (element', x, y)
NT = {}
for D, Dp in LIVE:
    for px in (0, 1):
        for py in (0, 1):
            for u in (0, 1):
                for w in (0, 1):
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
                                if (nD, nDp) not in LIVE:
                                    continue
                                out.append((pack(nD, nDp, x, y, (x + u + w) & 1, (x + u) & 1), x, y))
                        NT[(pack(D, Dp, px, py, u, w), b)] = out

# DFA state: (tag, last N digit, (uN, wN), items)
START = ("S", 0, (0, 0), ((pack(0, 0, 0, 0, 0, 0) << MM) | 1,))


def trans(st, b):
    tag, lastb, (uN, wN), items = st
    if tag == "S" and b == 0:
        return None
    if b == 1 and lastb == 1:
        return None
    new = {}
    for it in items:
        el, mask = it >> MM, it & FULL
        for el2, x, y in NT[(el, b)]:
            mk = mask
            if x:
                mk = bn(mk)
            if y:
                mk = bnp(mk)
            new[el2] = new.get(el2, 0) | mk
    return ("R", b, ((b + uN + wN) & 1, (b + uN) & 1), tuple(sorted((k << MM) | v for k, v in new.items())))


def is_bad(st):
    tag, lastb, (uN, wN), items = st
    if tag != "R" or uN != 0:          # u = value mod 2; bad only for even N
        return False
    got = 0
    for it in items:
        D, Dp, px, py, u, w = unpack(it >> MM)
        if D == 0 and u == 1:          # n + n' = N and n odd
            got |= it & FULL
    return got != FULL


ids = {START: 0}
S = [START]
edges = []
i = 0
while i < len(S):
    st = S[i]
    out = []
    for b in (0, 1):
        t = trans(st, b)
        if t is None:
            continue
        j = ids.get(t)
        if j is None:
            j = ids[t] = len(S)
            S.append(t)
        out.append((j, b))
    edges.append(out)
    i += 1
    if len(S) > MAXSTATES:
        print("state limit exceeded")
        sys.exit(1)
n = len(S)
bad = [is_bad(s) for s in S]
print("m=%d: DFA states %d, bad states %d (%.0fs)" % (m, n, sum(bad), time.time() - T0), flush=True)

# Kahn peeling: remove states of in-degree 0 repeatedly; what remains = states reachable from a cycle
indeg = [0] * n
for v in range(n):
    for w_, _ in edges[v]:
        indeg[w_] += 1
alive = [True] * n
q = [v for v in range(n) if indeg[v] == 0]
while q:
    v = q.pop()
    alive[v] = False
    for w_, _ in edges[v]:
        indeg[w_] -= 1
        if indeg[w_] == 0:
            q.append(w_)
cyc_bad = sum(1 for v in range(n) if alive[v] and bad[v])
print("states reachable from a cycle: %d; bad among them: %d" % (sum(alive), cyc_bad))
if cyc_bad:
    print("RESULT m=%d: INFINITE" % m)
    sys.exit(0)
F = [1, 2]
while len(F) < 200:
    F.append(F[-1] + F[-2])
res = []
stack = [(0, [])]
while stack:
    v, wd = stack.pop()
    if bad[v]:
        res.append(sum(d * F[len(wd) - 1 - j] for j, d in enumerate(wd)))
    for c, b in edges[v]:
        if not alive[c]:
            stack.append((c, wd + [b]))
res.sort()
print("RESULT m=%d: FINITE, %d elements, largest %d (%.0fs)" % (m, len(res), res[-1], time.time() - T0))
print("elements:", res)
