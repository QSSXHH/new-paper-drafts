# e0_automaton.py -- exact determination of the two-sided Zeckendorf local obstruction set E_0(2) among even N (task 22, phase 2).
#
# For even N, a residue pair (a, a') is attained iff some odd n, 1 <= n < N, has z(n) = a and z(N-n) = a' (mod m). We read the Zeckendorf
# word b of N from the MOST significant digit (first digit 1) and guess digits x of n and y of n' = N - n of the same length (leading zeros
# allowed; no two adjacent 1s in any word). For a word w of length l put val(w) = sum w_i F_{l-1-i} and val'(w) = sum w_i F_{l-2-i}
# (F_0 = 1, F_1 = 2, F_{-1} = 1). Appending a digit d gives val(wd) = val(w) + val'(w) + d and val'(wd) = val(w) + d. Hence the pair
# (D, D') = (val x + val y - val b, val' x + val' y - val' b) moves by (D, D') -> (D + D' + e, D + e), e = x + y - b in {-1, 0, 1, 2},
# and n + n' = N iff D = 0 at the end. The matrix [[1, 1], [1, 0]] has eigenvalues phi and -1/phi; in eigen-coordinates every run from
# (0, 0) that ends with D = 0 stays in |D| <= 4, |D'| <= 3 (bounds printed below), so the live part of the box |D|, |D'| <= 5 is exact.
# Parities: (val mod 2, val' mod 2) follow the same recursion mod 2. The subset construction gives a DFA whose states carry, for every
# NFA key, the set of residue pairs (z(n), z(n')) mod m (an m^2-bit mask). E_0 among even N is the set of words ending in a "bad" state;
# it is finite iff no bad state is reachable from a cycle, and then all its elements are listed. Run: python -I e0_automaton.py m
import sys
import math

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
m = int(sys.argv[1])
B = 5
phi = (1 + math.sqrt(5)) / 2
psi = -1 / phi
a_c, b_c = (1 - psi) / math.sqrt(5), 1 - (1 - psi) / math.sqrt(5)   # (1, 1) = a_c (phi, 1) + b_c (psi, 1)
rmax = 2 * abs(b_c) / (1 - abs(psi))
tmax = 2 * a_c / (phi - 1)
Dmax, Dpmax = tmax * phi + rmax * abs(psi), tmax + rmax
print("eigen-coordinate bounds: |t| <= %.3f, |r| <= %.3f, hence |D| <= %.3f, |D'| <= %.3f (box B = %d)" % (tmax, rmax, Dmax, Dpmax, B))
assert Dmax < B and Dpmax < B

FULL = (1 << (m * m)) - 1
LASTCOL = sum(1 << (a * m + m - 1) for a in range(m))


def shift(mask, x, y):
    if x:
        mask = ((mask << m) & FULL) | (mask >> (m * (m - 1)))
    if y:
        mask = ((mask & ~LASTCOL & FULL) << 1) | ((mask & LASTCOL) >> (m - 1))
    return mask


step = lambda D, Dp, e: (D + Dp + e, D + e)
box = [(D, Dp) for D in range(-B, B + 1) for Dp in range(-B, B + 1)]
reach = {(0, 0)}
fr = [(0, 0)]
while fr:
    s = fr.pop()
    for e in (-1, 0, 1, 2):
        t = step(*s, e)
        if abs(t[0]) <= B and abs(t[1]) <= B and t not in reach:
            reach.add(t)
            fr.append(t)
co = {s for s in box if s[0] == 0}                 # can stop here: D = 0
changed = True
while changed:
    changed = False
    for s in box:
        if s not in co and any(step(*s, e) in co for e in (-1, 0, 1, 2)):
            co.add(s)
            changed = True
LIVE = reach & co
assert all(abs(D) <= 4 and abs(Dp) <= 3 for D, Dp in LIVE)
print("live states (%d): %s" % (len(LIVE), sorted(LIVE)))

# NFA key: (D, D', previous x digit, previous y digit, val x mod 2, val' x mod 2)
START = ("begin", 0, (0, 0), (((0, 0, 0, 0, 0, 0), 1),))   # (tag, previous N digit, (val N, val' N) mod 2, elements)


def delta(state, b):
    tag, pb, (vN, vNp), elems = state
    if tag == "begin" and b == 0:
        return None
    if b and pb:
        return None
    out = {}
    for (D, Dp, px, py, vx, vxp), mask in elems:
        for x in (0, 1):
            if x and px:
                continue
            for y in (0, 1):
                if y and py:
                    continue
                t = step(D, Dp, x + y - b)
                if t not in LIVE:
                    continue
                key = (t[0], t[1], x, y, (vx + vxp + x) & 1, (vx + x) & 1)
                out[key] = out.get(key, 0) | shift(mask, x, y)
    return ("run", b, ((vN + vNp + b) & 1, (vN + b) & 1), tuple(sorted(out.items())))


def acc(state):
    a = 0
    for (D, Dp, px, py, vx, vxp), mask in state[3]:
        if D == 0 and vx == 1:
            a |= mask
    return a


def bad(state):
    return state[0] == "run" and state[2][0] == 0 and acc(state) != FULL


index = {START: 0}
states = [START]
succ = []
i = 0
while i < len(states):
    s = states[i]
    out = []
    for b in (0, 1):
        t = delta(s, b)
        if t is None:
            continue
        if t not in index:
            index[t] = len(states)
            states.append(t)
        out.append((index[t], b))
    succ.append(out)
    i += 1
    if len(states) > 3000000:
        print("too many DFA states; stopping")
        sys.exit(1)
n = len(states)
print("m=%d: DFA states %d, edges %d, bad states %d" % (m, n, sum(map(len, succ)), sum(1 for s in states if bad(s))))

# states on cycles (iterative Tarjan), then everything reachable from them
idx, low, onst, comp = [-1] * n, [0] * n, [False] * n, [-1] * n
stack, counter, ncomp = [], 0, 0
for root in range(n):
    if idx[root] != -1:
        continue
    work = [(root, 0)]
    while work:
        v, pi = work[-1]
        if pi == 0 and idx[v] == -1:
            idx[v] = low[v] = counter
            counter += 1
            stack.append(v)
            onst[v] = True
        if pi < len(succ[v]):
            work[-1] = (v, pi + 1)
            w = succ[v][pi][0]
            if idx[w] == -1:
                work.append((w, 0))
            elif onst[w]:
                low[v] = min(low[v], idx[w])
        else:
            work.pop()
            if work:
                low[work[-1][0]] = min(low[work[-1][0]], low[v])
            if low[v] == idx[v]:
                while True:
                    w = stack.pop()
                    onst[w] = False
                    comp[w] = ncomp
                    if w == v:
                        break
                ncomp += 1
size = [0] * ncomp
for v in range(n):
    size[comp[v]] += 1
cyclic = [size[comp[v]] > 1 or any(c == v for c, _ in succ[v]) for v in range(n)]
fromcyc = cyclic[:]
fr = [v for v in range(n) if cyclic[v]]
while fr:
    v = fr.pop()
    for c, _ in succ[v]:
        if not fromcyc[c]:
            fromcyc[c] = True
            fr.append(c)
inf_bad = [v for v in range(n) if bad(states[v]) and fromcyc[v]]
print("bad states reachable from a cycle: %d" % len(inf_bad))
if inf_bad:
    print("RESULT m=%d: E_0(2) among even N is INFINITE" % m)
    sys.exit(0)
F = [1, 2]
while len(F) < 300:
    F.append(F[-1] + F[-2])
found = []
dfs = [(0, ())]
while dfs:
    v, word = dfs.pop()
    if bad(states[v]):
        L = len(word)
        found.append(sum(d * F[L - 1 - i] for i, d in enumerate(word)))
    for c, b in succ[v]:
        if not fromcyc[c]:
            dfs.append((c, word + (b,)))
found.sort()
print("RESULT m=%d: E_0(2) among even N is FINITE, %d elements, largest %s" % (m, len(found), found[-1] if found else None))
print("elements:", found)
