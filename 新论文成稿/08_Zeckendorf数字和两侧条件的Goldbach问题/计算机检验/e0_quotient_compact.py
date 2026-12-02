# e0_quotient_compact.py -- e0_quotient.py with compact storage (DFA states as bytes, successors in integer arrays), used for m = 7.
# The automaton, the quotient by the translations of (Z/m)^2, the cycle test and the enumeration are those of e0_quotient.py.
# Python standard library only, exact integer arithmetic.
# Run: python -I e0_quotient_compact.py m [max_states]
import sys
import time

m = int(sys.argv[1])
MAXSTATES = int(sys.argv[2]) if len(sys.argv) > 2 else 6000000
T0 = time.time()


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
assert LIVE == live_set(6) and len(LIVE) == 16
MM = m * m
FULL = (1 << MM) - 1
ROW = (1 << m) - 1
LOWC = [sum(((1 << v) - 1) << (a * m) for a in range(m)) for v in range(m + 1)]   # columns a' < v in every row


def rot_row(x, u):            # (a, a') -> (a + u, a')
    if u == 0:
        return x
    s = u * m
    return ((x << s) | (x >> (MM - s))) & FULL


def rot_col(x, v):            # (a, a') -> (a, a' + v)
    if v == 0:
        return x
    hi = (x & (FULL ^ LOWC[m - v])) >> (m - v)          # columns >= m - v wrap to 0..v-1
    lo = (x & LOWC[m - v]) << v
    return hi | lo


def tr(x, u, v):
    return rot_col(rot_row(x, u), v)


BN, BNP = {}, {}


def bn(x):
    r = BN.get(x)
    if r is None:
        r = BN[x] = rot_row(x, 1)
    return r


def bnp(x):
    r = BNP.get(x)
    if r is None:
        r = BNP[x] = rot_col(x, 1)
    return r


def pack(D, Dp, px, py, u, w):
    return (((((D + 4) * 8 + Dp + 3) * 2 + px) * 2 + py) * 4 + u * 2 + w)


def unpack(k):
    w = k & 1; k >>= 1
    u = k & 1; k >>= 1
    py = k & 1; k >>= 1
    px = k & 1; k >>= 1
    Dp = k % 8 - 3; k //= 8
    return k - 4, Dp, px, py, u, w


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
                                if (nD, nDp) in LIVE:
                                    out.append((pack(nD, nDp, x, y, (x + u + w) & 1, (x + u) & 1), x, y))
                        NT[(pack(D, Dp, px, py, u, w), b)] = out
ACC = {k for k in set(k for k, _ in NT) if unpack(k)[0] == 0 and unpack(k)[4] == 1}   # D = 0 and n odd


def canon(items):
    """items: sorted tuple of (key, mask). Return the lexicographically least translate (keys are fixed)."""
    cands = [(u, v) for u in range(m) for v in range(m)]
    for key, mask in items:
        best, nb = None, []
        for (u, v) in cands:
            t = tr(mask, u, v)
            if best is None or t < best:
                best, nb = t, [(u, v)]
            elif t == best:
                nb.append((u, v))
        cands = nb
        if len(cands) == 1:
            break
    u, v = cands[0]
    return tuple((k, tr(x, u, v)) for k, x in items)


def trans(st, b):
    tag, lastb, uN, wN, items = st
    if tag == 0 and b == 0:
        return None
    if b == 1 and lastb == 1:
        return None
    new = {}
    for el, mask in items:
        for el2, x, y in NT[(el, b)]:
            mk = mask
            if x:
                mk = bn(mk)
            if y:
                mk = bnp(mk)
            new[el2] = new.get(el2, 0) | mk
    return (1, b, (b + uN + wN) & 1, (b + uN) & 1, canon(tuple(sorted(new.items()))))


def is_bad(st):
    tag, lastb, uN, wN, items = st
    if tag != 1 or uN != 0:
        return False
    got = 0
    for el, mask in items:
        if el in ACC:
            got |= mask
    return got != FULL



# ---- compact storage (v2): a DFA state is stored as bytes; successors in two int arrays ----
import array
MB = (MM + 7) // 8


def enc(st):
    tag, lastb, uN, wN, items = st
    out = bytearray([tag | (lastb << 1) | (uN << 2) | (wN << 3)])
    for k, x in items:
        out += k.to_bytes(2, "little") + x.to_bytes(MB, "little")
    return bytes(out)


def dec(bs):
    h = bs[0]
    items = []
    step = 2 + MB
    for i in range(1, len(bs), step):
        items.append((int.from_bytes(bs[i:i + 2], "little"), int.from_bytes(bs[i + 2:i + step], "little")))
    return (h & 1, (h >> 1) & 1, (h >> 2) & 1, (h >> 3) & 1, tuple(items))


START = (0, 0, 0, 0, ((pack(0, 0, 0, 0, 0, 0), 1),))
ids = {enc(START): 0}
S = [enc(START)]
succ0 = array.array("i")
succ1 = array.array("i")
badarr = bytearray()
i = 0
while i < len(S):
    st = dec(S[i])
    badarr.append(1 if is_bad(st) else 0)
    for b, arr in ((0, succ0), (1, succ1)):
        t = trans(st, b)
        if t is None:
            arr.append(-1)
            continue
        key = enc(t)
        j = ids.get(key)
        if j is None:
            j = ids[key] = len(S)
            S.append(key)
        arr.append(j)
    i += 1
    if i % 200000 == 0:
        print("  ... processed %d, states %d, %.0fs" % (i, len(S), time.time() - T0), flush=True)
    if len(S) > MAXSTATES:
        print("state limit %d exceeded after %.0fs" % (MAXSTATES, time.time() - T0))
        sys.exit(1)
n = len(S)
del ids
del S
print("m=%d: quotient DFA states %d, bad %d (%.0fs)" % (m, n, sum(badarr), time.time() - T0), flush=True)
indeg = array.array("i", [0]) * n
for arr in (succ0, succ1):
    for w_ in arr:
        if w_ >= 0:
            indeg[w_] += 1
alive = bytearray([1]) * n
q = [v for v in range(n) if indeg[v] == 0]
while q:
    v = q.pop()
    alive[v] = 0
    for arr in (succ0, succ1):
        w_ = arr[v]
        if w_ >= 0:
            indeg[w_] -= 1
            if indeg[w_] == 0:
                q.append(w_)
cyc_bad = sum(1 for v in range(n) if alive[v] and badarr[v])
print("states reachable from a cycle: %d; bad among them: %d" % (sum(alive), cyc_bad))
if cyc_bad:
    print("RESULT m=%d: INFINITE" % m)
    sys.exit(0)
F = [1, 2]
while len(F) < 400:
    F.append(F[-1] + F[-2])
res = []
stack = [(0, ())]
while stack:
    v, wd = stack.pop()
    if badarr[v]:
        res.append(sum(d * F[len(wd) - 1 - j] for j, d in enumerate(wd)))
    for b, arr in ((0, succ0), (1, succ1)):
        c = arr[v]
        if c >= 0 and not alive[c]:
            stack.append((c, wd + (b,)))
res.sort()
fibm1 = {f - 1: k for k, f in enumerate(F)}
print("RESULT m=%d: FINITE, %d elements, largest %d%s (%.0fs)" % (m, len(res), res[-1],
      " = F_%d - 1" % fibm1[res[-1]] if res[-1] in fibm1 else "", time.time() - T0))
print("largest 10:", res[-10:])
print("F_K - 1 among them:", [("F_%d-1" % fibm1[x]) for x in res if x in fibm1])
print("elements:", res)
