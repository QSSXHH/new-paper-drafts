# triangle_proof.py -- the finite computations in the proof of the triangle theorem (support of (z(n), kappa) for N = F_K - 1,
# every K).
#  (U1) Upper bound z(n) >= 2*kappa - 1 (K even), >= 2*kappa (K odd), for every assignment with n odd, for ALL K at once:
#       shortest paths in the finite graph (carry-automaton state, number of digits read mod 2), edge weight 2b - x - 2y, whose sum
#       along a run is z(n) - 2*kappa. Bellman--Ford on the part reachable from the start and co-reachable to an accepting node; no
#       negative cycle => the minimum over runs of every length is attained by a simple path and computed exactly.
#  (U2) The exceptional point: for K = 5 (mod 6), Z - 3*kappa >= 3 for n odd (weight 4b - 3x - 3y, digits read mod 6).
#  (L)  The induction step of the lower bound: T(K) + E contains T(K+6), E = {(0,0),(1,0),(2,0),(3,0),(2,1)}, checked for K <= 1000
#       (it is also proved in the text); and the parities of the top-block options are even (all K mod 6).
# Needs family_support.py in the same folder (for the carry automaton).  Run: python -I triangle_proof.py
import itertools

exec(open("family_support.py", encoding="utf-8").read().split("LIVE = live_set(10)")[0])
LIVE = live_set(10)
KEYS = [(D, Dp, px, py, u, w) for (D, Dp) in LIVE for px in (0, 1) for py in (0, 1) for u in (0, 1) for w in (0, 1)]
START = (0, 0, 0, 0, 0, 0)


def trans(key, b):
    D, Dp, px, py, u, w = key
    for x in (0, 1):
        if x and px:
            continue
        for y in (0, 1):
            if y and py:
                continue
            e = x + y - b
            nD, nDp = D + Dp + e, D + e
            if (nD, nDp) in LIVE:
                yield (nD, nDp, x, y, (x + u + w) & 1, (x + u) & 1), x, y


def shortest(period, weight, accept):
    """nodes (key, phase mod period); next digit b = 1 if phase even (alternating word 1010...). Returns min weight to accepting nodes
    per phase, after checking for negative cycles in the relevant part."""
    nodes = [(k, ph) for k in KEYS for ph in range(period)]
    edges = {}
    for (k, ph) in nodes:
        b = 1 if ph % 2 == 0 else 0
        edges[(k, ph)] = [((k2, (ph + 1) % period), weight(b, x, y)) for (k2, x, y) in trans(k, b)]
    start = (START, 0)
    # reachable
    reach, st = {start}, [start]
    while st:
        v = st.pop()
        for (u2, _) in edges[v]:
            if u2 not in reach:
                reach.add(u2); st.append(u2)
    acc = {v for v in nodes if accept(v)}
    co = set(acc)
    changed = True
    while changed:
        changed = False
        for v in nodes:
            if v not in co and any(u2 in co for (u2, _) in edges[v]):
                co.add(v); changed = True
    rel = reach & co
    dist = {v: float("inf") for v in rel}
    dist[start] = 0
    for it in range(len(rel) + 1):
        upd = False
        for v in rel:
            if dist[v] == float("inf"):
                continue
            for (u2, wt) in edges[v]:
                if u2 in rel and dist[v] + wt < dist[u2]:
                    dist[u2] = dist[v] + wt
                    upd = True
        if not upd:
            break
    else:
        return None                     # negative cycle
    res = {}
    for v in rel:
        if v in acc:
            res[v[1]] = min(res.get(v[1], float("inf")), dist[v])
    return res, len(rel), it


# (U1)
r1 = shortest(2, lambda b, x, y: 2 * b - x - 2 * y, lambda v: v[0][0] == 0 and v[0][4] == 1)
print("(U1) weight 2b-x-2y (= z(n) - 2 kappa): negative cycle: %s; min over all K, by K mod 2: %s; nodes %d, rounds %d"
      % (r1 is None, r1[0] if r1 else None, r1[1] if r1 else 0, r1[2] if r1 else 0))
# without the parity condition, for comparison
r1b = shortest(2, lambda b, x, y: 2 * b - x - 2 * y, lambda v: v[0][0] == 0)
print("     (any parity of n): %s" % (r1b[0] if r1b else "negative cycle"))
# (U2)
r2 = shortest(6, lambda b, x, y: 4 * b - 3 * x - 3 * y, lambda v: v[0][0] == 0 and v[0][4] == 1)
print("(U2) weight 4b-3x-3y (= Z - 3 kappa): negative cycle: %s; min over all K, by K mod 6: %s"
      % (r2 is None, dict(sorted(r2[0].items())) if r2 else None))


# (L) induction step of the lower bound
def T(K):
    Z = (K + 1) // 2
    pts = set()
    for k in range(0, K):
        if k == 0:
            lo, hi = 1, Z - 1
        elif K % 2 == 0:
            lo, hi = 2 * k - 1, Z + 1 - k
        else:
            lo, hi = 2 * k, Z - k
        if K % 6 == 5 and k == (K + 1) // 6:
            continue
        pts |= {(z, k) for z in range(lo, hi + 1)}
    return pts


E = [(0, 0), (1, 0), (2, 0), (3, 0), (2, 1)]
bad = [K for K in range(2, 1001) if K % 3 != 1 and not T(K + 6) <= {(z + a, k + c) for (z, k) in T(K) for (a, c) in E}]
print("(L) T(K)+E contains T(K+6) for all K <= 1000 with K != 1 mod 3, except K in", bad)
par = []
for K in range(0, 6):
    top = [K + 5, K + 3, K + 1]
    wts = [0 if j % 3 == 1 else 1 for j in top]
    opts = set()
    for sub in itertools.product((0, 1), repeat=3):
        if sum(s * w_ for s, w_ in zip(sub, wts)) % 2 == 0:
            opts.add((sum(sub), 0))
    trip = ((0 if (K + 4) % 3 == 1 else 1) + (0 if (K + 1) % 3 == 1 else 1)) % 2
    par.append((K, sorted(opts), "triple parity even" if trip == 0 else "triple parity ODD"))
print("    top-block options with even parity, by K mod 6:", par)
