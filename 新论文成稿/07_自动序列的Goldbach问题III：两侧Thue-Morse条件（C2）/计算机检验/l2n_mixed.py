# X1 task 21, item 2: MIXED-corner certificates (every corner eps has its own incoming borrow c_eps), k = 2, 3.
#   Start set = all 2^{2^k} borrow vectors with zero carries; reachable closure under Q_0, Q_1; exact block certificates.
import itertools, numpy as np, sys, time
from fractions import Fraction
from scipy import sparse
sys.path.insert(0, '.')
def build_mixed(k):
    EPS = list(itertools.product((0, 1), repeat=k)); E = list(itertools.product((0, 1), repeat=k + 1))
    def step(state, e, d):
        cs, bs = state; ncs = []; nbs = []; sgn = 1
        for idx, ep in enumerate(EPS):
            t = cs[idx] + e[0] + sum(ep[j] * e[j + 1] for j in range(k))
            y, c2 = t & 1, t >> 1
            b2 = 1 if (d - y - bs[idx]) < 0 else 0
            if b2: sgn = -sgn
            ncs.append(c2); nbs.append(b2)
        return (tuple(ncs), tuple(nbs)), sgn
    starts = [(tuple([0] * len(EPS)), bv) for bv in itertools.product((0, 1), repeat=len(EPS))]
    idx = {}; order = []; frontier = list(starts)
    for s in starts: idx[s] = len(order); order.append(s)
    trans = {}
    while frontier:
        nxt = []
        for s in frontier:
            for d in (0, 1):
                for e in E:
                    s2, sg = step(s, e, d); trans[(s, d, e)] = (s2, sg)
                    if s2 not in idx: idx[s2] = len(order); order.append(s2); nxt.append(s2)
        frontier = nxt
    n = len(order); Qs = {}
    for d in (0, 1):
        r, c, v = [], [], []
        for i, s in enumerate(order):
            for e in E:
                s2, sg = trans[(s, d, e)]; r.append(i); c.append(idx[s2]); v.append(sg)
        Qs[d] = sparse.csr_matrix((np.array(v, dtype=np.int64), (r, c)), shape=(n, n)); Qs[d].sum_duplicates()
    return n, Qs, [idx[s] for s in starts], 2 ** (k + 1)
def cert(model, L):
    n, Qs, st, den = model; worst = Fraction(0); wu = None
    for u in itertools.product((0, 1), repeat=L):
        if u[0] == u[1]: continue
        M = Qs[u[0]]
        for dg in u[1:]: M = M @ Qs[dg]
        r = Fraction(int(abs(M).sum(axis=1).max()), den ** L)
        if r > worst: worst, wu = r, u
    return worst, "".join(map(str, wu))
if __name__ == "__main__":
    t0 = time.time()
    for k, Ls in ((2, (3, 4)), (3, (4, 5))):
        model = build_mixed(k)
        print("k=%d mixed corners: start vectors %d, reachable states %d [%.0fs]" % (k, 2 ** (2 ** k), model[0], time.time() - t0)); sys.stdout.flush()
        for L in Ls:
            r, u = cert(model, L)
            print("   blocks (a,1-a,+%d digits): max ||Q_u||_inf = %s = %.6f (worst u=%s) [%.0fs]" % (L - 2, r, float(r), u, time.time() - t0))
            sys.stdout.flush()
