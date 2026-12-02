# X1 task 21: general-k non-stationary Konieczny walk on the reachable state set (sparse int64).
#   ||G_{w,c}||_{U^k}^{2^k} = (Q_{w_0} ... Q_{w_{rho-1}} 1)(start_c),  Q_d = (1/2^{k+1}) * integer matrix.
import itertools, numpy as np, sys, time
from fractions import Fraction
from scipy import sparse
sys.path.insert(0, '.')
def build(k):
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
    starts = [(tuple([0] * len(EPS)), tuple([c] * len(EPS))) for c in (0, 1)]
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
        Qs[d] = sparse.csr_matrix((np.array(v, dtype=np.int64), (r, c)), shape=(n, n))
        Qs[d].sum_duplicates()
    return n, Qs, [idx[s] for s in starts], 2 ** (k + 1)
def Ak(model, w, cin):
    n, Qs, st, den = model
    v = np.ones(n)
    for d in reversed(w): v = (Qs[d] @ v) / den
    return v[st[cin]]
def block_cert(model, L, need_after):
    """exact max_{u} ||Q_u||_inf over words u of length L with u[0]!=u[1] (a change followed by L-2 digits)"""
    n, Qs, st, den = model; worst = Fraction(0); wu = None
    for u in itertools.product((0, 1), repeat=L):
        if u[0] == u[1]: continue
        M = Qs[u[0]]
        for dgt in u[1:]: M = M @ Qs[dgt]
        r = Fraction(int(abs(M).sum(axis=1).max()), den ** L)
        if r > worst: worst, wu = r, u
    return worst, wu
if __name__ == "__main__":
    from l2n_fft import G, U3
    t0 = time.time()
    m3 = build(3); print("k=3: reachable states %d [%.0fs]" % (m3[0], time.time() - t0))
    rng = np.random.default_rng(21)
    print("check U^3 walk vs FFT (||G||_{U^3}^8):")
    for _ in range(4):
        w = list(rng.integers(0, 2, 8)); c = int(rng.integers(0, 2))
        print("   w=%s c=%d  walk %.10f  fft %.10f" % ("".join(map(str, w)), c, Ak(m3, w, c), U3(G(w, c).astype(float)) ** 8))
    for L in (3, 4, 5):
        r, u = block_cert(m3, L, L - 2)
        print("k=3 exact block certificate, blocks (a,1-a,+%d digits): max ||Q_u||_inf = %s = %.6f (worst u=%s)" % (L - 2, r, float(r), "".join(map(str, u))))
    print("k=3 pure runs: A3(0^rho,c), A3(1^rho,c), rho=8,16,24:",
          [(round(Ak(m3, [0] * r, 0), 5), round(Ak(m3, [0] * r, 1), 5), round(Ak(m3, [1] * r, 0), 5), round(Ak(m3, [1] * r, 1), 5)) for r in (8, 16, 24)])
    sys.stdout.flush()
    # k=2 for comparison, same code path
    m2 = build(2); print("k=2: reachable states %d" % m2[0])
    for L in (3, 4):
        r, u = block_cert(m2, L, L - 2)
        print("k=2 exact block certificate, blocks (a,1-a,+%d digits): max = %s = %.6f (worst u=%s)" % (L - 2, r, float(r), "".join(map(str, u))))
    sys.stdout.flush()
    # k=4: timeboxed
    t0 = time.time()
    try:
        m4 = build(4); print("k=4: reachable states %d [%.0fs]" % (m4[0], time.time() - t0)); sys.stdout.flush()
        for L in (4, 5):
            r, u = block_cert(m4, L, L - 2)
            print("k=4 exact block certificate, blocks (a,1-a,+%d digits): max = %s = %.6f (worst u=%s) [%.0fs]" % (L - 2, r, float(r), "".join(map(str, u)), time.time() - t0))
            sys.stdout.flush()
        print("k=4 pure runs A4(0^16,c):", round(Ak(m4, [0] * 16, 0), 5), round(Ak(m4, [0] * 16, 1), 5))
    except MemoryError as ex:
        print("k=4 failed:", ex)
