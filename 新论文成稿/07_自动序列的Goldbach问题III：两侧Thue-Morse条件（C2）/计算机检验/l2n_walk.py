# X1 task 21: exact non-stationary Konieczny walk for the U^2 Gowers average of the borrow function G_{w,c} on Z/2^rho.
#  vertex state: carries c_eps in [0,|eps|] for eps in {00,10,01,11}, borrows b_eps in {0,1}.
#  Q_d (d = digit of N at this position): (Q f)(v) = (1/8) sum_{e in {0,1}^3} sign(v,e) f(delta(v,e)).
#  A(rho) = Q_{w_0} Q_{w_1} ... Q_{w_{rho-1}} 1, evaluated at the start vertex (carries 0, borrows = c_in).
import itertools, numpy as np, sys
sys.path.insert(0, '.')
from l2n_fft import G, U2
EPS = [(0, 0), (1, 0), (0, 1), (1, 1)]
def states():
    out = []
    for c10 in (0, 1):
        for c01 in (0, 1):
            for c11 in (0, 1, 2):
                for bs in itertools.product((0, 1), repeat=4):
                    out.append(((0, c10, c01, c11), bs))
    return out
ST = states(); IDX = {s: i for i, s in enumerate(ST)}
def Qmat(d):
    n = len(ST); Q = np.zeros((n, n))
    for i, (cs, bs) in enumerate(ST):
        for e in itertools.product((0, 1), repeat=3):
            ncs = []; nbs = []; sgn = 1
            for k, (e1, e2) in enumerate(EPS):
                t = cs[k] + e[0] + e1 * e[1] + e2 * e[2]
                y, c2 = t & 1, t >> 1
                b2 = 1 if (d - y - bs[k]) < 0 else 0
                if b2: sgn = -sgn
                ncs.append(c2); nbs.append(b2)
            Q[i, IDX[(tuple(ncs), tuple(nbs))]] += sgn / 8.0
    return Q
Q = {0: Qmat(0), 1: Qmat(1)}
def A(w, cin):
    v = np.ones(len(ST))
    for d in reversed(w): v = Q[d] @ v
    return v[IDX[((0, 0, 0, 0), (cin,) * 4)]]
if __name__ == "__main__":
    rng = np.random.default_rng(5)
    print("check walk vs FFT (A = ||G_{w,c}||_{U^2}^4):")
    for _ in range(5):
        w = list(rng.integers(0, 2, 9)); c = int(rng.integers(0, 2))
        print("   w=%s c=%d  walk %.10f  fft %.10f" % ("".join(map(str, w)), c, A(w, c), U2(G(w, c).astype(float)) ** 4))
    inf = lambda M: np.abs(M).sum(axis=1).max()
    print("\nsup-norm of pure runs: ||Q_0^n||, ||Q_1^n|| for n=1..12:",
          [round(inf(np.linalg.matrix_power(Q[0], n)), 4) for n in (1, 4, 12)], [round(inf(np.linalg.matrix_power(Q[1], n)), 4) for n in (1, 4, 12)])
    print("\nblock certificate: max over words u of length L containing a change (01 or 10) of ||Q_u||_inf")
    for L in range(2, 11):
        best = 0.0; arg = None
        for u in itertools.product((0, 1), repeat=L):
            if all(x == u[0] for x in u): continue
            M = np.eye(len(ST))
            for d in u: M = M @ Q[d]
            val = inf(M)
            if val > best: best, arg = val, u
        print("   L=%2d: max ||Q_u||_inf = %.6f  (worst u=%s)" % (L, best, "".join(map(str, arg))))
        sys.stdout.flush()
