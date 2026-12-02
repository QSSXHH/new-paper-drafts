# X1 task 21: exact integer certificate for the block contraction of the U^2 walk.
#  8*Q_d is an integer matrix (entries are signed path counts).  For every word u = (a, 1-a, b) (a change followed by one digit),
#  max row abs-sum of (8Q_{u0})(8Q_{u1})(8Q_{u2}) is computed exactly in int64 and divided by 8^3.
import itertools, numpy as np, sys
from fractions import Fraction
sys.path.insert(0, '.')
from l2n_walk import Q
Qi = {d: np.rint(8 * Q[d]).astype(np.int64) for d in (0, 1)}
assert all(np.allclose(Qi[d], 8 * Q[d]) for d in (0, 1))
worst = Fraction(0)
for a in (0, 1):
    for b in (0, 1):
        u = (a, 1 - a, b)
        M = Qi[u[0]] @ Qi[u[1]] @ Qi[u[2]]
        r = Fraction(int(np.abs(M).sum(axis=1).max()), 8 ** 3)
        print("u=%s: ||Q_u||_inf = %s = %.6f" % ("".join(map(str, u)), r, float(r)))
        worst = max(worst, r)
print("certified: every block (a, 1-a, b) contracts by at most %s = %.6f in sup norm" % (worst, float(worst)))
# also: pure runs are not contracting from the start vertex (exact): ||G_{0^rho,c}||_{U^2}^4 lower bound
from l2n_walk import A
print("A(0^rho, c) for rho=6..14:", [round(max(A([0] * r, 0), A([0] * r, 1)), 6) for r in range(6, 15, 2)])
print("A(1^rho, c) for rho=6..14:", [round(max(A([1] * r, 0), A([1] * r, 1)), 6) for r in range(6, 15, 2)])
