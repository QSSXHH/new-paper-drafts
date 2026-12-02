# X1 task 26, side evidence: k = 4 (and 5): exact row sums  sum_t |Q_u(s,t)|  for sampled reachable states s and all change
# blocks u of length L (change at offset 0, then L-2 digits); exact integers (propagation of a signed sparse vector).
import itertools, random, sys, time
from fractions import Fraction
sys.path.insert(0, '.')
from l2n_pairs import step
def row_sum(k, s, u):
    E = list(itertools.product((0, 1), repeat=k + 1)); vec = {s: 1}
    for d in u:
        nv = {}
        for st, c in vec.items():
            for e in E:
                s2, g = step(k, st, e, d); nv[s2] = nv.get(s2, 0) + g * c
        vec = {a: b for a, b in nv.items() if b != 0}
    return Fraction(sum(abs(c) for c in vec.values()), (2 ** (k + 1)) ** len(u))
random.seed(264)
for k, L, nst in ((4, 3, 8), (4, 4, 6), (5, 3, 3)):
    EPS = list(itertools.product((0, 1), repeat=k)); E = list(itertools.product((0, 1), repeat=k + 1))
    t0 = time.time(); worst = Fraction(0); wu = None
    for _ in range(nst):
        s = (tuple([0] * len(EPS)), tuple(random.randint(0, 1) for _ in EPS))
        for _ in range(random.randint(0, 6)):
            s, _g = step(k, s, random.choice(E), random.randint(0, 1))
        for u in itertools.product((0, 1), repeat=L):
            if u[0] == u[1]: continue
            r = row_sum(k, s, u)
            if r > worst: worst, wu = r, u
    print("k=%d, change blocks of length %d, %d sampled reachable states: max row sum = %.6f (u=%s) [%.0fs]"
          % (k, L, nst, float(worst), "".join(map(str, wu)), time.time() - t0)); sys.stdout.flush()
