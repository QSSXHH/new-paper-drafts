# m8_recheck.py -- independent check of the list E_0(8) of Proposition 1.4 (e0_quotient_m8.log) with the exact support of
# (z(n), z(N-n)) over odd n (support_dp.py, a different program from the automaton): the 40 largest elements are in E_0(8), and
# 400 random even N < F_60 (seed 8) are in E_0(8) exactly when they are in the list. Also prints the largest element outside the
# family F_K - 1.  Run: python -I m8_recheck.py   (needs support_dp.py in this folder)
import ast
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from support_dp import F, support, pairs, obstructed, word_of  # noqa: E402

m = 8
E = ast.literal_eval([l for l in open("e0_quotient_m8.log") if l.startswith("elements:")][0].split(":", 1)[1].strip())
Es = set(E)
print("|E_0(8)| = %d, largest %d, equal to F_53 - 1: %s" % (len(E), max(E), max(E) == F[53] - 1))
fam = {F[K] - 1 for K in range(2, 120)}
nonfam = max(N for N in E if N not in fam)
print("largest element not of the form F_K - 1: %d = %s (%d digits)" % (nonfam, "".join(map(str, word_of(nonfam))), len(word_of(nonfam))))
bad = sum(1 for N in sorted(E)[-40:] if not obstructed(pairs(*support(word_of(N))), m))
rng = random.Random(8)
dis = 0
for _ in range(400):
    N = 2 * rng.randrange(1, F[60] // 2)
    if obstructed(pairs(*support(word_of(N))), m) != (N in Es):
        dis += 1
print("40 largest elements not confirmed: %d; random even N < F_60 disagreeing with the list: %d" % (bad, dis))
