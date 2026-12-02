# V15 task 5: are the moduli q = 2^v negligible in (FL)?  F_v(h) = (1/2^v) sum_{a odd < 2^v} |ghat(a/2^v)| / 2^K.
# ghat by the carry automaton (cluster_check.py in ../DH). Standard library only.
import sys, random
sys.path.insert(0, "../DH")
from cluster_check import ghat
K = 20
rnd = random.Random(3)
for name, h in [("h=5", 5), ("h=2^9+3", 2**9 + 3), ("h random", rnd.randrange(2**(K-1))), ("h=0101..", int("01" * 9, 2))]:
    row = []
    for v in range(1, 11):
        s = sum(abs(ghat(h, K, a / 2**v)) for a in range(1, 2**v, 2))
        row.append("%.3f" % (s / 2**v / 2**K))
    print("%-10s v=1..10: %s   sum=%.3f" % (name, " ".join(row), sum(float(x) for x in row)))
