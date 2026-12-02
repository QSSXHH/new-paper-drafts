# X1 task8: test Theorem A on examples: certified beta_L/q^L and the periodic-orbit spectral criterion.
import sys
sys.path.insert(0, '.')
from fc_tools import *
cases = [("TM (w=1)", pattern("1")), ("RS (w=11)", pattern("11")), ("w=101", pattern("101")),
         ("w=1111", pattern("1111")), ("period-doubling", period_doubling()),
         ("Gelfond q=3 alpha=1/2 [(q-1)alpha in Z]", gelfond(3, 0.5)),
         ("Gelfond q=3 alpha=1/3", gelfond(3, 1/3)), ("Gelfond q=10 alpha=1/3 [(q-1)alpha in Z]", gelfond(10, 1/3)),
         ("Gelfond q=10 alpha=1/2", gelfond(10, 0.5)), ("pattern w=11 in base 3", pattern("11", q=3))]
for name, aut in cases:
    S, q, _ = aut
    Ls = [4, 6] if q == 2 else ([2, 3] if q == 3 else [1, 2])
    cert = []
    for L in Ls:
        gm, c = beta_cert(aut, L)
        cert.append("L=%d %.4f" % (L, c / q**L))
    Kmax = 8 if q == 2 else (5 if q == 3 else 3)
    val, where = periodic_rho(aut, Kmax)
    print("%-42s q=%2d S=%d | certified beta_L/q^L: %s | max periodic rho^(1/K)/q (K<=%d) = %.6f at %s"
          % (name, q, S, ", ".join(cert), Kmax, val, where))
    sys.stdout.flush()
