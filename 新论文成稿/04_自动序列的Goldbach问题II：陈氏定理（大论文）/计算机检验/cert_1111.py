import sys, time
sys.path.insert(0, '.')
from fc_tools import *
aut = pattern("1111")
for L in [int(a) for a in sys.argv[1:]]:
    t0 = time.time()
    gm, c = beta_cert(aut, L, rel_err=0.004, chunk=1 << 13)
    print("w=1111 L=%d grid %.5f certified %.5f -> c >= %.4f   [%.0fs]" % (L, gm / 2**L, c / 2**L, -np.log2(c / 2**L) / L, time.time() - t0))
    sys.stdout.flush()
