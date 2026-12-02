# X1 task8: periodic-orbit upper bounds for c_max (Prop. cmax (2)) for binary pattern sequences, K <= 10.
import sys
sys.path.insert(0, '.')
from fc_tools import *
for w in ["1", "11", "101", "111", "1001", "1111"]:
    val, (K, a, den) = periodic_rho(pattern(w), 10)
    print("w=%-5s max_{K<=10, a} rho(B_K(a/(2^K-1)))^(1/K)/2 = %.6f at K=%d theta=%d/%d  ->  c_max <= %.4f"
          % (w, val, K, a, den, -np.log2(val)))
    sys.stdout.flush()
