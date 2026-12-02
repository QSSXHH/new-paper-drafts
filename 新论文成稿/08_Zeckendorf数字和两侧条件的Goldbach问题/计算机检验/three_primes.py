# three_primes.py -- numerical illustration of Remark 3.2 (not used in any proof): for m_1 = m_2 = m_3 = 3 and every multiset of residues
# (b_1, b_2, b_3) mod 3, the number of representations N = p_1 + p_2 + p_3 with z(p_i) = b_i (mod 3), for all odd N < 2^LB, by FFT
# (float64; the largest rounding error is printed); output: the largest odd N >= 7 without a representation.
# Run (numpy): python -I three_primes.py [LB]   (default LB = 21)
import itertools
import sys
import time

import numpy as np

t0 = time.time()
LB = int(sys.argv[1]) if len(sys.argv) > 1 else 21
B = 1 << LB
L = 1 << (LB + 2)
isp = np.ones(B, dtype=bool)
isp[:2] = False
for p in range(2, int(B ** 0.5) + 1):
    if isp[p]:
        isp[p * p::p] = False
F = [1, 2]
while F[-1] < B:
    F.append(F[-1] + F[-2])
zz = [0] * B
fi = 0
for n in range(1, B):
    while F[fi + 1] <= n:
        fi += 1
    zz[n] = 1 + zz[n - F[fi]]
z3 = np.array(zz, dtype=np.int64) % 3
T = {b: np.fft.rfft((isp & (z3 == b)).astype(np.float64), L) for b in range(3)}
odd = np.arange(7, B, 2)
maxerr = 0.0
worst = 0
for trip in itertools.combinations_with_replacement(range(3), 3):
    c = np.fft.irfft(T[trip[0]] * T[trip[1]] * T[trip[2]], L)[:B]
    r = np.rint(c)
    maxerr = max(maxerr, float(np.max(np.abs(c - r))))
    zeros = odd[r[odd] == 0]
    last = int(zeros.max()) if len(zeros) else 0
    worst = max(worst, last)
    print("(b1,b2,b3) = %s: odd N in [7, 2^%d) without representation: %d, largest %d" % (trip, LB, len(zeros), last))
print("largest odd N < 2^%d without a representation, over all 10 multisets: %d; max FFT rounding error %.2e; %.0f s"
      % (LB, worst, maxerr, time.time() - t0))
