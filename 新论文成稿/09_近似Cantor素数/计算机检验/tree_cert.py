# V10_review / p1u_v2_check: independent RIGOROUS certificate for Proposition 11 of p1u_v2 (does not use X1's delta_tree.py).
#
# Adversarial tree operator on N = 3^n arcs I_k = [k/N,(k+1)/N):
#   (T v)_k = max_j sum_{i != j} W_i(k) v_{c(k,i)} = (sum_i t_i) - min_i t_i,  t_i = W_i(k) v_{c(k,i)},  c(k,i) = floor((k+iN)/3),
#   W_i(k) >= sup of w(phi) = 4cos^2(pi phi) = 2+2cos(2 pi phi) over the closed preimage arc [(k+iN)/(3N), (k+iN+1)/(3N)].
#   Since w has critical points only at 0 (max) and 1/2 (min), and 0 can only be an endpoint, sup = max of the two endpoint values.
# Rigour:
#   * endpoint values w(m/(3N)) enclosed with mpmath interval arithmetic (iv), upper ends converted UP to integers on the grid 2^-50;
#   * v found by float power iteration, then rounded to positive integers V;
#   * (T V)_k computed EXACTLY in Python integers; rho_cert = max_k (T V)_k / (2^50 V_k) rounded up; C_cert = max V / min V rounded up.
#   Then F(K) <= C_cert * rho_cert^{K-1}, and delta_1 = (1/4) log_3(8/rho_cert)  (Collatz-Wielandt, monotone 1-homogeneous operator).
import sys, math, time
from fractions import Fraction
import numpy as np
from mpmath import iv, mp

n = int(sys.argv[1]) if len(sys.argv) > 1 else 11
N = 3**n
M = 3*N                                   # endpoints m/(3N), m = 0..3N
SCALE = 1 << 50
iv.dps = 25
t0 = time.time()
# rigorous upper bounds U[m] >= w(m/M) * 2^50, using symmetry w(phi) = w(1-phi)
U = [0]*(M + 1)
twopi = 2*iv.pi
for m in range(0, M//2 + 2):
    c = iv.cos(twopi * iv.mpf(m) / iv.mpf(M))
    w_enc = 2 + 2*c                       # rigorous enclosure of w(m/M)
    up = mp.mpf(w_enc.b)                  # its upper end (zero-width interval -> mpf)
    val = int(mp.ceil(up * SCALE)) + 1    # round up to the 2^-50 grid, plus one unit of slack
    U[m] = val
    U[M - m] = val
t1 = time.time()
print("n=%d N=%d: %d endpoint enclosures in %.1fs" % (n, N, M + 1, t1 - t0)); sys.stdout.flush()

k = np.arange(N, dtype=np.int64)
Wi = []; Ci = []
Uarr = np.array(U, dtype=object)
for i in range(3):
    a = k + i*N                            # left endpoint index (in units of 1/M), right endpoint a+1
    left = Uarr[a]; right = Uarr[a + 1]
    Wint = np.where(np.array([l >= r for l, r in zip(left, right)]), left, right)   # integer upper bounds (x 2^50)
    Wi.append(Wint)
    Ci.append((a // 3).astype(np.int64))
Wf = [np.array([float(x) for x in W]) / SCALE for W in Wi]

# float power iteration for the Perron-like vector of the max-plus-sum operator
v = np.ones(N)
for it in range(400):
    t = np.stack([Wf[i] * v[Ci[i]] for i in range(3)])
    Tv = t.sum(axis=0) - t.min(axis=0)
    rho_f = (Tv / v).max()
    v = Tv / Tv.max()
rho_lo = (Tv / v).min()
print("float power iteration: rho in [%.8f, %.8f]" % (rho_lo, rho_f)); sys.stdout.flush()

# exact integer verification of  T V <= rho V
V = [int(math.ceil(x * SCALE)) for x in v]           # positive integers
Vmin, Vmax = min(V), max(V)
worst = Fraction(0)
TV = []
for kk in range(N):
    ts = [int(Wi[i][kk]) * V[int(Ci[i][kk])] for i in range(3)]
    tv = sum(ts) - min(ts)                        # exact (T V)_kk, scaled by 2^50
    q = Fraction(tv, SCALE * V[kk])
    if q > worst: worst = q
rho_cert = worst
C_cert = Fraction(Vmax, Vmin)
print("RIGOROUS: T V <= rho V with rho = %.8f (exact rational upper bound), C = max V/min V = %.6f" % (float(rho_cert), float(C_cert)))
Lam = float(rho_cert); Cc = float(C_cert)
delta1 = 0.25 * math.log(8/Lam) / math.log(3)
print("  => F(K) <= C * Lambda^(K-1) with Lambda = %.6f, C = %.4f ; delta_1 = (1/4) log_3(8/Lambda) = %.5f" % (Lam, Cc, delta1))
print("  stated in the draft: Lambda = 5.289 (rho <= 5.28820), C = 1.33 (max v/min v <= 1.329), delta_1 = 0.0941")
print("total time %.1fs" % (time.time() - t0))
