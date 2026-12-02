# V17, task 4 (fixed k): numerical checks for the fk: module.  numpy only, < 1 GB.
# Run: python -I fk_checks.py > fk_checks.log
import math
import numpy as np

print("== 1. Lemma fk:lmm:l1: one digit change at height e, 2-adic character expansion ==")
# f(n) = (-1)^{digit e of n} on odd n mod 2^{e+1}; c_psi = 2^{-e} sum_{n odd} f(n) conj(psi(n)).
# Odd n mod 2^{e+1} are eps*5^k, eps=+-1, 0<=k<2^{e-1}; characters psi_{s,t}(eps 5^k) = eps^s e(t k / 2^{e-1}).
print(" e   l1=sum|c|   sum|c|^2   max|c|*2^{e/2}   l1/2^{e/2}   lower bound 2^{(e-3)/2}/((e+1)ln2)")
for e in range(3, 23):
    mod = 1 << (e + 1)
    half = 1 << (e - 1)
    k = np.arange(half, dtype=np.int64)
    # powers of 5 mod 2^{e+1}
    p5 = np.ones(half, dtype=np.int64)
    for i in range(1, half):
        p5[i] = (p5[i - 1] * 5) % mod
    l1 = 0.0; l2 = 0.0; mx = 0.0
    for s in (0, 1):
        vals = np.zeros(half, dtype=np.complex128)
        for eps in (1, -1):
            n = (eps * p5) % mod
            f = np.where(((n >> e) & 1) == 1, -1.0, 1.0)
            vals += f * (eps ** s)
        # c_{s,t} = 2^{-e} sum_k vals[k] e(-t k / half)  -> FFT
        c = np.fft.fft(vals) / (1 << e)
        a = np.abs(c)
        l1 += a.sum(); l2 += (a ** 2).sum(); mx = max(mx, a.max())
    lb = 2 ** ((e - 3) / 2) / ((e + 1) * math.log(2))
    print(f"{e:2d}  {l1:10.3f}  {l2:9.6f}   {mx * 2 ** (e / 2):10.4f}      {l1 / 2 ** (e / 2):8.4f}     {lb:10.3f}  {'OK' if l1 >= lb else 'FAIL'}")

print()
print("== 2. The window parameter kappa of caseB (tier P7) ==")
for th1 in (0.1485, 0.15, 0.16):
    eps0 = (1 / 6 - th1) / 10
    C0 = math.ceil(400 / eps0)
    jmax = 3 / eps0 + 1
    mmax = C0 * jmax - 1
    kappa = 1 / (10 * (mmax + 2))
    print(f"theta1={th1}: eps0={eps0:.5f}, C0={C0}, j<= {jmax:.0f}, m_max={mmax:.3e}, kappa={kappa:.3e}, 4/kappa={4/kappa:.3e}")

print()
print("== 3. Richert constants and the tier needed for a quiet block of length lambda*K ==")
def Lam(r): return r + 1 - math.log(4 / (1 + 3.0 ** (-r))) / math.log(3)
for lam in (0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.01):
    theta = lam / 2
    r = next(r for r in range(4, 10 ** 6) if Lam(r) > 1 / min(theta, 1 / 3 - 1e-9))
    print(f"lambda={lam}: F1 level {theta:.3f} -> P_{r}")

print()
print("== 4. What the linear sieve needs from the cross term ==")
# main term X V(z) f(s) ~ (N/4) * e^{-gamma}/log z * f(3) with z = D^{1/3}; trivial remainder ~ X * sum_{d<D} mu^2(d)/phi(d) ~ X log D.
for lnN, theta in ((1e3, 0.15), (1e6, 0.15), (1e9, 0.15)):
    logD = theta * lnN
    main = 0.25 * math.exp(-0.5772156649) / (logD / 3) * (2 / 3 * math.exp(0.5772156649) * math.log(2))
    triv = 0.25 * logD
    print(f"log N={lnN:.0e}, theta={theta}: (main term)/N={main:.3e}, (trivial remainder)/N={triv:.3e}, needed saving={main/triv:.3e} ~ (log N)^{math.log(main/triv)/math.log(lnN):.2f}")
