# X1 task4: exact cyclic U^3 norm of t_lambda on Z/2^lambda vs the bound E_c max|DFT(Delta_c t)|^2.
import numpy as np
def tm_table(w):
    N = 1 << w; t = np.ones(N)
    for b in range(w): t[((np.arange(N) >> b) & 1) == 1] *= -1
    return t
for lam in range(6, 14):
    N = 1 << lam; t = tm_table(lam); u = np.arange(N)
    U3_8 = 0.0; Emax2 = 0.0
    for c in range(N):
        F = np.fft.fft(t * t[(u + c) % N]) / N
        a = np.abs(F)**2
        U3_8 += (a**2).sum(); Emax2 += a.max()
    U3_8 /= N; Emax2 /= N
    print("lam=%2d  ||t||_U3^8 = %.5f (U3 = %.4f, = 2^{-%.4f lam})   E_c max|DFT|^2 = %.5f   bound rho2_9^floor(lam/9) = %.4f"
          % (lam, U3_8, U3_8**0.125, -np.log2(U3_8**0.125)/lam, Emax2, 0.10448**(lam//9)))
