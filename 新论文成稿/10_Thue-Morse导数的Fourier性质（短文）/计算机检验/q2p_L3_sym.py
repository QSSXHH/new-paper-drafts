# X1 task3: symbolic entries of B_w for L=3 (a = e(-x)); print |entries|^2 as polynomials in cos(2 pi x).
import sympy as sp
a = sp.symbols('a')
def A(b, z):
    return sp.Matrix([[1+z, -1],[0, -z]]) if b == 0 else sp.Matrix([[1, 0],[z, -(1+z)]])
C = sp.symbols('C')
for w in [(0,1,0), (1,0,0), (0,1,1), (1,0,1)]:
    P = sp.eye(2)
    for l, b in enumerate(w):
        P = A(b, a**(2**l)) * P
    P = P.applyfunc(sp.expand)
    print("w =", "".join(map(str, w)))
    for i in range(2):
        for j in range(2):
            e = P[i, j]
            # |e|^2 = e(a) * e(1/a) for |a| = 1
            m2 = sp.expand(e * e.subs(a, 1/a))
            # rewrite a^k + a^-k = 2 T_k(C)
            poly = sp.Poly(sp.expand(m2 * a**20), a)
            coeffs = {mon[0]-20: c for mon, c in zip(poly.monoms(), poly.coeffs())}
            expr = coeffs.get(0, 0) + sum(coeffs.get(k, 0) * 2 * sp.chebyshevt(k, C) for k in range(1, 21) if coeffs.get(k, 0) != 0)
            print("  |B[%d][%d]|^2 = %s" % (i, j, sp.factor(sp.expand(expr))))
