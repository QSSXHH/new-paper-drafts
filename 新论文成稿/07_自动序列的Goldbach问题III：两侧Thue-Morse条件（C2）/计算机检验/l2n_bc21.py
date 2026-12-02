# X1, task 28 / L2N v2.1: check of the corrected Lemma 1.1 (borrows versus carries).
# Exact integer arithmetic for the identities; numpy FFT (float64) only for the U^2 averages, compared with exact rationals by a margin.
#  G_{w,c}(x)   = (-1)^{# borrows of w - x - c over rho positions, final borrow counted}
#  ut_{H,c}(y)  = t_rho(y) * t(y + H + c)            (second factor NOT reduced mod 2^rho)
#  u_{H,c}(y)   = t_rho(y) * t_rho(y + H + c)        (both reduced; this is V8's window function)
import itertools, math
import numpy as np

def s2(n): return bin(n).count('1')
def t(n): return -1 if s2(n) & 1 else 1

def G(w, c, x):
    b, cnt = c, 0
    for i, wi in enumerate(w):
        xi = (x >> i) & 1
        nb = 1 if wi - xi - b < 0 else 0
        cnt += nb; b = nb
    return -1 if cnt & 1 else 1

def H_of(w): return sum(d << i for i, d in enumerate(w))
def ut(H, c, y, rho): return t(y % (1 << rho)) * t(y % (1 << rho) + H + c)
def u(H, c, y, rho): P = 1 << rho; return t(y % P) * t((y + H + c) % P)
def changes(w): return sum(1 for i in range(len(w) - 1) if w[i] != w[i + 1])

print('(a) G_{w,c}(x) = (-1)^{rho+s(w)+1-c} ut_{w,1-c}(-1-x), and the v2 form with u (exhaustive, rho<=9)')
for rho in range(1, 10):
    P = 1 << rho; bad_new = bad_old = tot = 0
    for w in itertools.product((0, 1), repeat=rho):
        H = H_of(w)
        for c in (0, 1):
            sg = -1 if (rho + s2(H) + 1 - c) & 1 else 1
            for x in range(P):
                y = P - 1 - x; g = G(w, c, x); tot += 1
                if g != sg * ut(H, 1 - c, y, rho): bad_new += 1
                if g != sg * u(H, 1 - c, y, rho): bad_old += 1
    print('  rho=%d cases=%d  corrected-form failures=%d  v2-form failures=%d' % (rho, tot, bad_new, bad_old))

print('(b) u_{H,c}(y) on Z/2^rho = (-1)^{w_{rho-1}} ut_{H mod 2^{rho-1},c}(y mod 2^{rho-1}) on Z/2^{rho-1} (exhaustive, 2<=rho<=10)')
for rho in range(2, 11):
    P = 1 << rho; Q = P >> 1; bad = 0
    for H in range(P):
        top = (H >> (rho - 1)) & 1; sg = -1 if top else 1
        for c in (0, 1):
            for y in range(P):
                if u(H, c, y, rho) != sg * ut(H % Q, c, y % Q, rho - 1): bad += 1
    print('  rho=%d failures=%d' % (rho, bad))

def mixedU2(fs):
    # E_{x,h1,h2} f00(x) f10(x+h1) f01(x+h2) f11(x+h1+h2) = sum_xi F11(xi) F00(xi) F10(-xi) F01(-xi), F(xi)=E_x f(x)e(-x xi/P)
    F = [np.fft.fft(np.array(f, dtype=float)) / len(f) for f in fs]
    neg = lambda A: np.roll(A[::-1], 1)
    return float(np.real(np.sum(F[3] * F[0] * neg(F[1]) * neg(F[2]))))

print('(c) mixed U^2 averages of the truncated u: bound (17/32)^ceil((A-2)/3) [v2.1] versus (17/32)^ceil((A-1)/3) [v2]')
for rho in range(3, 11):
    P = 1 << rho; worst_new = 0.0; viol_old = 0; viol_new = 0; ncase = 0
    for H in range(P):
        w = [(H >> i) & 1 for i in range(rho)]; A = changes(w)
        tabs = {c: [u(H, c, y, rho) for y in range(P)] for c in (0, 1)}
        cvs = itertools.product((0, 1), repeat=4) if rho <= 8 else [(0,) * 4, (1,) * 4]
        for cv in cvs:
            val = abs(mixedU2([tabs[c] for c in cv])); ncase += 1
            bn = (17 / 32) ** math.ceil(max(A - 2, 0) / 3); bo = (17 / 32) ** math.ceil(max(A - 1, 0) / 3)
            if val > bn + 1e-12: viol_new += 1
            if val > bo + 1e-12: viol_old += 1
            worst_new = max(worst_new, val / bn)
    print('  rho=%d cases=%d  v2.1-bound violations=%d (max ratio %.4f)  v2-bound violations=%d' % (rho, ncase, viol_new, worst_new, viol_old))

print('(d) the same averages for the untruncated ut: bound (17/32)^ceil((A-1)/3) (rho<=8, all 16 corner vectors)')
for rho in range(3, 9):
    P = 1 << rho; viol = 0; worst = 0.0
    for H in range(P):
        w = [(H >> i) & 1 for i in range(rho)]; A = changes(w)
        tabs = {c: [ut(H, c, y, rho) for y in range(P)] for c in (0, 1)}
        for cv in itertools.product((0, 1), repeat=4):
            val = abs(mixedU2([tabs[c] for c in cv])); b = (17 / 32) ** math.ceil(max(A - 1, 0) / 3)
            if val > b + 1e-12: viol += 1
            worst = max(worst, val / b)
    print('  rho=%d violations=%d (max ratio %.4f)' % (rho, viol, worst))
print('constants: C2(u)=(32/17)^(1/6)=%.4f  C3(u)=(256/101)^(3/32)=%.4f  C2=(32/17)^(1/12)=%.4f  C3=(256/101)^(1/16)=%.4f'
      % ((32 / 17) ** (1 / 6), (256 / 101) ** (3 / 32), (32 / 17) ** (1 / 12), (256 / 101) ** (1 / 16)))
