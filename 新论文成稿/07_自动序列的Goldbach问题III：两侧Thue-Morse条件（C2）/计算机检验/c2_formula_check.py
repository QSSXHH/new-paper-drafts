# X1 task 20: check m_N = (-1)^{j+1} C(o-1)/o (N = o 2^j, o odd) against the transfer-matrix sum, and the 3/5 bound proof steps
from fractions import Fraction
import sys
sys.path.insert(0, '.')
from c2_rank import S_exact
C = {-1: 0, 0: 1}
def Cv(n):
    if n in C: return C[n]
    C[n] = Cv(n // 2) + Cv(n // 2 - 1) if n % 2 == 0 else -2 * Cv((n - 1) // 2)
    return C[n]
bad = 0
for N in range(2, 1 << 16, 2):
    j = (N & -N).bit_length() - 1; o = N >> j
    m_tm = Fraction(S_exact(N), N // 2) * (-1) ** bin(N).count('1')
    m_formula = Fraction((-1) ** (j + 1) * Cv(o - 1), o)
    if m_tm != m_formula: bad += 1
print("formula mismatches for even N < 2^16:", bad)
# brute-force C(n) = sum t(a)t(n-a) check
t = lambda n: (-1) ** bin(n).count('1')
print("C(n) recursion vs brute force mismatches n<2000:", sum(1 for n in range(2000) if Cv(n) != sum(t(a) * t(n - a) for a in range(n + 1))))
print("max |C(n)|/(n+1) over even n in [2, 2^20):", max((Fraction(abs(Cv(n)), n + 1), n) for n in range(2, 1 << 20, 2)))
print("finite check |C(n)| <= 3/5 (n+1) for even 2<=n<=22:", all(5 * abs(Cv(n)) <= 3 * (n + 1) for n in range(2, 23, 2)))
print("|C(2^k)|, |C(2^k-2)| for k=2..12:", [(abs(Cv(2 ** k)), abs(Cv(2 ** k - 2))) for k in range(2, 13)])
print("zeros of C(n), even n < 2^16:", [n for n in range(2, 1 << 16, 2) if Cv(n) == 0][:20])
