# Local density for s_2 mod m on both sides.
#   For N = o*2^j (o odd), the residue of s2(n)+s2(N-n) over odd n < N is j + (residue over a'+b' = o-1 of s2(a')+s2(b')) + const
#   (low j digits all carry; the step "low digits" of the proof of the exact formula for m_N).  V(n)[r] = #{(a,b): a+b=n, s2(a)+s2(b) = r mod m}, recursion
#   V(2J) = V(J) + S^2 V(J-1),  V(2J+1) = 2 S V(J),  V(0)=e_0, V(-1)=0   (S = shift by +1 mod m).
#   D_o(r) = V(o-1)[r]/o.  Question: dichotomy  D_o(r) = 0  or  >= c(m)  ?
import sys
m = int(sys.argv[1]) if len(sys.argv) > 1 else 3
LIM = 1 << (int(sys.argv[2]) if len(sys.argv) > 2 else 20)
def sh(v, k): return [v[(r - k) % m] for r in range(m)]
V = [None] * (LIM + 1)
V[0] = [1] + [0] * (m - 1)
for n in range(1, LIM + 1):
    J, r = divmod(n, 2)
    if r == 0:
        a = V[J]; b = V[J - 1] if J >= 1 else [0] * m
        b2 = sh(b, 2); V[n] = [a[i] + b2[i] for i in range(m)]
    else:
        a = sh(V[J], 1); V[n] = [2 * x for x in a]
assert sum(V[10]) == 11
# scan even n = o-1
best = {}   # min positive ratio per dyadic block, and zero patterns
zeros_by_block = {}
glob_min = (1.0, None)
for n in range(0, LIM, 2):
    o = n + 1; v = V[n]
    pos = [x for x in v if x > 0]
    mn = min(pos) / o
    blk = o.bit_length()
    if mn < best.get(blk, (2.0, 0))[0]: best[blk] = (mn, o)
    nz = sum(1 for x in v if x == 0)
    if nz and o > 7: zeros_by_block.setdefault(blk, []).append((o, nz))
    if o > 64 and mn < glob_min[0]: glob_min = (mn, o)
print(f"# m={m}, odd o < {LIM}: min over residues with D_o(r)>0 of D_o(r), per bit-length of o; and o with some D_o(r)=0")
for blk in sorted(best):
    zs = zeros_by_block.get(blk, [])
    print(f"  bits={blk:2d}: min positive D = {best[blk][0]:.4f} at o={best[blk][1]} ({bin(best[blk][1])});  #o with a zero residue: {len(zs)}"
          + (f"  e.g. {[ (bin(o), z) for o, z in zs[:4]]}" if zs else ""))
print(f"  global min positive D over o>64: {glob_min[0]:.4f} at o={glob_min[1]} ({bin(glob_min[1])})")
