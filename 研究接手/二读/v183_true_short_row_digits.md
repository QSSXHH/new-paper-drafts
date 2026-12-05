# 第 13 篇共同短行上真实数字的第一条谱估计

2026-12-05 GMT。原共同模 \(r\) 行上，活动底短腿比值可以联合 \(r,a\) 扫到 \(X^{.658}\) 量级。这使真实四相的局部频谱覆盖合成周期 \(X^{.342}\) 以内的完整低词，活动字可越过单短腿长 \(X^{.33}\)。另可保任意位置的短窗，或保一个真实长上端词并直接逐进位分段。对后者，加回原 \(d\mid e'\) 的有符号中心也有严格子档。原完整中段的大片缺位仍在。

[原 Farey 约分重组](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/跨底宽共振的约分重组.md) · [v182 真公共模与范数反例](./v182_narrow_band_correlation.md) · [v178 两线循环证明](./v178_mixed_base_joint_differencing.md) · [v180 内因子平均](./v180_mixed_base_resonance.md)

## 1. 真实单位使比值的模可以超过单腿

保固定偶 \(N\)，\(a,a'=a+rs\asymp A=X^{.33}\)，\(r\asymp R_r=X^{.328}\)，\(s\) 扫 \(O(U)\) 长区间，\(U=A/R_r=X^{.002}\)。原 \(e,e'\asymp X^{.162}\)，两条剩余类模为 \(re,re'\)。共同单位条件蕴含 \((a,r)=1\)，且 \(a,a',r,e,e'\) 与固定底 \(q,\widetilde q\) 适用原单位约束。所有平均对原非负包络归一，按实际因子支撑保留原子集。

**联合比值引理。** 对模 \(M\) 固定一个单位比值 \(\tau=r/a\bmod M\)，原盒内含此比值的真 \((r,a)\) 至多 \(O(1+A R_r/M)\) 对。若有一对真点 \((r_0,a_0)\)，其余点满足 \(a_0 r-r_0a\in M\mathbb Z\)，范围仅 \(O(A R_r)\)。同一行列式上的解相差 \((r_0,a_0)\) 的整数倍，因为 \((r_0,a_0)=1\)。每个确定值在原二进档只有 \(O(1)\) 对。固定 \(a\bmod q\) 等额外子集只会减小上界。因此 \(M\le A R_r\) 时，实际比值的非负平均可用模 \(M\) 的均匀单位平均支配，常数依固定底。这一步用两条原短腿的真实互素，不需要在给定 \(r\) 或给定 \(a\) 后逐个完全扫模。

取 \(M=qQ\)、\(Q=q^j=Q_0Q_1\)，其中 \(Q_0=q^{\lceil j/2\rceil}\)、\(Q_1=q^{\lfloor j/2\rfloor}\)。固定 \(s\ne0\)，原比值 \(\rho=a'/a=1+s\tau\bmod qQ\)。若对每个 \(p\mid q\) 有 \(v_p(s)\le v_p(Q_0)\)，当 \(\tau\) 走完整单位群，\(\rho\bmod qQ_0\) 每个可用低类的所有高提升 \(\rho=\rho_0+qQ_0\rho_1\)、\(\rho_1\bmod Q_1\) 等重。分素数看，映射 \(1+s\tau\) 的像等价于固定 \(\rho-1\) 的赋值，在像上重数恒定。要求 \(\rho\) 为单位只影响低位。坏 \(s\) 比例至多 \(O_q(U^{-1}+\sum_{p\mid q}p^{-v_p(Q_0)})\)。

固定一个真单位守卫 \(b=\beta+Cy\)，\(C=q\widetilde q\)。活动底可用直接或反射论元 \(w_m=c+\varepsilon mb\)，\(c=0,N\)，\(\varepsilon=\pm1\)，两条短腿用同一 \(c,\varepsilon\)。令 \(x=\lfloor w_a/q\rfloor\bmod Q\)，固定 \(a\bmod q\) 后，\(d_0=w_a\bmod q\) 固定，且 \((d_0-c,q)=1\)。保除 \(q\) 前的个位，在模 \(Q\) 有
\[
 x'=\rho x+\left\lfloor\frac{\rho(d_0-c)+c}{q}\right\rfloor,\qquad
 \Omega_\rho(x)=f_Q(x)\,\overline{f_Q(x')}. \tag{22}
\]
按 \(a\bmod q\) 的有限分类应用联合引理时，先固定该类，再用整个合法 \(\tau\) 群上界。并未用实际 \(a\bmod q\) 与 \(\tau\) 独立。

\(f_Q\) 取真实数字相，或由任意固定下半词乘固定上半词，需上半保长度 \(\gg\log X\) 的连续活动数字，固定角离 \((q-1)^{-1}\mathbb Z/\mathbb Z\) 为正。全上半使用同一数字相尤其满足。上半其他位可为固定逐位因子。\(\|f_{\rm hi}\|_{U^3(\mathbb Z/Q_1)}\ll X^{-\kappa}\) 由 v178 的循环进位收缩：只要一个连续活动块有线性多位，相关转移在该段收缩，块外转移的绝对行和至多一。式 (22) 对每个低 \(\rho_0\) 用 v178 的 \(k=2\) 证明。高 \(\rho_1\) 的单位平移同时固定第二线四点，第一线余下两组用两条平移，得到
\[
 \mathbb E_{\rho_1}\|\Omega_\rho\|_{U^2}^4\le
    \|f_{\rm hi}\|_{U^3}.
\]
取最大 Fourier 系数再用 Hölder。另一底任意有界数字词的周期 \(P\) 与 \(Q\) 互素。两底完整低字组成的真实四相 \(F_{\rm low}(y)\) 由 CRT 张量化，活动底的 \(\Omega_\rho\) 仅作仿射置换。因而，只要 \(Q\ge X^\delta,\ qQ\le AR_r\)，就有
\[
 \mathbb E_{r,a,s}\|\widehat {F_{\rm low}}\|_\infty
 \ll X^{-\eta}. \tag{23}
\]
可取的 \(\eta>0\) 依数字角、活动块长及底数。这里 Fourier 周期 \(R_0=QP\)，\(\|\hat F\|_\infty\) 使用归一系数。即使 \(P\) 很大，(23) 的完整 Fourier 估计仍适用，下一节局部使用才付合成周期。

## 2. 原 \(r\) 进程的明确局部范围

共同真实行写 \(y=v_r+rt\)，\(T=B/r\asymp X^{.342}\)。实际 \(d\mid e'\) 的单位支撑给 \(t\equiv t_d\pmod d\)，且 \((rd,R_0)=1\)。固定任意长 \(O(T)\) 的锐物理区间 \(I\)、任何实扭及原始起点。把 \(F_{\rm low}(v_r+r(t_d+d n))\) 展开时，斜率扫一遍 \(R_0\) 点 Fourier 网格，初相只给模一系数。在任一子区间长 \(L\) 的 \(n\) 和上，最近网格点付 \(L\)，其余点按间隔求和付 \(O(R_0\log(2R_0))\)。故
\[
 \sup_{I,\omega,t_d}\left|
   \frac dT\sum_{\substack{t\in I\\t\equiv t_d\ (d)}}
            F_{\rm low}(v_r+rt)e(\omega t)\right|
 \ll \|\widehat {F_{\rm low}}\|_\infty
      \left(1+\frac{dR_0\log(2R_0)}T\right). \tag{24}
\]
其中对 \(t_d\) 的一致性用于实际真起点，并未替换实际余类。式 (23)–(24) 对原 \(e,e'\) 包络都可再平均，保实际乘积区间。外层有界签名或固定除子幂可合回，固定除子幂使用适当小的幂余量。标准带 \(T^{-1}\) 归一的光滑卷积用分部求和满足同一界。

三种数字范围须分开。

1. **两个完整低词。** 对 \(d=1\)，\(R_0\le T\) 给固定幂节省。例如可取 \(Q\asymp X^{.336}\)、\(P\asymp X^{.004}\)，乘积 \(X^{.340}\)。这里的两侧保留全部对应低字，活动周期已超过单短腿 \(A\)。可省去守卫以下的固定低位，或对低半作 (23) 已允许的固定修改。该定理允许任意固定实扭，给公共 \(d=1\) 频谱和其整个平滑近频块。
2. **任意高度的短窗。** 上述活动低字仍在时，可增加任意位置的若干短数字窗。一个位宽 \(h\) 的窗从原物理变量精确展开，单线 Wiener 代价 \(\ll q^{h/2}\log X\)，两线付 \(q^h\log^2X\)。因为 (24) 对实扭一致，相乘只提高常数或消耗这部分幂，无需另作 Cauchy。任意固定个固定宽度窗只付对数；增长总宽按 \(\prod_i q_i^{h_i}\) 明确支付。
3. **真正很长的上端词。** 可保两底两线位于原物理位阶 \(J_i\) 之上的任意完整上端字，\(J_i\) 是各底的幂。原锐 \(t\) 区间仅在四条数字论元穿越 \(J_i\) 边界时切开。四条真斜率量级为 \(Ar\)，故区间数 \(L_{\rm top}\ll1+\sum_i AB/J_i\)。每个区间里整个上端字是常数。用未归一版 (24) 分段相加，近频项的长度相加，额外误差只在网格尾，于是总预算为
\[
       \big|\text{归一真和}\big|
       \ll \|\widehat {F_{\rm low}}\|_\infty
          \left(1+\frac{dR_0 L_{\rm top}\log X}{T}\right).
          \tag{25}
\]
   这个办法保真正的上端进位边界，数位以下的空带依然存在。例如 \(J_i\asymp X^{.982}\)，则 \(L_{\rm top}\ll X^{.018}\)。对 \(d=1\) 可取 \(R_0\asymp X^{.323}\)，还可令两底各有线性多位。对全部 \(d\le2E\asymp X^{.162}\) 可取 \(R_0\asymp X^{.160}\)，因为指数 \(.162+.160+.018=.340<.342\)。完整字的高位在其各自的 \(J_i\) 之上一次保留，未通过 Fourier 逐窗付常数。

### 原有符号 Farey 组合

在共同 \(r\) 进程中，把宽频块按 v182 与原研究记录的约分中心分开。对同一 \(T\) 尺度的光滑核 \(K_T\)（幅值 \(O(1/T)\)、一阶变化 \(O(1/T^2)\)），所有约分 \(u/d\) 贡献乘原相位 \(e(-u t_d/d)\)。若定义局部正向 Fourier 权用 \(e(u t/d)\)，Ramanujan 恒等式给
\[
 \sum_{u\bmod d}^{*}e(-u t_d/d)\sum_{t\in I}K_T(t-t_0)G(t)e(u t/d)
  =\sum_{c\mid d}\mu(d/c)c
      \sum_{\substack{t\in I\\t\equiv t_c\ (c)}}K_T(t-t_0)G(t).
      \tag{26}
\]
此处 \(G(t)=F(v_r+rt)e(\omega t)\)，而 \(t_c=t_d\bmod c\) 是原固定 \(N\) 余类。同一约分窗的正负 Fourier 约定只改变相位方向。用 (25) 对每个真 \(c\mid d\) 分部求和，最多付 \(\tau(d)\)。如果对整个截断周期词作带通卷积，先按到 \(t_0\) 的距离拆成 \(O(T)\) 长段。数字周期词在所有整数上有定义，(25) 对任意起点一致，核与导数的快衰减可和。将结果放回原 CRT 真行时仍使用原锐截断。因此 \(R_0\asymp X^{.160}\)、\(J_i\asymp X^{.982}\) 的真实两端词，已给所有 \(d\mid e'\) 的窄窗原相位组合以幂节省，重新相加只付固定除子幂。单纯对每个 \(u/d\) 取绝对值会引入 \(d\) 因子；(26) 的用途是保原筛相位。这个结论适用于被回收的平滑 Farey 窗，剩余互反核和原完整筛和各有附加估计。

## 3. 完整真实中段的下一个缺口

上述命题处理完整的低周期词，以及必要时与之有间隔的上端词。真实整个中段要求 \(Q\) 或 \(P\) 可达 \(X^{.982}\)，远超 (24) 的原 \(T\)。不仅局部网格会过密，如果仍要求把 \(\tau=r/a\) 逐点支配为模 \(qQ\) 的全均匀分布，任何方法在 \(M=qQ\gg AR_r\) 都至少付 \(M/(AR_r)\)，因为原 \((a,r)\) 只有 \(O(AR_r)\) 对。单一活动底 \(Q\asymp X^{.982}\) 时这个代价达 \(X^{.324}\)。它是均匀完成方法的严格瓶颈，不能据此否定真实长数字相位的消去。下一步要在原数字上估计稀采样多个频率的联合能量或原符号合成。

## 有限复算

程序先检查 \(M>A\) 时原真共素盒内比值重复的行列式分层，再在一个固定真实偶目标上检查反射的活动底、直接的另一底、两个真实上端词以及实际 Farey 分母恢复式。个位、反射和乘积合同均用精确整数。

```python
from collections import defaultdict
from cmath import exp, pi
from fractions import Fraction
from math import gcd

BoxA, Boxr, M = 200, 43, 512
groups = defaultdict(list)
for a in range(BoxA, 2*BoxA):
    for r in range(Boxr, 2*Boxr):
        if gcd(a*r, M)==gcd(a,r)==1:
            groups[r*pow(a,-1,M)%M].append((a,r))
for pts in groups.values():
    a0,r0 = pts[0]
    layers = defaultdict(list)
    for a,r in pts:
        assert (a0*r-r0*a)%M == 0
        layers[(a0*r-r0*a)//M].append((a,r))
    assert max(map(len,layers.values())) <= 2

def digits(x,q):
    s = 0
    while x:
        x,d = divmod(x,q)
        s += d
    return s

def phase(v):
    return exp(2j*pi*float(v % 1))

def mobius(n):
    s = 1
    for p in range(2,n+1):
        if n%p == 0:
            n //= p
            if n%p == 0:
                return 0
            s = -s
    return s

a, ap, r, C, beta = 1063, 1097, 17, 6, 1
N, T, Q, P = 6*2**35, 2**15, 8, 9
v = ((N*pow(ap,-1,r)-beta)*pow(C,-1,r))%r
k = (N-ap*(beta+C*v))//r
kl = (N-a*(beta+C*v))//r
assert (N-ap*(beta+C*v))%r == 0 and ap-a == 2*r
rho = (ap*pow(a,-1,2*Q))%(2*Q)
d0 = (N-a*beta)%2
affine = (rho*(d0-N)+N)//2

def cost_args(m,t):
    y = v+r*t
    b = beta+C*y
    return N-m*b, m*b

def low_phase(t):
    w,z = cost_args(a,t)
    wp,zp = cost_args(ap,t)
    assert (wp//2-rho*(w//2)-affine)%Q == 0
    return ((-1)**(digits(w//2%Q,2)+digits(wp//2%Q,2)) *
            (1j)**(digits(z//3%P,3)-digits(zp//3%P,3)))

assert all(low_phase(t+Q*P) == low_phase(t) for t in range(Q*P))
values = []
for t in range(T):
    w,z = cost_args(a,t)
    wp,zp = cost_args(ap,t)
    high = ((-1)**(digits(w//(2**24)%16,2)+digits(wp//(2**24)%16,2)) *
            (1j)**(digits(z//(3**15)%27,3)-digits(zp//(3**15)%27,3)))
    values.append(low_phase(t)*high*phase(Fraction(7*t,257))*(1-abs(t-T/2)/T))

err = 0
targets = 0
double_rows = 0
for d in (35,55,77):
    td = (k*pow(C*ap,-1,d))%d
    for t in range(td,T,d):
        y = v+r*t
        assert (ap*(beta+C*y)-N)%(r*d) == 0
        targets += 1
    for ee in (13*19,19*23):
        left = (kl*pow(C*a,-1,ee))%ee
        first = td+d*((left-td)*pow(d,-1,ee)%ee)
        for t in range(first,T,d*ee):
            b = beta+C*(v+r*t)
            assert 0<a*b<ap*b<N
            assert (a*b-N)%(r*ee) == (ap*b-N)%(r*d) == 0
            double_rows += 1
    columns = [sum(values[j::d]) for j in range(d)]
    lhs = sum(sum(z*phase(Fraction(u*(j-td),d)) for j,z in enumerate(columns))
              for u in range(d) if gcd(u,d)==1)
    rhs = 0j
    for c in range(1,d+1):
        if d%c == 0:
            tc = (k*pow(C*ap,-1,c))%c if c>1 else 0
            assert td%c == tc
            rhs += mobius(d//c)*c*sum(values[tc::c])
    err = max(err,abs(lhs-rhs)/T)
assert err<1e-11
assert double_rows>0
print(len(groups), max(map(len,groups.values())), N, targets, double_rows, err)
```

复算通过。模 \(512\) 已超过有限短腿尺度 \(A=200\)，249 个比值层的最大重数为 22。固定偶 \(N=206\,158\,430\,208\)，核 1,959 个真单内模点和 12 个真双内模点。真实低字、远高字和实扭一起时，式 (26) 的最大归一重构误差为 \(6.6\times10^{-17}\)。
