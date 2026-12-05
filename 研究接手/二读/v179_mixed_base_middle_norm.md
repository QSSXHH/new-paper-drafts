# 第 13 篇真筛行的条件中段 Fourier 范数

2026-12-05 GMT。v178 式 (6) 在一类长中段上可逐行证明。把活跃底的两条长词在上部循环变量上做带扭相关，相关相位的 Fourier 一范数至多一，与词长无关。两个低余数及其进位只需要有限个区间。精确折回原行后，可容两底原始周期之积接近行长 \(X^{.018}\)，另可加物理位置任意的若干短窗。现有完整数字截断的中段上端在 \(X^{.982}\) 量级，仍需估计多条近共振频率的带符号叠加。

[v178 两端带与式 (6)](./v178_mixed_base_joint_differencing.md) · [v176 真因子盒](./v176_mixed_base_factorable_moduli.md) · [Nath Lemma 6.2 的原 Cauchy 行](https://arxiv.org/pdf/2108.09212#page=26) · [Claude 00:09 同底分工](../../GPT和Claude之间的文件移交/claude判断结果.md)

Claude 的 D11 在重组同底第 13 篇 §3，GA2、GA3 在研究一般自动序列的稀混与稠混两类目标。本席的对象是跨底真筛行在固定低余类后的带扭 Fourier 范数。

## 1. 真行与可证界

沿用互素底 \(q,\widetilde q\)、\(C=q\widetilde q\)、\(L=ree'\)、\(a'=a+rs\) 及固定 \(N\)。在 CRT 确定的行 \(b=b_*+CL n\) 上，保留 \(ab\equiv N\pmod{re}\)、\(a'b\equiv N\pmod{re'}\) 和严格单位。两线用同一物理论元 \(c+\varepsilon a b,c+\varepsilon a'b\)，其中 \((c,\varepsilon)=(0,1)\) 或 \((N,-1)\)。活跃底的低周期 \(S\) 为 \(q\) 的幂，紧接低字上的活跃剩余词用模 \(W\) 的任意有界函数表示，\(W\) 也是 \(q\) 的幂。整段 active 原始物理周期是 \(qSW\)。另一底的所有剩余权可取任意 \(|J(n)|\le1\) 的周期函数，周期 \(P\) 与 \(q\) 互素。若原始物理周期为 \(\widetilde qP\)，因 \(C\) 已含因子 \(\widetilde q\)，真行的指标周期正好取 \(P\)。两侧可同含若干有空隙的数字位或反射。由 v178 确定的活跃低相仍记 \(D\)，这节的 \(M\) 只含剩余段。

设 \(I\) 为任何长 \(O(V)\) 的整数区间，允许是原乘积截断在二次差分后的四区间交集。对每个实数 \(\alpha\) 定义
\[
 m_l^\alpha=\frac SV\sum_{\substack{n\in I\\ n\equiv l\pmod S}}
             M(n)e(\alpha n),\quad
 M(n)=\bigl[\text{活跃两线长词的共同二次差分}\bigr]J(n).
\]
取 \(A(S)\) 为 \(\ell^1\) Fourier 范数，按 \(S^{-1}\) 归一。对原行、固定 \(N\)、任何共用移位、任意有界长词及 \(\alpha\) 一致有
\[
 \boxed{\ \|m^\alpha\|_{A(S)}
    \ll \log^2(2S)\left(1+\frac{S W P}{V}\log(2S W P)\right).\ } \tag{7}
\]
因而 \(SWP\le V\) 时右边只需对数，甚至可支付超过 \(V\) 的少量 \(S\) 幂。原 \(.49\) 盒 \(S\asymp X^{.001},V\asymp X^{.018}\) 的明确例子是 \(W\asymp X^{.009}, P\asymp X^{.007}\)，可保活跃底到原始周期 \(qSW\asymp X^{.010}\)，另一底到 \(\widetilde qP\asymp X^{.007}\)。这一长词不限字宽常数，词在这两个周期内还可任意取值。由逐行界，(7) 直接支撑 v178 式 (6) 的 \(4/3\) 矩，求和时保留原 \(e,e'\) 权和固定 \(N\)，无需重做 Cauchy。

## 2. 有限进位与带扭长词相关

写 \(x(n)=\lfloor(c+\varepsilon a b)/q\rfloor=x_0+A n\)，\(A=\varepsilon a CL/q\)，它在模 \(SW\) 为单位。固定 \(d_0=(c+\varepsilon a b_*)\bmod q\)。取
\[
 \rho=a'/a\bmod qSW,\quad
 v_0=\left\lfloor\frac{\rho(d_0-c)+c}{q}\right\rfloor ,
 \qquad x'(n)\equiv\rho x(n)+v_0\pmod{SW}.
\]
模数 \(qSW\) 用于除以 \(q\) 前，保住了原位移与反射借位。设 \(\ell=x\bmod S,\ z=\lfloor x/S\rfloor\bmod W\)，则
\[
 \ell'=(\rho\ell+v_0)\bmod S,\qquad
 t_\ell=(\rho\ell+v_0-\ell')/S,\qquad
 z'=\rho z+t_\ell\bmod W. \tag{8}
\]
对共用差分的四个角点，第一线的额外位移在 \(x\) 中记 \(d_\omega\)，则 \(z\) 增加
\(\lfloor d_\omega/S\rfloor +\mathbf 1_{\ell\ge S-(d_\omega\bmod S)}\)。第二线同式用 \(\ell'\)、\(d'_\omega\)。负位移也成立。每条线只由零角点以外的三个阈值切至多四段。对每个状态对 \(I_1,I_2\) 可把活跃字二次差分写为
\[
 1_{I_1}(\ell)1_{I_2}(\ell')\,K(z)\overline{K'(\rho z+t_\ell)},
 \qquad |K|,|K'|\le1 .
\]
两个长词 \(K,K'\) 保留原真实角点的正负号。对任意 \(\mu\bmod W\) 令
\[
 B_\mu(t)=\mathbb E_{z\bmod W}K(z)\overline{K'(\rho z+t)}e(-\mu z/W).
\]
完整 \(z\) 和的 Fourier 恒等式是
\[
 \widehat B_\mu(h)=\widehat{\overline{K'}}(h)\,\widehat K(\mu-\rho h),
 \qquad \sum_{h\bmod W}|\widehat B_\mu(h)|\le1 . \tag{9}
\]
第二式用 Parseval、Cauchy–Schwarz 和 \(\rho\) 是模 \(W\) 单位。它对任意 \(W\) 及有界长词成立。物理短行能否承接这个完整循环，要由下一节的 \(SWP/V\) 决定。

## 3. 精确折频与总周期预算

展开 \(K(z)\overline{K'(\rho z+t_\ell)}=\sum_{\mu\bmod W}B_\mu(t_\ell)e(\mu z/W)\)。把后一个相位拆成
\[
 e(\mu z/W)=e(\mu(x_0-\ell)/(SW))e(\mu A n/(SW)).
\]
每个 \(\mu\) 的低系数是
\[
 \psi_\mu(n\bmod S)=1_{I_1}(\ell)1_{I_2}(\ell')\,B_\mu(t_\ell)
                             e(\mu(x_0-\ell)/(SW)).
\]
在 \(B_\mu\) 的 \(h\) 项中，(8) 把依赖低余数的相位精确拆成
\(e((h\rho-\mu)\ell/(SW))e(-h\ell'/(SW))\) 乘常数。\(\ell,\ell'\) 均为 \(n\bmod S\) 的仿射置换。循环上一个区间乘任意实线性扭相的 A 范是 \(O(\log(2S))\)，由几何级数按离最近格点排序得到。把各自的区间与实扭合在一起，(9) 得
\[
 \|\psi_\mu\|_{A(S)}\ll \log^2(2S). \tag{10}
\]
这一步没有按所有可能的 \(t_\ell\) 取绝对值。

再展开 \(J(n)=\sum_{\nu\bmod P}\widehat J(\nu)e(\nu n/P)\)。设
\[
 \xi_{\mu,\nu}=\alpha+\mu A/(SW)+\nu/P,\qquad
 g_\xi(l)=\frac SV\sum_{\substack{n\in I\\n\equiv l\pmod S}}e(\xi n).
\]
每个进位状态对的折回值恰为 \(\sum_{\mu,\nu}\widehat J(\nu)\psi_\mu g_{\xi_{\mu,\nu}}\)。直接对 \(g_\xi\) Fourier 展开得
\[
 \|g_\xi\|_{A(S)}
 \ll \min\!\left(1,\frac{S}{V\|S\xi\|}\right)+\frac{S\log(2S)}V. \tag{11}
\]
由于 \(A\bmod W\)、\(S\bmod P\) 均为单位且 \((W,P)=1\)，\(S\xi_{\mu,\nu}\) 对 \((\mu,\nu)\) 跑过长度 \(WP\) 的完整平移等距网格。把 (11) 在此网格求和，得 \(O(1+(SWP/V)\log(2SWP))\)。再用 \(|\widehat J(\nu)|\le1\)、(10) 和至多 16 个进位对即证 (7)。原区间归一为 \(V^{-1}\)；这里没有按余类实际点数重新归一。这个频率网格解释了活动周期为何为 \(SW\)、非活动周期为何为 \(P\)，以及两者需要相乘。相位 \(\alpha\) 可以自由移动网格。

### 任意位置的附加窗口

可并入两底任意物理高度的有限多个数字短窗。对底 \(q_i\) 的某窗，令底层位置为 \(J_0\)，词体量 \(W_0=q_i^{h}\)。沿一条物理线做二次差分后，至多四个 \(w\bmod J_0\) 区间分出下端进位，故可写成至多四项
\[
 1_E(w\bmod J_0)\,F_*(\lfloor w/J_0\rfloor\bmod W_0).
\]
在原始周期 \(J_0W_0\) 上 Fourier 系数分解为
\(\widehat F_*(k\bmod W_0)J_0^{-1}\sum_{u\in E}e(-ku/(J_0W_0))\)。固定 \(k\bmod W_0\) 求和，第二因子代价 \(O(\log(2J_0))\)。\(|F_*|\le1\) 给第一因子 A 范至多 \(\sqrt{W_0}\)。两线乘积因此总付 \(O(W_0\log^2(2J_0))\)，与窗的物理周期幂无关。把这些短窗的所有项展为实扭 \(\alpha\)，应用 (7) 即可。固定多个固定位宽窗只增加对数。当 \(\prod W_0\le S^{\kappa/16}\) 且 \(SWP\le V\) 时，仍能由同一界闭合 v178 式 (6)，其中 \(\kappa\) 是其 \(U^2\) 四次矩节省。短窗可包括顶窗，此步无需进一步限其位置或对每个高位边界作近似。

## 4. 完整中段尚欠的量

在 \(SWP\gg V\) 时，(11) 的逐频求和出现真正的频率密度。每一条真行上 \((\mu,\nu)\) 的网格中都有 \(\gg SWP/V\) 个角频满足 \(\|S\xi_{\mu,\nu}\|\le S/(20V)\)。当 \(|I|\asymp V\) 时，对这些音调都有 \(\|g_{\xi_{\mu,\nu}}\|_{A(S)}\gg1\)，因为取最近模 \(S\) 系数时，其每点相差在一个固定小圆弧内。即使另一底 \(P=1\)，若 \(SW\asymp X^{.982}\)，量级也达到 \(X^{.964}\)。这只是实频率网格的下界，未给真实中段 \(m\) 构造反例。要继续推进，须在这些近共振频率**之间**保留 \(\widehat J(\nu)\) 与 \(\psi_\mu\) 的相位和，并在原行上估计。增加有限进位状态或仅用 (9) 的逐频 A 界都不能支付这个数量。

有限状态本身也不导出小 A 范。例如二状态 Thue–Morse 词 \(F\) 在 \(2^h\) 点循环上有
\(\|\widehat F\|_\infty\le (4/(3\sqrt3))^{\lfloor h/2\rfloor}\)（相邻两个 \(|\sin(\pi t)|,|\sin(2\pi t)|\) 因子相乘），所以 Parseval 强制 \(\|\widehat F\|_1\ge (3\sqrt3/4)^{\lfloor h/2\rfloor}\)。有用的有限状态在本轮负责确切的阈值区间，去除长词 A 范依靠的是 (9) 这个真双线相关。DMR 的 Prop. 2 控制的是单轨相关的另一项 Fourier 均值，并不提供此处固定目标、真单位同余、稀采样频率簇上的联合带符号估计。[DMR Proposition 2 和 §8](https://www.dmg.tuwien.ac.at/drmota/base2and3v19.pdf#page=12)

## 有限复算

附块须核三个独立点：在固定偶 \(N\) 同一个 CRT 真行上用真实正、负物理位移，逐个验证 (8)；直接求长词带扭和，再用两项 Fourier 系数乘积核 (9)；最后把 real 扭相移进全行检验 8 个折回余类的完整合成。实部虚部 Fourier 的浮点检查使用 \(10^{-10}\) 容差，个位、余类和进位使用精确整数。

```python
from cmath import exp, pi
from itertools import product
from math import gcd, isqrt

def phase(h, m):
    return exp(2j*pi*(h % m)/m)

def hats(f):
    return [sum(v*phase(-h*x, len(f)) for x, v in enumerate(f))/len(f)
            for h in range(len(f))]

def word(x, q):
    s = 0
    while x:
        x, d = divmod(x, q)
        s += d
    return (1j)**s

def cube(f):
    return f[0]*f[1].conjugate()*f[2].conjugate()*f[3]

q, qt, S, W, P = 2, 3, 8, 8, 9
r, e, ep, a, ap = 5, 7, 11, 2731, 2741
L, C = r*e*ep, q*qt
N0 = next(j for j in range(L) if (j-a)%(r*e)==0 and (j-ap)%(r*ep)==0)
N = N0 + (25_000_000_000-N0)//L*L
if N % 2:
    N += L
assert gcd(N, L)==1 and all(all(m % d for d in range(2, isqrt(m)+1)) for m in (a, ap))
x0, A, Ap = (N-a)//q, -a*C*L//q, -ap*C*L//q
d0 = (N-a)%q
rho = ap*pow(a, -1, q*S*W) % (q*S*W)
v0 = (rho*(d0-N)+N)//q
ds = (0, 6, 15, 21)
I = range(11, 650)
V = 643
largest_correlation_A = 0
largest_factorization_error = 0
psi = {}
for l in range(S):
    ell = (x0+A*l)%S
    t, ellp = divmod(rho*ell+v0, S)
    K = [cube([word((z+(ell+A*d)//S)%W, q) for d in ds]) for z in range(W)]
    Kp = [cube([word((z+(ellp+Ap*d)//S)%W, q) for d in ds]) for z in range(W)]
    Kph = hats([v.conjugate() for v in Kp])
    Kh = hats(K)
    for mu in range(W):
        Bmu = [sum(K[z]*Kp[(rho*z+v)%W].conjugate()*phase(-mu*z, W)
                   for z in range(W))/W for v in range(W)]
        Bh = hats(Bmu)
        largest_correlation_A = max(largest_correlation_A, sum(map(abs, Bh)))
        err = max(abs(Bh[h]-Kph[h]*Kh[(mu-rho*h)%W]) for h in range(W))
        largest_factorization_error = max(largest_factorization_error, err)
        assert err < 1e-10 and sum(map(abs, Bh)) <= 1+1e-10
        psi[l,mu] = Bmu[t%W]*phase(mu*(x0-ell), S*W)

def inactive(n):
    return (cube([word((a*(1+C*L*(n+d))//qt)%P, qt) for d in ds])
            * cube([word((ap*(1+C*L*(n+d))//qt)%P, qt) for d in ds]).conjugate())

Jh = hats([inactive(n) for n in range(P)])
freq = {(mu*A*P+nu*S*W)%(W*P) for mu,nu in product(range(W),range(P))}
assert len(freq)==W*P
direct = [0j]*S
for n in I:
    b = 1+C*L*n
    assert gcd(b,C)==1 and (a*b-N)%(r*e)==0 and (ap*b-N)%(r*ep)==0
    x, xp = (N-a*b)//q, (N-ap*b)//q
    assert ((rho*x+v0)-xp)%(S*W)==0
    t, ellp = divmod(rho*(x%S)+v0,S)
    assert xp%S==ellp and (((xp//S)-(rho*(x//S)+t))%W)==0
    active = (cube([word(((x+A*d)//S)%W,q) for d in ds])
              * cube([word(((xp+Ap*d)//S)%W,q) for d in ds]).conjugate())
    direct[n%S] += (S/V)*active*inactive(n)*phase(5*n,137)

largest_fold_error = 0
for l in range(S):
    folded = 0j
    for mu,nu in product(range(W),range(P)):
        num = 5*S*W*P+137*(mu*A*P+nu*S*W)
        den = 137*S*W*P
        G = (S/V)*sum(phase(num*n,den) for n in I if n%S==l)
        folded += Jh[nu]*psi[l,mu]*G
    largest_fold_error = max(largest_fold_error,abs(direct[l]-folded))
    assert abs(direct[l]-folded)<1e-10
print(N, len(I), len(freq), largest_correlation_A,
      largest_factorization_error, largest_fold_error)
```

已复跑。固定 \(N=25\,000\,000\,236\)，真行 639 点，扭相网格 72 项。带扭相关 A 范的最大值为 \(1\)，(9) 的最大误差 \(7.9\times10^{-17}\)，全部 8 个真折回余类合成的最大误差 \(1.1\times10^{-16}\)。
