# 第 13 篇真 CRT 行的高导体物理余类投影

2026-12-05 GMT。对真实两底完整词，可在物理短行的 Fourier 下标中选定高导体余类并得到幂节省。余类选在**物理行坐标**，所以还原到数字词时会随真实 \(r\) 与短腿一起变动。控制这种变动用到一个逆元加线性项的映射。导数退化时，实际数字 Fourier 谱只在一个低余数类里取能量。另有严格的反向结果。二进制最高导体整层在原真行上有一半非零点，不能对整层使用逐点小范数来代替带符号估计。

[v185 低导体和固定数字余类](./v185_short_row_synthesis.md) · [素数幂底完整词的 Fourier 范数](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/digital_conductor_projection_short_rows.tex) · [v176 原因子盒](./v176_mixed_base_factorable_moduli.md)

## 1. 真物理频率上的高导体子档

保持原盒 \(a,a'=a+rs\asymp A=X^{.330}\)、\(r\asymp R_r=X^{.328}\)、\(|s|\ll U=X^{.002}\)、\(e,e'\asymp X^{.162}\)、\((e,e')=1\)。对每个固定 \(N\)，保原两真乘积同余及 \((a a' r e e',q\widetilde q)=1\)。令 \(q=p^b\) 为固定活动底，\(\widetilde q\) 为任意固定互素底，\(b_{\rm long}=\beta+C y\)，\(C=q\widetilde q\)，\(\beta\) 为原固定单位守卫。保持真实直接或反射论元 \(c+\varepsilon a b_{\rm long}\)、\(c+\varepsilon a'b_{\rm long}\)。活动相是 \(f_Q(x)=e(\theta s_q(x\bmod Q))\)，\(Q=q^j\)，\(x\) 为除掉守卫个位的真商。两线共轭相配。固定角满足 \(\operatorname{dist}((q-1)\theta,\mathbb Z)>0\)。另底任意模不超过一的完整两线词合为周期 \(P\)（\(\widetilde q\) 的幂）。

取实际行 \(y=y_*+rL'n\)。可令 \(L'=ee'\) 且 \(y_*\) 为真正双 CRT 起点，或 \(L'=1\)、\(y_*=v_r\) 为真正共同起点，随后以原 \(e,e'\) 加回采样。两者原起点皆保留。把完整 \(n\) 周期函数写作 \(F_{\rm row}(n)\)，周期 \(QP\)。选 \(K=q^h\mid Q\)，\(X^\delta\ll K\ll R_r\)（固定 \(\delta>0\)），在完整 \(n\) 频率中投影
\[
 \mathcal P_\nu F_{\rm row}(n)
   =\sum_{\substack{k\bmod QP\\k\equiv\nu\ (K)}}
       \widehat F_{\rm row}(k)e(kn/(QP)).
 \tag{38}
\]
\(\nu\) 可以依 \(a,s,e,e',N\) 和固定守卫，在 \(r\) 档上固定。下列两类有某个 \(\eta>0\) 使
\[
 \mathbb E_{r,a,s,e,e'}^{\rm env}
        \sup_n|\mathcal P_\nu F_{\rm row}(n)|\ll K^{-\eta}.
 \tag{39}
\]

- 对任意固定素数幂活动底，\(\nu\) 为 \(p\) 单位。由此原完整活动词的 Fourier 导体恰为 \(Q\)。实际可为空的频率自然贡献零。
- 对 \(q=2\)、\(\theta=1/2\) 的二进 TM，\(\nu\equiv2\pmod4\)。这时活动导体恰为 \(Q/2\)，即该真两线词的最高非零导体。原全部奇下标因两线同时半周期反号而精确为零。

原包络是令 \(a,s,e,e'\) 固定后对非负量上界的二进档。任何原有界权、真实单位条件和短腿支持均可保留为其子集，固定除子幂使用一小部分余量。给定至多 \(J\) 个这种物理余类，每个按上述条件可选择，通过三角付 \(J\)。例如 TM 取 \(K\asymp X^{.30}\)、\(J\le X^{.001}\)，仍有固定幂节省；可同时保两底完整 \(Q,P\asymp X^{.982}\)。此处保的每条频率族包含 \((QP)/K\) 个物理频率，二进制活动部分为最高非零导体。

## 2. 用真余类把高谱转成一个可算逆元和

写活动真坐标 \(x(n)=x_*+\alpha n\bmod Q\)，其中 \(\alpha=\varepsilon a\widetilde q L'r\) 为单位。令 \(\rho=a'/a\bmod qQ\)，守卫真借位常数为 \(\kappa=\lfloor(\rho(d_0-c)+c)/q\rfloor\)，\(d_0=w_a\bmod q\)。两线真相就是 \(f_Q(x)\overline{f_Q(\rho x+\kappa)}\)。将 \(Q=S K\) 并按 \(x\bmod S\) 分高字。若原活动下标为 \(j\bmod Q\)、另一底下标为 \(m\bmod P\)，完整物理下标为 \(k=j\alpha P+mQ\bmod QP\)。故 (38) 的活动高字下标为
\[
       \mu(r)=\nu(\alpha P)^{-1}\pmod K .
\]
这一步保留由 \(r\) 真变化的频率，没有用固定的数字坐标选类。设 \(\gamma\) 是由低字决定的真高位借位常数。高完整循环的两轨是 \(f_K(z)\overline{f_K(\rho z+\gamma)}\)。其 \(\mu\) 系数精确为
\[
  \sum_{j\bmod K}\widehat f_K(\mu+\rho j)\,
                       \overline{\widehat f_K(j)}\,e(-j\gamma/K),
\]
因为第一轨下标 \(h\) 和第二轨下标 \(j\) 的净频率是 \(h-\rho j=\mu\)。故点态界为
\[
       \sup_n|\mathcal P_\nu F_{\rm row}(n)|
         \le \sum_{j\bmod K} W(j)W(\mu(r)+\rho j),\qquad
       W(j)=|\widehat f_K(j)| . \tag{40}
\]
两线低字因子与原高借位只给模至多一的因子。这使 (40) 对 \(y_*\)、\(N\) 及所有真起点统一。

固定 \(a,s,e,e'\)。对每个高字频率 \(j\)，第二参数精确为
\[
      j + A_1/r+B_1 r \pmod K,\qquad
      A_1=\nu(\varepsilon a\widetilde q L'P)^{-1},\qquad
      B_1=s j/a. \tag{41}
\]
在第一类 \(A_1\) 为单位。第二类 TM 中 \(W(j)\) 只支撑奇 \(j\)，真实 \(s\) 为偶数，所以可除共同因子 \(2\) 再在模 \(K/2\) 上考查 \(A_1/2\)（奇）及 \(B_1/2\)。这只给计数固定因子。以下统一写 \(\psi(r)=A_0/r+B_0r\) 在模 \(p^k\) 上，\(p^k=K\) 或 \(K/2\)，\(A_0\) 为单位。

取 \(D_c=p^L\)，\(L<k\)，并取 \(D_c\) 为 \(q\) 的幂。若 \(v_p(B_0-A_0/r^2)<L\)，同一 \(r\bmod D_c\) 项之间有
\[
 \psi(r)-\psi(r')=(r-r')\bigl(B_0-A_0/(rr')\bigr).
\]
括号赋值与 \(B_0-A_0/r^2\) 完全相同。因此在同一 \(r\bmod p^L\) 内，每个 \(\psi\) 值的原像都集中于相同的模 \(p^{k-L}\) 子类，取值个数至多 \(p^L\)。遍历原 \(r\bmod p^L\) 总共有至多 \(p^{2L}\) 个原像（可稍微改常数以含二进制除二）。原 \(r\) 档长 \(\gg K\)，故每个模 \(K\) 类的原归一质量 \(\ll1/K\)。把 (40) 的良导数部分对真实 \(r\) 取平均，再定 \(j\) 展开可得
\[
  \ll \frac{D_c^2}{K}\left(\sum_{j\bmod K}W(j)\right)^2
  \ll D_c^2 K^{-\gamma}. \tag{42}
\]
最后一步用真数字相的 Fourier 一范数亏损。一般固定素数幂底可用 v185 三位迭代。TM 有 \(\gamma=1-\tfrac12\log_2(2+\sqrt2)\) 的显式值。

## 3. 坏导数在固定真行上只抓一个数字谱余类

现在换求和顺序，保持每个**实际** \(r\) 固定。若 \(v_p(B_0-A_0/r^2)\ge L\)，则 \(B_0\) 必为单位。第一类于是 \(s\) 是 \(p\) 单位，第二类则 \(s/2\) 是奇数。由于 \(B_0\) 是 \(j\) 的单位倍数，此坏条件对 \(j\) 只选中一个 \(j_0\bmod D_c\)。数字乘积公式和上部扭相 Parseval 给真实精确恒等式
\[
    \sum_{j\equiv j_0\ (D_c)}W(j)^2
                         =|\widehat f_{D_c}(j_0)|^2 . \tag{43}
\]
具体说，固定低 \(D_c\) 余类后，前面的数字因子给 \(\widehat f_{D_c}(j_0)\)，余因子为上部数字词的完整扭相 DFT，平方和为一。保真行 \(\rho\) 为单位，\(\sum_j W(\mu(r)+\rho j)^2=1\)。因此 Cauchy–Schwarz 给 (40) 坏部分点态
\[
                 \ll \|\widehat f_{D_c}\|_\infty\ll D_c^{-\kappa_\infty}.
                 \tag{44}
\]
固定离共振 \((q-1)\theta\) 时，两个相邻数字因子不能同时模为一，因这需要 \(t\equiv\theta\) 且 \(qt\equiv\theta\)。在角距固定时紧化给 \(\kappa_\infty>0\)。TM 可用 \(|\sin \pi t\sin2\pi t|\le4/(3\sqrt3)\)，所以 \(\kappa_\infty=\tfrac12\log_2(3\sqrt3/4)\) 可取。

选择 \(D_c\asymp K^\lambda\)，其中 \(0<2\lambda<\gamma\)，合并 (42)–(44) 即得 (39)。TM 取 \(\lambda=1/25\) 可取 \(\eta=7/1000\)，由 \(\gamma>0.11\)、\(\kappa_\infty>0.18\) 检查。这里 \(s=0\) 时在任一被选非零 \(\nu\bmod K\) 上投影本就为零，且没有任何目标平均。坏部分是用真正数字的平方质量付费，若把数字谱换成任意有界词，(43) 给不出同样的衰减。

## 4. 当作原短行与约分窗的带符号输入

在原真 \(n\) 锐区间上，对 (38) 的贡献保持原 \(e,e'\)、\(N\)、起点及物理实扭。因为掌握了整个投影的上确界，原归一和 \(\ll\|\mathcal P_\nu F_{\rm row}\|_\infty\)；无需将原物理行补成完整数字周期。也可在共同 \(r\) 行的 \(t\) 坐标先作 (38)，再按原 \(e,e'\) 双 CRT 采样。同一组物理频率若换成双 CRT 行的 \(n\) 坐标，余类乘 \(ee'\)，起点只给已确定相位。两个模单位条件保证这是置换。

对真实固定 \(e'\) 的平滑 Farey 恢复，投影和同一坐标中的频窗均为 Fourier 乘子。用原 \(G(t)=e(\omega t)(\mathcal P_\nu F_{\rm row})(t)\) 进入 v185 的有符号等式，真实 \(e(u t_d/d)\) 仍把各 \(u\) 汇成 \(t\equiv t_c\bmod c\) 的 Ramanujan 项。快衰减核在每个 \(c\mid d\mid e'\) 上的 \(c\)-加权绝对质量 \(O(1)\)，故组合只付 \(\sum_{d\mid e'}\tau(d)\)。仍在原双 CRT 点采样。一个可用的充分条件是，拟估的高导体频率可写成少量 \(r\)-独立的物理余类投影再乘上这些原符号窗，或再受有界 \(L^1\) 卷积核作用。若真实集合随 \(r\) 在所有余类中选择，(42) 的固定参数原像计数不能直接应用。

## 5. 真 TM 最高整层的大点态质量

现固定活动 \(q=2\)、\(Q=4S\)。令 \(x=\ell+S z\)，则真另一线为 \(x'=\ell'+S(\rho z+c_\ell)\) 模 \(Q\)。由于 \(f_4(z)=(-1)^{s_2(z\bmod4)}\)，顶两位乘积 \(f_4(z)f_4(\rho z+c_\ell)\) 只有一个真字符，或常值，或 \((-1)^z\) 乘常数。实际最高导体 \(j\equiv2\pmod4\) 的投影点值模满足
\[
  |(\Pi_2\Omega)(x)|^2
  =1_{\{c_\ell+(\rho-1)/2\ {\rm odd}\}} . \tag{45}
\]
两种 \(\rho\bmod4\) 可直接列出。\(\rho=1\) 时 \(c_\ell\) 奇才交替，\(\rho=-1\) 时用 \(f_4(3-z)=f_4(z)\)，得到 \(c_\ell\) 偶才交替。又 \(c_\ell\bmod2=\lfloor x'/S\rfloor-\lfloor x/S\rfloor\bmod2\)，故右边由真两线在同一位的数位和原 \(\rho\bmod4\) 决定。若另一底词也为真实单位相，乘回它不改 (45)。

在原完整双 CRT 行令 \(L_0\asymp re e'\) 为公共二进档，选二进 \(Q\asymp A L_0 X^\sigma\asymp X^{.982+\sigma}\)，\(0\le\sigma\le .018-\epsilon\)，其中 \(\epsilon>0\) 固定。特别包含原截断尺度 \(\sigma=0\)。看实际两坐标 \(x/(Q/2),x'/(Q/2)\bmod1\)。各自的半区正好给 (45) 用的真二进位。对低谐波 \(h,h'\)（非全零），真实斜率为常数倍 \(L((h+h')a+r s h')/(Q/2)\)，其中 \(L=re e'\)。若 \(h+h'\ne0\)，按 \(a\) 变动，若 \(h+h'=0\)，按 \(s\) 变动。方向长 \(W=A\) 或 \(U\)，步长 \(\Delta\) 满足 \(W|\Delta|\gg X^{-\sigma}\)。限定 \(|h|,|h'|\le X^{.001}\)，则 \(|\Delta|\ll X^{-.001-\sigma}\)。沿 \(O(1+W|\Delta|)\) 个单位区间，将几何核按距整数点排序。每个单位区间付一个最近点和其后的调和和，总归一绝对平均至多
\[
 O\!\left(W^{-1}+|\Delta|+\frac{\log X}{V}+
                     \frac{\log X}{V W|\Delta|}\right),
\]
实际初相与锐端点任意。因 \(V\asymp X^{.018}\)，四项分别由指数 \(.002,\ .001+\sigma,\ .018,\ .018-\sigma\) 控制，后两项仅附对数。原支撑只通过正包络取上界。Erdős–Turán–Koksma 在两维给矩形误差平均有固定幂。等位或异位各是两个矩形，总 Haar 质量 \(1/2\)，即使随 \(\rho\bmod4\) 换两组也同。因此在固定 \(N\) 的原包络上有
\[
 \mathbb E_{\rm rows}^{\rm env}
 \left|\frac1V\sum_{n\in I_{\rm row}}|(\Pi_2\Omega)(x(n))|^2
                           -\frac{|I_{\rm row}|}{2V}\right|
 \ll X^{-\eta'} . \tag{46}
\]
特别对同阶锐行且质量为子幂的真实支持仍有正的归一能量。该结论针对非负质量以及模平方，原带符号和仍可能抵消。它排除把 v185 的逐点小上确界直接套到最高导体**整层**。本轮 (39) 保护了这一整层中可选的物理细余类，并未以点态模替代整体带符号估计。

## 有限复算

以下用真实双 CRT 行检查动态余类变换和二位最高整层的点值。另独立检查二、三进变量的良导数纤维与坏导数对应的数字余类，再复算一次 (43) 的真实平方能量。

```python
from cmath import exp,pi
from collections import Counter
from math import gcd

def phase(n,d):
    return exp(2j*pi*(n%d)/d)

def tm(n,Q):
    return (-1)**((n%Q).bit_count())

for modulus, p, depth in ((64,2,3),(81,3,2)):
    D=p**depth
    units=[r for r in range(modulus) if gcd(r,p)==1]
    for s in (1,2,3,4,6):
        bad={r:set() for r in units}
        for j in range(modulus):
            good=Counter()
            A,B=1,s*j
            for r in units:
                inv=pow(r,-1,modulus)
                if (B-A*inv*inv)%D == 0:
                    bad[r].add(j%D)
                else:
                    good[(A*inv+B*r)%modulus]+=1
            assert max(good.values(),default=0)<=D**2
        assert all(len(classes)<=1 for classes in bad.values())

def spectrum(K):
    return [sum(tm(z,K)*phase(-j*z,K) for z in range(K))/K for j in range(K)]
K,D=64,8
high,low=spectrum(K),spectrum(D)
energy=max(abs(sum(abs(high[j])**2 for j in range(k,K,D))-abs(low[k])**2)
           for k in range(D))

Q,P=2**14,3**4
S=Q//K
a,ap,r,C=1063,1097,17,6
N=6*2**35
v=((N*pow(ap,-1,r)-1)*pow(C,-1,r))%r
left=(N-a*(1+C*v))//r
right=(N-ap*(1+C*v))//r
rho=ap*pow(a,-1,2*Q)%(2*Q)
offset=(rho*((N-a)%2-N)+N)//2

def ternary(n):
    n%=P
    total=0
    while n:
        n,d=divmod(n,3)
        total+=d
    return total

largest=0
count,large=0,0
for ep in (35,55,77):
    rt=right*pow(C*ap,-1,ep)%ep
    for e in (13*19,19*23):
        lt=left*pow(C*a,-1,e)%e
        y0=v+r*(rt+ep*((lt-rt)*pow(ep,-1,e)%e))
        L=r*e*ep
        alpha=-3*a*L
        def row(n):
            b=1+C*(y0+L*n)
            return tm((N-a*b)//2,Q)*tm((N-ap*b)//2,Q)*(
                1j**((ternary(a*b//3)-ternary(ap*b//3))%4))
        for n in range(3,8):
            b=1+C*(y0+L*n)
            assert (a*b-N)%(r*e)==(ap*b-N)%(r*ep)==0
            assert 0<a*b<ap*b<N
            x=(N-a*b)//2%Q
            xp=(N-ap*b)//2%Q
            assert (xp-rho*x-offset)%Q==0
            for nu in (2,6):
                mu=nu*pow(alpha*P,-1,K)%K
                dynamic=sum(row(n+Q*P//K*j)*phase(-nu*j,K) for j in range(K))/K
                decoded=sum(tm(x+S*j,Q)*tm(rho*(x+S*j)+offset,Q)
                            *phase(-mu*j,K) for j in range(K))/K
                carrier=1j**((ternary(a*b//3)-ternary(ap*b//3))%4)
                largest=max(largest,abs(dynamic-carrier*decoded))
            top=sum(row(n+Q*P//4*j)*(-1)**j for j in range(4))/4
            c=((rho*(x%(Q//4))+offset)//(Q//4))%2
            assert abs(top)**2 == (c+(rho-1)//2)%2
            large+=abs(top)**2
            count+=1
assert max(largest,energy)<1e-11 and 0<large<count
print(N,count,large,largest,energy)
```

已复跑。固定 \(N=206\,158\,430\,208\) 的 30 个原双 CRT 点中，高导体整层有 20 个点模长恰为一，其他点恰为零。动态物理余类与真数字高字投影的最大重构误差 \(1.7\times10^{-16}\)。数字谱余类的平方能量恒等式最大误差 \(1.2\times10^{-16}\)。整层的一半密度用 (46) 的渐近证明，有限点表只检查整数公式。

## 复相位的独立符号复算

活动底 \(4\) 用角 \(1/5\)，被动底 \(3\) 用角 \(1/4\)。这些完整词的 Fourier 模长在正负频率上不对称。下面单独复跑同一个固定 \(N\) 下的 30 个双 CRT 点，每点取三个单位物理余类，直接循环、正确的正号展开、误用负号的展开及原物理投影分别计算。

```python
from cmath import exp, pi

def phase(n,d):
    return exp(2j*pi*(n%d)/d)

def digits(n,q,period):
    n %= period
    total = 0
    while n:
        n,digit = divmod(n,q)
        total += digit
    return total

q,Q,K,P,other,C = 4,4**6,4**3,3**4,3,12
S = Q//K

def f(x,period):
    return phase(digits(x,q,period),5)

spectrum = [sum(f(z,K)*phase(-j*z,K) for z in range(K))/K
            for j in range(K)]
asymmetry = max(abs(abs(spectrum[j])-abs(spectrum[-j%K])) for j in range(K))
old_diagonal = sum(abs(spectrum[j]*spectrum[-j%K]) for j in range(K))
assert asymmetry>0.49 and old_diagonal<0.05
a,ap,r = 1063,1097,17
N = 12*2**35
v = ((N*pow(ap,-1,r)-1)*pow(C,-1,r))%r
left = (N-a*(1+C*v))//r
right = (N-ap*(1+C*v))//r
rho = ap*pow(a,-1,q*Q)%(q*Q)
offset = (rho*((N-a)%q-N)+N)//q

sign,sign_old,physical = 0,0,0
for ep in (35,55,77):
    u = right*pow(C*ap,-1,ep)%ep
    for e in (13*19,19*23):
        w = left*pow(C*a,-1,e)%e
        y0 = v+r*(u+ep*((w-u)*pow(ep,-1,e)%e))
        L = r*e*ep
        alpha = -3*a*L

        def data(n):
            b = 1+C*(y0+L*n)
            aphase = digits(a*b//other,other,P)
            bphase = digits(ap*b//other,other,P)
            return (N-a*b)//q%Q,(N-ap*b)//q%Q,phase(aphase-bphase,4)

        def word(n):
            x,xp,g = data(n)
            return f(x,Q)*f(xp,Q).conjugate()*g

        for n in range(3,8):
            b = 1+C*(y0+L*n)
            assert 0<a*b<ap*b<N
            assert (a*b-N)%(r*e)==(ap*b-N)%(r*ep)==0
            x,xp,g = data(n)
            z,l = divmod(x,S)
            gamma,lp = divmod(rho*l+offset,S)
            assert (xp-rho*x-offset)%Q==0
            for nu in (1,3,7):
                mu = nu*pow(alpha*P,-1,K)%K
                plus = sum(spectrum[(mu+rho*j)%K]*spectrum[j].conjugate()
                           *phase(-j*gamma,K) for j in range(K))
                minus = sum(spectrum[(mu-rho*j)%K]*spectrum[j].conjugate()
                            *phase(-j*gamma,K) for j in range(K))
                direct = sum(f(w,K)*f(rho*w+gamma,K).conjugate()*phase(-mu*w,K)
                             for w in range(K))/K
                real = sum(word(n+Q*P//K*j)*phase(-nu*j,K) for j in range(K))/K
                lifted = f(l,S)*f(lp,S).conjugate()*g*phase(mu*z,K)*plus
                sign = max(sign,abs(plus-direct))
                sign_old = max(sign_old,abs(minus-direct))
                physical = max(physical,abs(real-lifted))

assert max(sign,physical)<1e-11 and sign_old>0.1
print(N,asymmetry,old_diagonal,sign,sign_old,physical)
```

复跑结果为 \(N=412\,316\,860\,416\)。最大谱模长不对称为 \(0.49600246\)。正确正号与直接循环最大差 \(1.53\times10^{-16}\)，物理完整投影与重构最大差 \(1.50\times10^{-16}\)。原负号展开与同一直接循环相差至 \(0.24212582\)。在可单独核的符号对角 \(\rho=1,\mu=\gamma=0\)，真实相关为一，而误用负号的模长乘积和只有 \(0.04398532\)。

已重核 TM 显式常数。两位分组中下层的绝对因子确实严格保持，\(u\sqrt{1+u}+v\sqrt{1+v}\) 的极值为 \(\sqrt{2+\sqrt2}\)，归一平方除以 \(K\) 后指数为 \(\gamma=0.1142233484\ldots\)。固定差的坏导数例用的二位上确界指数为 \(\tfrac12\log_2(3\sqrt3/4)=0.1887218755\ldots\)。当 \(\lambda=1/25\) 时，两侧指数分别为 \(0.0342233\ldots\) 与 \(0.0075489\ldots\)，可以取 (39) 所写的 \(0.007\)。式 (46) 的几何保证统一覆盖 \(0\le\sigma\le .018-\epsilon\)，包括真实无间隙 \(\sigma=0\)。\(\sigma=.018\) 的边界仍欠该几何和中的固定幂。

## 英文归档稿冷读

2026-12-05 GMT。[审读 TeX](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/digital_high_conductor_row_classes.tex) 的 SHA256 为 `C96E1D29A83B8834BD4F043BA03616F1678438C8310F9F5F5EEA12687AF72808`。式 (2) 的共轭净频 \(h-\omega j=\mu\) 与式 (3) 的 \(+j+A_0/r+B_0r\) 已一致。式 (4) 中二进除二只增固定原像因子，所选物理余类在原 \(r\) 平均内固定。式 (5) 由真正的高字扭相 Parseval 给出。TM 两位式的上界亦可直接用 Cauchy–Schwarz 和 \(s_0+c_0\le\sqrt2\)。第三节在 \(\sigma=0\) 保留 \(O(1+W_0|\Delta|)\) 个单位弧及 \(|\Delta|\) 项，故原尺度成立。可把原筛两条同余的单位分支明文写出，以保证唯一 CRT 代表及 \(t_d\)，并在第三节开头明写 \(q=2,\theta=1/2\)。这两处是原意的量词澄清。未改 TeX。
