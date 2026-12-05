# 第 13 篇完整数字词的稀疏比值估计

2026-12-05 GMT。保持原 \(r,a,s,e,e'\) 和同一个固定 \(N\) 后，稀疏比值仍能给**完整活动词**的幂级 Fourier 上确界。一个活动底的物理周期可到 \(X^{.982}\)，超过联合比值支持 \(X^{.658}\)。所需的是比值高提升的**短低余数**覆盖；两次真正高提升的差经过一次 Cauchy–Schwarz 后进入固定方向数字差分。后者在早期一段发生进位矩阵收缩，所有剩余高位均保留。这里的 Fourier 估计归一于完整数字周期。它给原筛行提供新的整字输入，仍需一道短行共振合成来完成局部估计。

[v183 原短行及行列式比值计数](./v183_true_short_row_digits.md) · [v178 两线高半的线性式](./v178_mixed_base_joint_differencing.md) · [v182 真局部谱缺口](./v182_narrow_band_correlation.md)

## 1. 冻结的整字结论

沿用原盒 \(a,a'=a+rs\asymp A=X^{.33}\)、\(r\asymp R_r=X^{.328}\)、\(|s|\ll U=X^{.002}\)。两条实际陈氏倒换同余模为 \(re\) 和 \(re'\)，原 \(e,e'\asymp X^{.162}\) 的权、支撑和固定目标 \(N\) 均保留。单位同余给 \((a,r)=1\)。固定单位守卫 \(b=\beta+Cy,\ C=q\widetilde q\)，两个活动论元用相同 \((c,\varepsilon)=(0,1)\) 或 \((N,-1)\)，\(w_a=c+\varepsilon a b\)、\(w_{a'}=c+\varepsilon a'b\)。\((r a a',q\widetilde q)=1\) 为原真行的单位层假设。

令 \(Q=q^j=Q_0Q_1\)，\(Q_0=q^{\lceil j/2\rceil}\)、\(Q_1=q^{\lfloor j/2\rfloor}\)。令 \(H=q^h\mid Q_1\)，满足
\[
 qQ_0H\ll A R_r,\qquad H\ge X^{\eta_0},\qquad Q_0\ge X^{\eta_0}
 \tag{27}
\]
其中 \(\eta_0>0\) 固定。活动完整词是 \(f_Q(x)=e(\theta s_q(x\bmod Q))\)，固定角离 \((q-1)^{-1}\mathbb Z/\mathbb Z\) 为正。还可让下半为任意固定有界词，或对活动高半的逐位因子固定作删改，只需在其最低 \(h\) 位内保 \(\gg\log X\) 个连续真活动位。两个活动词取固定字商 \(\lfloor w/q\rfloor\)，守卫个位可补回。另一个互素底可用任意有界完整数字词，其商周期 \(P\) 可很大。组合成实际四相 \(F_{a,a',N}(y)\)。

对固定 \(k\ge2\) 有
\[
 \mathbb E_{r,a,s}^{\rm env}
     \|\Omega_{a,a',N}\|_{U^k(\mathbb Z/Q)}^{2^k}
       \ll H^{-\kappa}+\frac1U+\sum_{p\mid q}p^{-v_p(Q_0)}.
 \tag{28}
\]
\(\Omega\) 是活动底两线在原物理论元中的共轭积，按活动底的单位仿射坐标重排。指数 \(\kappa>0\) 依固定底、角距及活动位比例。取 \(k=2\) 后由 CRT 张量化和 \(\|\widehat\Omega\|_\infty\le\|\Omega\|_{U^2}\)，得
\[
 \mathbb E^{\rm env}_{r,a,s}\|\widehat F_{a,a',N}\|_\infty
           \ll X^{-\eta}
 \tag{29}
\]
某个固定 \(\eta>0\)。例如 \(Q\asymp X^{.982}\)，\(Q_0\asymp X^{.491}\)，取 \(H\asymp X^{.12}\) 即有 \(.491+.12<.658\)。该例使用的是完整活动词，完整比值类别无须扫满。原 \(e,e'\) 可作外平均，因 (29) 按原包络上界且变量未改，任意有界权可乘回。固定除子幂在适当减小 \(\eta\) 后也可支付。这里不对额外同余加新随机权，也不对目标取平均。

## 2. 保稀疏原权的高提升差

固定 \(s\ne0\)，先排每个 \(p\mid q\) 有 \(v_p(s)>v_p(Q_0)\) 的薄集，密度由 (28) 后两项控制。记 \(L_0=qQ_0\)，\(M'=L_0 H\)，\(g=\gcd(s,M')=\gcd(s,L_0)\)。原比值 \(\rho=a'/a=1+s(r/a)\bmod qQ\)。在模 \(M'\) 上，v183 的行列式引理给 \(r/a\) 每余类的原包络质量 \(O(1/M')\)。可先固定 \(a\bmod q\)，由整包络支配该子集，不需它与比值独立。以下只用非负质量。

将 \(\rho=\rho_0+L_0 u\) 按 \(\rho_0\bmod L_0\) 分组。记 \(\nu_{\rho_0}(u)\) 为该组在模 \(Q_1\) 上的真实**非归一**高提升质量，总量 \(m_{\rho_0}\)。线性映射 \(1+s(r/a)\) 模 \(M'\) 的任一纤维大小至多 \(g\)。于是
\[
 \max_{b\bmod H}\sum_{u\equiv b\ (H)}\nu_{\rho_0}(u)
       \ll \frac{g}{L_0H},\qquad
 \#\{\rho_0 \text{ 可用}\}\le L_0/g. \tag{30}
\]
这里允许整个高提升支持在 \(Q_1\) 上极稀。第二个估计只用 \(\rho_0\equiv1\bmod g\)。

写 \(d_0=w_a\bmod q\)、\(d_*=d_0-c\)。原 \(a\bmod q\) 已固定，\(d_0\) 也固定，且 \(d_*\) 是底 \(q\) 的单位。保除 \(q\) 前的实际原字得
\[
 x'=\rho x+\left\lfloor\frac{\rho d_*+c}{q}\right\rfloor\pmod Q .
\]
在 \(\|\Omega\|_{U^k}^{2^k}\) 的循环立方，固定初点、所有 \(k\) 个移位的低 \(Q_0\) 部分及 \(\rho_0\)。写一组角点低整数 \(l_\alpha=x_0+\alpha\cdot h_0\)、高整数 \(z_\alpha=x_1+\alpha\cdot h_1\)。第一、第二线的高半依次是
\[
 z_\alpha+c_\alpha,\qquad
 \rho_0 z_\alpha+u(q l_\alpha+d_*)+c'_\alpha \pmod{Q_1},
 \tag{31}
\]
其中常数由真低进位决定。交叉项中 \(Q_0\) 的系数可被 \(Q_1\mid Q_0\) 吸收。两线低相只依已固定的低数据，统一取模至多一。

令 \(z=(x_1,h_{1,1},\ldots,h_{k,1})\)。由于 \(\rho_0\) 为单位，定义
\[
  v_0=\rho_0^{-1}(q x_0+d_*),\qquad
  v_i=\rho_0^{-1}q(h_i)_0\quad(1\le i\le k).
\]
则 (31) 的高相形为 \(A(z)B(z+uv)\)，其中 \(A,B\) 对 \(u\) 均固定，\(|B|\le1\)。改变量 \(z\mapsto z-uv\)，只在均匀的 \(z\) 上作一次 Cauchy–Schwarz：
\[
 \begin{split}
 \left|\sum_u\nu_{\rho_0}(u)\mathbb E_z A(z)B(z+uv)\right|^2
 &\le \mathbb E_z\left|\sum_u\nu_{\rho_0}(u)A(z-uv)\right|^2\\
 &\le \sum_{u,u'}\nu_{\rho_0}(u)\nu_{\rho_0}(u')\,
            \|\Delta_{\lambda(u-u')} f_{\rm hi}\|_{U^k}.
 \end{split} \tag{32}
\]
解释第二行：两个高提升来自**同一个**低 \(\rho_0\) 纤维，平方产生它们的真实乘积质量，未把不同低类当独立。对每对 \((u,u')\)，将均匀 \(z\) 平移后，第一线各顶点是用固定差 \(u-u'\) 的导数。其余 \(2^k-1\) 个顶点按 \(\alpha_i=1\) 分组，以 \(k\) 条 \((x_1,h_{i,1})\mapsto(x_1+t,h_{i,1}-t)\) 依次 Cauchy–Schwarz，只留原点的 \(U^k\)。原点差系数 \(\lambda=\pm v_0\) 是单位，可能依赖 \(x_0,\rho_0,a\bmod q,N\)，但对同一括号内的 \(u,u'\) 与差值均固定。其他顶点的差系数可以变化，均由这 \(k\) 次 Cauchy–Schwarz 消去。

因此只需 \(u-u'\bmod H\) 的真实分布。对每个固定 \(u\)，由 (30) 得另一高提升的任意低差类质量 \(\ll g/(L_0H)\)，乘单位 \(\lambda\) 不变。固定同一低类的总质量为 \(\ll m_{\rho_0}g/(L_0H)\)。下一节证明导数 \(U^k\) 的一个由低 \(h\) 位控制的上包络，均匀低平均 \(\ll H^{-\kappa_1}\)。故 (32) 的平方上界为 \(O(H^{-\kappa_1}m_{\rho_0}g/L_0)\)。开根后用 \(\#\rho_0\le L_0/g\) 和 \(\sum_{\rho_0}m_{\rho_0}\ll1\) 一次 Cauchy–Schwarz，得整个低类和 \(\ll H^{-\kappa_1/2}\)。所有低立方数据都可用同一界，平均即为 (28)。

## 3. 固定差的早期进位收缩

对 \(f=f_{\rm hi}\) 和固定 \(\delta\bmod Q_1\)，\(\|\Delta_\delta f\|_{U^k}^{2^k}\) 是有一条固定方向 \(\delta\) 的 \(k+1\) 阶循环立方。逐位转移只平均初点及另外 \(k\) 个方向的各位，\(\delta\) 数位已给定。每个角点的进位取 \(0,\ldots,k+1\)。每一位转移矩阵的绝对行和至多一，终点所有进位均可接受，因为模 \(Q_1\) 忽略外部进位。

取固定 \(r_0\)，\(q^{r_0}>k+1\)，考虑一个长度 \(r_0+k+2\) 的低差字。最初 \(r_0\) 个差数位为零，之后 \(k+2\) 位是 \(1,0,\ldots,0\)（最低位起）。两条要比较的输入轨在重置前缀都给全部自由输入零数位。角点进位经过 \(r_0\) 次除 \(q\) 归零，对**任意进入状态**成立，重置过程的相位两轨完全相同。之后：

- 第一轨取初点和全部自由方向为零，固定差仍为一，立方相位为一。
- 第二轨取 \(h_i=q^i\)、\(x=q^{k+1}-(1+\sum_{i=1}^kq^i)\)，固定差同样为一。全部角点均在 \(0,\ldots,q^{k+1}\)，下一个未处理位无进位。交错数字和的相位相对第一轨为 \(e(\pm(q-1)\theta)\)。

后一相位可按缺角集合 \(S\ne\varnothing\) 检算。其角点为 \(q^{k+1}-\sum_{i\in S}q^i\)，其中包含标号零的固定方向 \(q^0=1\)。数字和等于 \((k+1)(q-1)+1-|S|-(q-1)\min S\)。按最小下标求交错和，只留最后一个下标的贡献，得 \(\pm(q-1)\)。两条轨都是同一固定差字、同一进入进位、同一零终态，各有固定正权 \(p_0=q^{-(k+1)(r_0+k+2)}\)。所以固定差字的转移绝对行和上界
\[
          1-p_0\bigl(2-|1+e((q-1)\theta)|\bigr)<1
\]
对每一个进入进位状态均成立。只在活动数字相位连续出现的位段选这样的字；块外各转移仍有绝对行和至多一。

将 \(\delta\bmod H\) 的可用低位按该固定长度切成不交块。每块为上述字时给同一个严格收缩。于是 \(\|\Delta_\delta f\|_{U^k}\) 有一个仅依前 \(h\) 个差数字的非负上包络 \(\Phi(\delta\bmod H)\)，与后面的任意高差数字无关。均匀 \(\delta\bmod H\) 时，各低块独立，每块有固定正概率取好字，故 \(\mathbb E_{\delta\bmod H}\Phi(\delta)\ll H^{-\kappa_1}\)。在 (32) 用的是这个**正**上包络。比值的真正高提升之间可以任意依赖，差的高位也可被低差锁定。

## 4. 接原短行的仍缺部分

整字 (29) 可直接替换 v183 的完整周期 Fourier 上界，且活动周期已包括 \(X^{.982}\) 的真中段。对共同 \(r\) 进程 \(T=B/r\asymp X^{.342}\) 或其真实子类 \(d\mid e'\)，逐频几何取绝对值仍付 \(1+dQP\log X/T\)。即使 \(P=1,d=1\)，代价也到 \(X^{.640}\)。v182 的真实共振块说明其中有大量应保留的相位，而本文高提升差的完成作用在完整数字群的足够长循环变量上；原物理 \(t\) 短行没有该联合 Haar 平均。要把 (29) 接回真实全部中段，下一关仍是短行在该稀疏频率块上的带符号合成，或对式 (26) 的真局部谱能量给另一个带几何的估计。

## 有限复算

以下独立核三个步骤。先用对每个角点的所有进入进位作整数转移，验证同终状态及真数字相位差。再直接算所有题设高尾上的导数 \(U^2\) 精确值。最后用 \(qQ\) 大于原成对支撑的有限盒检查真正高提升纤维与高差的低余类上界。

```python
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd

carry_cases = []
for q in (2,3,6):
    k, reset = 2, 0
    while q**reset <= k+1:
        reset += 1
    width = reset+k+2
    zero = (0,(1,0,0))
    other = (q**3-1-q-q*q,(1,q,q*q))

    def lane(initial, path, flags):
        x, dirs = path
        raw = q**reset*(x+sum(f*d for f,d in zip(flags,dirs)))
        value = initial+raw
        total = 0
        for _ in range(width):
            value, digit = divmod(value,q)
            total += digit
        return value, total

    phase_delta = 0
    for flags in product((0,1),repeat=3):
        diffs = set()
        for state in range(k+2):
            za,sa = lane(state,zero,flags)
            zb,sb = lane(state,other,flags)
            assert za == zb == 0
            diffs.add(sb-sa)
        assert len(diffs) == 1
        phase_delta += (-1)**sum(flags)*diffs.pop()
    assert abs(phase_delta) == q-1
    carry_cases.append(phase_delta)

size, good, H = 256, 4, 64
F = [(-1)**n.bit_count() for n in range(size)]
u4 = []
for d in range(good,size,H):
    derivative = [F[n]*F[(n+d)%size] for n in range(size)]
    moment = sum(sum(derivative[n]*derivative[(n+h)%size]
                     for n in range(size))**2 for h in range(size))
    u4.append(Fraction(moment,size**3))
assert max(u4) < 1

q, Q0, Q1, H, A, R, s = 2, 128, 128, 8, 120, 39, 2
L0, M = q*Q0, q*Q0*Q1
g = gcd(s,L0*H)
assert L0*H <= A*R < M
fibres = defaultdict(list)
ratio_groups = Counter()
for a in range(A,2*A,1):
    for r in range(R,2*R,1):
        ap = a+r*s
        if ap>=2*A or gcd(a*r*ap,q)!=1 or gcd(a,r)!=1:
            continue
        tau = (r*pow(a,-1,M))%M
        rho = (1+s*tau)%M
        ratio_groups[tau%(L0*H)] += 1
        u, low = divmod(rho,L0)
        fibres[low].append(u)
assert len(fibres) <= L0//g
for entries in fibres.values():
    counts = Counter(u%H for u in entries)
    assert max(counts.values()) <= g*max(ratio_groups.values())
    differences = Counter((u-v)%H for u in entries for v in entries)
    assert max(differences.values()) <= len(entries)*max(counts.values())
print(carry_cases, max(u4), sum(ratio_groups.values()),
      len(fibres), max(map(len,fibres.values())))
```

已复跑。底 \(2,3,6\) 的同终轨相位整数差依次为 \(1,2,5\)。固定好字 \(\delta\equiv4\pmod{64}\) 的四个全部高尾上，二进制导数 \(U^2\) 的四次幂最大为 \(3607/32768\)。在完整模 \(32768>4680=AR\)、所用粗模 \(2048\le AR\) 的原互素小盒中，96 对短腿落入 57 个低比值纤维，单纤维最多 4 个高提升，所有真实高差满足其余类质量上界。
