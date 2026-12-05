# 第 13 篇真窄频块中的公共外模与余项

2026-12-05 GMT。固定 \(e'\) 的宽共振块按实际 \(r\) 进程上的 Farey 中心分开。这里有一块比 v181 公共物理慢频大 \(r\) 倍的相干子空间，原 \(e,e'\) 支撑全部保留时仍出现。去掉这个共同 \(r\) 块后，仅凭长物理行平均、完整 Fourier 系数上界及经典大筛，也无法给剩余有理中心幂节省。本回执给出固定同一目标的明确范数反例，并将需要的真实数字输入写成可换席的局部谱能量估计。

[v181 带原起点核](./v181_mixed_base_crt_kernel.md) · [v180 真内因子平均](./v180_mixed_base_resonance.md)

## 1. 真公共 \(r\) 块仍有 \(R/(B/r)\) 质量

固定 \(N,r,a,a'=a+rs\) 及单位守卫 \(b=\beta+C y\)，\(C=q\widetilde q\)。两条原同余 \(a b\equiv N\pmod{re}\)、\(a'b\equiv N\pmod{re'}\) 都选中同一个 \(y\equiv v_r\pmod r\)。设 \(T=B/r\asymp X^{.342}\)，在原物理区间写 \(y=v_r+rt\)，\(t\) 的锐区间长 \(\asymp T\)。每个真 \(e'\) 条件给 \(t\equiv t_{e'}\pmod{e'}\)，其中
\[
 C a' t_{e'}\equiv \frac{N-a'(\beta+C v_r)}r \pmod{e'}.
\]
同一个公式还给每个 \(d\mid e'\) 的 \(t_d\)，只依赖 \(d,N,r,a'\)，而不依赖含它的 \(e'\)。保留第一 \(e\) 条件后仍是在此集合中抽取原真 CRT 进程。

令 \(E\asymp X^{.162}\) 为 \(e'\) 档，固定 \(R\) 为选取的两底合成周期，\((R,r)=1\)。取原物理实扭 \(\omega\)。固定 \(e'\) 的宽频块满足
\[
 \| e' r(\omega+k/R)\|\le c/(T/e').
\]
等价于在 \(\theta_k=r(\omega+k/R)\bmod1\) 上离某 \(\ell/e'\) 至多 \(c/T\)。因 \(T/E^2\asymp X^{.018}\)，所有约分的不同 Farey 中心彼此分离至少 \(1/(4E^2)\)，宽 \(c/T\) 的窗最终不交。相同中心 \(u/d\) 要求 \(d\mid e'\)。这是保留原起点的分解；同一中心同时出现在多个内因子的行时，实际相位 \(e(u t_{e'}/d)\) 精确等于 \(e(u t_d/d)\)。

考虑共同中心 \(d=1\)。从 \(\theta_k\) 的真等距网格中选
\[
  \mathcal C_r=\{k\bmod R:\ \|\theta_k\|\le c/T\}.
\]
当 \(R/T\to\infty\) 时，\(|\mathcal C_r|\asymp R/T\)。在完整中段的 \(R\gg B\) 范围，物理频率中它是分别靠近 \(m/r-\omega\) 的 \(r\) 组，每组约 \(R/B\) 条。所有这些组在原真行上**彼此也相干**。取共用整数 \(t_c\) 在锐 \(t\) 窗中，对每个 \(k\) 除去 \(e((\omega+k/R)v_r+\theta_k t_c)\)。真实点相位随即为 \(e(\theta_k(t-t_c))\)，都落进同一个小角弧。每条真筛行点数 \(\asymp V=X^{.018}\)。于是原归一 Gram 在 \(\mathcal C_r\) 上旋转后每个实部 \(\gg1\)，顶特征值 \(\gg R/T\)，删对角仍然如此。即使将 v181 原共同的一个物理慢块剔掉，剩下的共用频率仍达 \(\asymp R/T\)。若单一长底 \(R\asymp X^{.982}\)，该量为 \(X^{.640}\)。

这个论证逐个原行有效，故对 \(e,e'\) 的任意非负归一原包络都有效，不要求增加小素数因子。在直接带符号的权和中，需保留原权的符号，不能把这项正界改写成所有带符号权的同一结论。任意选层只需 \(R\gg T\) 且 \((R,r)=1\)，因此不能让这块点态独立。v181 的真长物理行界处理的是一个 \(R/B\) 物理卷积，估计这个整块需要在共同 \(r\) 进程上对真实数字另行相消。

## 2. 去掉共同均值后仍可饱和真实余类

下面的反例界定仅使用 v181 长物理行估计、低频系数及大筛的推导。相位取任意有界周期词，真实数字和相位仍需另外证明。

固定全部算术数据与同一个偶 \(N\)。取原 \(e'\) 档允许的平方自由半素数支持 \(\mathcal E'\)，每个是两个不同素数之积，两素数分别在不交的 \(E^{1/2}\) 档，且满足全部单位条件。可取 \(\#\mathcal E'\asymp E/(\log E)^2\)。选这么一支只用于给出与原因子形状一致的例子；没有假设特定筛权在每个模上同号。令 \(I\) 为共同实物理窗口在 \(r\) 进程中的 \(t\) 区间，长 \(T\)。定义
\[
 S_I=\bigcup_{e'\in\mathcal E'}\{t\in I:\ t\equiv t_{e'}\pmod{e'}\},
 \qquad
 \mu=\frac{|S_I|}{|I|}\le
     \frac{O(\#\mathcal E')}{E}+\frac{\#\mathcal E'}{T}
       \ll(\log E)^{-2}.
\]
令 \(G(t)=1_{S_I}(t)-\mu\) 在 \(I\) 内。定义物理词在 \(y=v_r+rt\) 上为 \(F(y)=e(-\omega y)G(t)\)，在共同物理窗的其余 \(y\) 和选定一个周期的其他位置取零。以原 \(R>B\) 周期延拓。此时：

- 对任意长 \(O(B)\) 的物理区间和任意实扭，归一 \(B^{-1}\) 和 \(\ll1/r\)，因为词只支撑于每周期的 \(O(B/r)\) 个点。完整 \(\|\widehat F\|_\infty\ll B/(rR)\)。
- 在公共真实 \(r\) 行，原扭相还原 \(G\)，锐 \(d=1\) 平均 \(\mathbb E_{t\in I}G(t)=0\) 恰好。任何 \(T\) 尺度有界光滑平均也至多 \(O(\mu)\)，因为 \(\mathbb E_I |G|\le2\mu\)。
- 每个原 \(e'\in\mathcal E'\) 的实际单位行上，\(G\equiv1-\mu\)。加回原 \(e\) 的第一条 CRT 同余后仍逐点成立。此结论不依赖起点代表，也不改变原实扭或锐区间。对该支持的正权平均，去掉锐公共均值后仍为常数量级。即使以未限半素数的 \(E\) 档总数归一，仍为至少对数量级，无法从这组范数推出幂节省。

可精确看见 \(d>1\) 的质量。记
\[
 A(u/d)=T^{-1}\sum_{t\in I}G(t)e(u t/d).
\]
真 \(e'\) 行有
\[
 \frac{e'}T\sum_{\substack{t\in I\\t\equiv t_{e'}\ (e')}}G(t)
 =\sum_{d\mid e'}\sum_{(u,d)=1}e(-u t_d/d)\,A(u/d), \tag{21}
\]
其中 \(d=1\) 项为 \(A(0)\)。左边 \(=(1-\mu)(1+O(E/T))\)，\(A(0)=0\)。这证明高分母恢复可以有常数主项，同时满足前述全部物理范数约束。它没有给固定离共振数字和相位的反例。

## 3. 真实数字上可验证的缺口

对真实四相 \(F_{a,a',N}\)，将 \(G(t)\) 换成 \(F_{a,a',N}(v_r+rt)e(\omega(v_r+rt))\)。为覆盖原逐点平滑频窗，设
\[
 A_I(u/d;t_0)=\frac1T\sum_{t\in I}G(t)w((t-t_0)/T)e(u t/d),
\]
其中 \(I\) 保原锐截断，\(w\) 固定可微并有快衰减。完整频域 \(u/d\) 的分离为 \(\gg E^{-2}\)，经典加性大筛对每个 \(O(T)\) 物理分段给总平方 \(O(1+E^2/T)\)。若对中心、子区间需一致，可以先在固定物理段上用二分停时核给 \(O((\log X)^C)\) 的最大大筛，再用分部求和支付 \(w\) 的导数。这个界不使用数字结构。

设 \(p(d)\) 是原 \(e'\) 档的正权除数密度，在有界包络下 \(p(d)\ll1/d\)。由于 \(t_d\) 精确由固定 \(N\) 决定，原来的正包络总损失满足
\[
 \sum_{d\le2E} p(d)\sum_{(u,d)=1}|A_I(u/d;t_0)|
 \le \left(\sum_{d\le2E}\varphi(d)p(d)^2\right)^{1/2}
       \left(\sum_{d\le2E}\sum_{(u,d)=1}|A_I(u/d;t_0)|^2\right)^{1/2}.
\]
第一项至多对数幂。因而一条明确充分的下一估计是：按原 \(r,a,s\) 包络平均，对所需 \(d\) 档和它的实际单位中心，右边第二平方和有固定负幂，或在 (21) 的原相位 \(e(-u t_d/d)\) 中直接保留带符号抵消。禁止用已知物理完整周期上的 \(\sup|\widehat F|\) 当成这个局部能量。§2 说明即使先切掉锐零模，两者仍差一步。

在 \(d=1\) 的真 \(r\) 进程，数字截断的真实斜率为 \(aCr\asymp X^{.658}\)，但 \(t\) 行长只有 \(X^{.342}\)。v181 首差分共同完成在这里已无法使用。固定 \(a\bmod r\) 保住 \(v_r\) 后，原可扫描的短腿差参数仅 \(A/r\asymp X^{.002}\)，也远小于真实大分母的两个自然档 \(X^{.081},X^{.162}\)。这解释了为什么直接把 \(t_d\) 对 \(a'\) 完成的尝试会改变真实初相。Spiegelhofer 的等级 1 结果控制单个仿射轨，Drmota 的互素底线性轨联合分布针对固定系数。两篇都没有给这组随模增长的、两线共同反射的真实局部 Fourier 能量。[Spiegelhofer 原文 Proposition 3.1](https://arxiv.org/pdf/1803.01689#page=8) · [Drmota 原文](https://www.impan.pl/shop/publication/transaction/download/product/83506)

## 有限复算

可直接粘贴到 Python。所有同余、目标、均值和锐区间用整数或有理数。逐 \(e,e'\) 核真实采样值，并用小周期 Fourier 检查式 (21)。

```python
from cmath import exp, pi
from fractions import Fraction
from math import gcd

a, ap, r, C, beta = 1063, 1097, 17, 6, 1
N, T = 6*2**35, 2**19
ep_values = (35, 55, 65, 77, 91)
e_values = (19*23, 19*29, 23*29)
assert ap-a == 2*r
v = ((N*pow(ap,-1,r)-beta)*pow(C,-1,r)) % r
left = (N-a*(beta+C*v))//r
right = (N-ap*(beta+C*v))//r
assert (N-a*(beta+C*v))%r == (N-ap*(beta+C*v))%r == 0
target_classes = {ep: (right*pow(C*ap,-1,ep))%ep for ep in ep_values}
S = {t for ep, tp in target_classes.items() for t in range(tp,T,ep)}
mu = Fraction(len(S),T)
assert sum(Fraction(t in S)-mu for t in range(T)) == 0
points = 0
max_error = 0
for ep,tp in target_classes.items():
    # Complete counts of true union support in each ep class.
    columns = [Fraction(-mu*((T-1-j)//ep+1)) for j in range(ep)]
    for t in S:
        columns[t%ep] += 1
    angles = [sum(float(y)*exp(2j*pi*(u*j%ep)/ep) for j,y in enumerate(columns))/T
              for u in range(ep)]
    whole = sum(z*exp(-2j*pi*(u*tp%ep)/ep) for u,z in enumerate(angles))
    max_error = max(max_error,abs(whole-float(ep*columns[tp]/T)))
    assert abs(angles[0]) < 1e-12
    for e in e_values:
        assert gcd(e,ep)==1
        tleft = left*pow(C*a,-1,e)%e
        first = tp+ep*((tleft-tp)*pow(ep,-1,e)%e)
        for t in range(first,T,e*ep):
            y = v+r*t
            b = beta+C*y
            assert 0<a*b<ap*b<N
            assert (a*b-N)%(r*e) == (ap*b-N)%(r*ep) == 0
            assert Fraction(t in S)-mu == 1-mu
            points += 1
assert max_error < 1e-11
print(N, T, len(S), float(1-mu), points, max_error)
```

已复跑。固定偶 \(N=206\,158\,430\,208\)，锐 \(t\) 窗长 \(524\,288\)，真实半素数余类的并集 \(39\,075\) 点。删除共同锐均值后，254 个双 CRT 点仍恰取 \(1-\mu\)，约 \(0.92547035\)。式 (21) 的最大重构误差 \(6.8\times10^{-16}\)。
