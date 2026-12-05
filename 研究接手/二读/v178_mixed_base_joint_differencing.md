# 第 13 篇真筛行的共同二次差分

2026-12-05 GMT。原 \(X^{.49}\) 因子盒上可以联合处理通常低位与一个分离的顶短窗，保留同一个固定偶目标、两条乘积同余和原外层 Cauchy 系数。二次共同差分用另一底的低位周期作步幅。完成活跃底的低周期后，用短腿比值 \(a'/a\) 的高层同时固定 \(a'\) 线的所有顶点，活跃低字的统计由一条线的 Gowers 范数控制。实际整字在这两段之间还剩一大段，下面给出这一段需要通过的具体估计。

[v176 原因子盒和选层](./v176_mixed_base_factorable_moduli.md) · [v177 真行反例](./v177_mixed_base_digit_transfer.md) · [Nath Lemma 6.2 的真实 Cauchy 展开](https://arxiv.org/pdf/2108.09212#page=26) · [DMR §8 双底三差分](https://www.dmg.tuwien.ac.at/drmota/base2and3v19.pdf#page=27) · [Spiegelhofer Prop. 3.3 循环二进制立方](https://arxiv.org/pdf/1803.01689#page=8)

## 1. 保持原因子盒的两端数字带

设固定互素底 \(q,\widetilde q\)。取 v176 的真实参数
\[
 A\asymp X^{.33},\quad B\asymp X^{.67},\quad
 r\asymp X^{.328},\quad e,e'\asymp X^{.162},\quad L=ree',\quad (e,e')=1.
\]
于是 \(U=A/r\asymp X^{.002}\)，\(V\asymp B/L\asymp X^{.018}\)。包络平均的计数采用 v176，固定 \(r,e,e'\) 时把 \(a\asymp A\)、\(s=(a'-a)/r\) 扩至 \(a\) 的整个二进档和 \(s\) 的 \(O(U)\) 长整数区间。允许保留原样的互素、素数支持和其他子集。全程取 \((L,q\widetilde q)=1\)，两条短腿与 \(Lq\widetilde q\) 互素。真实单位目标类给
\[
 ab\equiv N\pmod{re},\qquad a'b\equiv N\pmod{re'},\qquad
  a'=a+rs,\qquad b=b_*+C L n,\quad C=q\widetilde q .
\]
这里先固定 \(b\bmod C\) 为任一个单位类，由 CRT 得 \(b_*\)。真倒换的长变量是大素因子之积，可先留这有限个单位类再合并。对于每个底数字论元 \(w(m)=c+\varepsilon m b\)，取 \((c,\varepsilon)=(0,1)\) 或 \((N,-1)\)，也可用任意固定偏移。令 \(w(a')\) 取同一个 \(c,\varepsilon\)。

活跃底取周期 \(S=q^j\asymp X^{1/1000}\)，另一底取 \(T=\widetilde q^k\asymp X^{1/250}\)。对第 \(i\) 个底 \(q_i\)，先保低字
\[
 f_{i,S_i}\bigl(\lfloor w/q_i\rfloor\bigr),\qquad
 f_{i,H}(x)=e\bigl(\theta_i s_{q_i}(x\bmod H)\bigr),\qquad
 (q_1,S_1)=(q,S),\quad(q_2,S_2)=(\widetilde q,T).
\]
个位 \(w\bmod q_i\) 在一条真行固定，也可保留。取 \(H=X^\sigma\)，按 v176 选 \(P_i\) 使 \(P_i\asymp_b P_1\)、\(P_1\ge A L_0 X^\sigma\)，其中 \(L_0\asymp X^{.652}\) 为行模档。再保每底 \(Q_i\le H^{1/10}\) 个顶窗格，\(Q_i\mid P_i\) 为底数的幂。可用真顶窗 \(f_{i,Q_i}(\lfloor (w\bmod P_i)/(P_i/Q_i)\rfloor)\)，或任意模不超过一的逐格值。设 \(G(n)\) 为两底这些低字和顶窗在 \(w(a),w(a')\) 的积，第二线作共轭，另可附 \(e(\omega(a-a')b)\)。两线的四个真实取整都保留。

**结论。** 若活跃底的 \(\operatorname{dist}(\theta_1,(q-1)^{-1}\mathbb Z/\mathbb Z)\) 固定为正，对足够小的固定 \(\sigma>0\)，有某个 \(\eta>0\) 使
\[
 \mathbb E_{\mathcal G}\left|\frac1V\sum_{n\in I_{\rm row}}G(n)\right|
      \ll X^{-\eta}. \tag{1}
\]
区间 \(I_{\rm row}\) 可依整行、目标与乘积端点，长 \(O(V)\)。估计对每个固定 \(N\) 和 CRT 初相一致，包络内任意子集也适用。原 Cauchy 展开后的系数只依 \(r,e,e',a,a'\)，可乘回任何有界的原系数，或牺牲一部分幂支付固定除子幂。整个证明在原 \(e,e'\) 行的绝对和上进行。需要留在 \(n\) 变量上的额外振荡权不在 (1) 的量词内。

### 二次差分与上部窗口

置 \(\Delta_hg(n)=g(n+h)\overline{g(n)}\)、\(R=\lfloor V/(100T)\rfloor\asymp X^{.014}\)。两次带步幅 \(T\) 的 van der Corput，先处理零延拓再平均行，给
\[
 \mathbb E_{\mathcal G}\left|\frac1V\sum_I G\right|^4
 \ll R^{-1}+\mathbb E_{\mathcal G}\mathbb E_{h_1,h_2\le R}
       \left|\frac1V\sum_{n\in I_{\mathbf h}}
                  \Delta_{Th_1}\Delta_{Th_2}G(n)\right| . \tag{2}
\]
交集 \(I_{\mathbf h}=\bigcap_{\omega\in\{0,1\}^2}(I-T\omega\cdot\mathbf h)\) 仍是区间。第二底的两条低字在 \(Th_j\) 下精确保留，故都从差分中消失。附加线性扭相二次差分为一。活跃底的两线低字差分是模 \(S\) 的周期函数 \(D(n)\)。

固定 \(h_1,h_2\)，所有顶窗角点由四个真实坐标 \(w_i(a)/P_i,w_i(a')/P_i\bmod1\) 加上已知行位移给出。每坐标最多 \(4Q_i+1\) 个分段，可取不超过 \(O(H^{2/5})\) 个盒；盒位置可依行。将 \(n\) 限到任一个模 \(S\) 类，让 \(D\) 在每一类定值。v176 的非零频率 \((h_{ij})\) 的步长乘 \(S\)，行长除 \(S\)；与原式相同，变动 \(a\) 或 \(s\) 的方向长度 \(U_0=A\) 或 \(U\)，原方向步长 \(\delta\) 满足
\[
 |\delta|\ll H/U_0,\quad U_0|\delta|\gg X^{-C_q\sigma}.
\]
因此按 \(V/S\) 归一的各余类几何绝对和对包络平均至多
\[
 O\!\left(\frac1{U_0}+S|\delta|+\frac SV\log(2X)+
        \frac{\log(2X)}{V U_0|\delta|}\right). \tag{3}
\]
最后项中的 \(S\) 恰好抵消。初相及端点任意，用几何和的统一上界；较短子区间仍按 \(V/S\) 归一。取 \(\sigma<1/4000\) 且 \(C_q\sigma<.009\)，右边 \(O(X^{-1/2000})\)。Erdős–Turán–Koksma 差异 \(O(H^{-1}+X^{-1/2000}(\log X)^4)\) 再乘盒数 \(O(H^{2/5})\)。对 \(S\) 个类用权 \(1/S\) 求和，误差中没有额外 \(S\)。各类点数与 \(|I_{\mathbf h}|/S\) 差 \(O(1)\)，另付 \(O(S/V)\)。

于是 (2) 的内层绝对值可换成
\[
 \left| \frac{|I_{\mathbf h}|}{V}\,\mu_{\rm top}({\rm row},\mathbf h)
                \frac1S\sum_{n\bmod S} D(n)\right|,\qquad |\mu_{\rm top}|\le1 , \tag{4}
\]
平均误差有固定幂节省。这里顶窗的 Haar 系数允许依原行和移位。下一步先取其模界，再对真实低相做非负平均。

## 2. 活跃底两条线的低相

### 两线循环引理

令 \(S=q^j=J_0J_1\)，\(J_0=q^{\lceil j/2\rceil}\)、\(J_1=q^{\lfloor j/2\rfloor}\)。写 \(F=f_{1,S}\)、\(F_1=f_{1,J_1}\)。固定 \(c\) 和低个位 \(d_0\)，令 \(d=d_0-c\) 与 \(q\) 互素。在真行中 \(d\equiv\varepsilon ab\bmod q\)，所以即使反射论元自身不是单位，只要原乘积严格为单位，这个条件仍成立。令 \(\rho=a'/a\bmod qS\)，有
\[
 x=\lfloor w(a)/q\rfloor,\qquad
 \lfloor w(a')/q\rfloor\equiv
       \Phi_\rho(x)=\rho x+\left\lfloor\frac{\rho d+c}{q}\right\rfloor\pmod S .
\]
这来自 \(w(a')\equiv \rho w(a)+(1-\rho)c\bmod qS\)，闭合时保留了余数与借位。若
\(\Omega_\rho(x)=F(x)\overline{F(\Phi_\rho(x))}\)，则对每个固定 \(k\ge2\)
\[
 \mathbb E_{\rho\in(\mathbb Z/qS)^\times}
                \|\Omega_\rho\|_{U^k(\mathbb Z/S)}^{2^k}
     \le \|F_1\|_{U^{k+1}(\mathbb Z/J_1)} . \tag{5}
\]

**证明。** 把初点、立方方向分别写作 \(x_0+J_0x_1,\ v_{i,0}+J_0v_{i,1}\)，再写 \(\rho=\rho_0+qJ_0\rho_1\)，其中 \(\rho_0\bmod qJ_0\) 为单位。固定这些低部分后，各高部分在 \(\mathbb Z/J_1\) 独立均匀。记 \(l_\omega=x_0+\omega\cdot v_0\)、\(z_\omega=x_1+\omega\cdot v_1\)。由于 \(J_1\mid J_0\)，活跃字的两线高部分恰为
\[
 z_\omega+c_\omega,\qquad
 \rho_0 z_\omega+\rho_1(q l_\omega+d)+c'_\omega ,
\]
其中常数来自低段的真进位，低段相位本身是定值。看第一线原点的 \(F_1(x_1)\)。其余第一线函数按 \(\omega_i=1\) 归到 \(k\) 个组，每组在 \((x_1,v_{i,1})\mapsto (x_1+t,v_{i,1}-t)\) 时不变；可把重叠顶点任意分配给其中一个组。第二线整组由下面一条方向同时保持：
\[
 (\delta x_1,\ \delta v_{i,1},\ \delta\rho_1)
     =(-\rho_0^{-1}(q x_0+d),\ -\rho_0^{-1}q v_{i,0},\ 1).
\]
该方向对 \(x_1\) 的作用是单位，所以原点像遍历整个高段循环群。沿 \(k+1\) 条方向依次平移并作 Cauchy–Schwarz。每次可删掉在该方向不变的一整个组，其余项做一次差分。最终只剩 \(F_1\) 的完整 \(U^{k+1}\) 立方，因原点与每一方向在其坐标上的像均匀。先对每个固定低部分得界，再对低部分平均，得到 (5)。

**单字输入。** v175 的循环进位证明直接适用于任意固定阶 \(m\ge2\)，包括这里的 \(m=4\) 和下一节用于 Fourier 的 \(m=5\)。先用固定数量的全零输入位把全部进位归零。比较后续全零路径和 \(v_i=q^{i-1},\,x=q^m-\sum_i v_i\) 这条路径，两条在 \(m+1\) 位后都归零。后一条交错数字和为 \(-(q-1)\)，整体符号择取不影响收缩。计算方法是缺字集合 \(E\ne\varnothing\) 的角点数字和为 \(m(q-1)+1-|E|-(q-1)\min_{i\in E}(i-1)\)，交错和按最小下标求和只留最后一个。对同一输出进位项合并两条路径，有限转移的绝对行和每块少 \(c_{q,m}(2-|1+e((q-1)\theta_1)|)\)。迭代给固定离共振条件下的 \(\|F_1\|_{U^m}\ll J_1^{-\kappa_m}\)。[Fan–Konieczny 的单底均匀性定理和命题 6.1](https://arxiv.org/pdf/1806.04267)

### 接回 (4)

在真行上 \(x\) 对 \(n\) 的仿射斜率为 \(\varepsilon a CL/q\)，模 \(S\) 为单位；\(Th_j\) 再乘与 \(S\) 互素的 \(T\)。因此 \(D(n)=\Delta_{u_1}\Delta_{u_2}\Omega_\rho(x)\)，其中 \(u_i\equiv (\varepsilon a CL/q)\,T h_i\bmod S\)。有精确矩
\[
 \mathbb E_{u_1,u_2\bmod S}
   \left|\mathbb E_{x\bmod S}\Delta_{u_1}\Delta_{u_2}\Omega_\rho(x)\right|^2
      =\|\Omega_\rho\|_{U^3}^8.
\]
每个实际 \(h_i\) 余类的质量至多完全平均的 \(1+S/R\) 倍。对行权先取模，固定 \(a,r,e,e'\)，再看 \(s\mapsto a'/a\equiv 1+(r/a)s\bmod qS\) 的真实推进。\(r/a\) 为单位，合格 \(\rho\) 的非负量可扩至全单位类，平均成本 \(O(1+qS/U)\)。这里使用的是包络外层的短腿差参数，未换 \(N\) 或行条件。一次 Cauchy–Schwarz 和 (5) 给 (4) 的平均界
\[
   \ll (1+S/R)(1+qS/U)^{1/2}\|F_1\|_{U^4}^{1/2}.
\]
两因子有界且 \(J_1\asymp_q X^{1/2000}\)。结合 (2) 和 (3) 得 (1)。

## 3. 原整字的界线与下一项可验证估计

在 v176 的完整数字差分接口，若只保最高 \(Q_i\) 格，须处理的**整段**低周期是 \(P_i/Q_i\gg X^{.982}\)，因为 \(P_i\ge X^{.982+\sigma}\)、\(Q_i\le H^{1/10}\)。若令另一底靠 \(n\) 的共同平移精确保留这段，严格单位条件强制步幅为 \((P_i/Q_i)/q_i\) 的倍数。这个步幅已大于整行 \(V\asymp X^{.018}\)，可用非零移位集合为空。若试图直接完成活跃底自己的同长度低周期，仿射比值的自由区间只有 \(U\asymp X^{.002}\)。借 (5) 的直接非负扩张代价至少在 \(S/U\) 量级，给不出整字估计。它约束的是本轮的精确保低字与完成方案；稀采样的真实数字消去仍有待证明。

可以把剩余量固定成有明确范数目标的估计。先用同一 \(S,T,Q_i\)，令 \(M_{{\rm row},\mathbf h}(n)\) 是两底介于低字与顶窗间的所有真实数字，在两线上的二次差分乘积，并把已知顶窗乘到 \(M\) 中。对每个真行定义
\[
 m_\ell=\frac S V\sum_{\substack{n\in I_{\mathbf h}\\n\equiv\ell\ (S)}}
                 M_{{\rm row},\mathbf h}(n),\qquad \ell\bmod S .
\]
完整差分的归一行和恰是 \(\mathbb E_{\ell\bmod S}m_\ell D(\ell)\)。由
\(\|\widehat D\|_\infty\le\|D\|_{U^2}\) 和
\(\mathbb E_{u_1,u_2}\|\Delta_{u_1}\Delta_{u_2}\Omega_\rho\|_{U^2}^4=\|\Omega_\rho\|_{U^4}^{16}\)，用 (5) 的 \(k=4\) 及同样采样预算，有一个 \(\kappa>0\) 使 \(\mathbb E_{{\cal G},\mathbf h}\|D\|_{U^2}^4\ll S^{-\kappa}\)。所以下面的**充分估计**能把两端带接回完整截断字：
\[
  \left(\mathbb E_{{\cal G},\mathbf h}
       \|\widehat m\|_{\ell^1(\mathbb Z/S)}^{4/3}\right)^{3/4}
       \ll S^{\kappa/8}. \tag{6}
\]
Fourier 归一取 \(S^{-1}\)；(6) 若成立，Hölder 立得 \(S^{-\kappa/8}\)。它需要固定 \(N\)、原真 CRT 和按实际外层包络，目标平均的版本不足以替代。逐项模界只给 \(O(S^{1/2})\)。任意有界权的反模型是 \(m_\ell=\overline{D(\ell)}\)，此时配对恰为 \(1\)；实际中段系数 \(m\) 受真实进位结构约束，所以这个范数层反模型不指称中段本身违背 (6)。

## 有限复算

下列 Python 可直接粘贴到 Anaconda Python 运行。前半核二、三进制的高层恒等式与第二线不动方向，后半在模 \(35,55\) 的同一个单位目标上检查二次差分的全部角点。有限代入检算骨架，渐近结果用上面的完整证明。

```python
from itertools import product
from math import gcd, isqrt
from random import Random

rng = Random(178)
checked = 0
for q in (2, 3):
    J0 = J1 = q**2
    for _ in range(500):
        c = rng.randrange(-1000, 1000)
        d = next(v for v in range(q) if gcd(v-c, q) == 1) - c
        rho0 = rng.choice([u for u in range(q*J0) if gcd(u, q) == 1])
        rho1 = rng.randrange(J1)
        low = [rng.randrange(J0) for _ in range(4)]
        high = [rng.randrange(J1) for _ in range(4)]
        inverse = pow(rho0, -1, J1)
        direction = [-inverse*(q*low[0]+d)] + [-inverse*q*v for v in low[1:]]
        assert gcd(direction[0], q) == 1
        for corners in product((0, 1), repeat=3):
            letter = (1,)+corners
            l = sum(u*v for u, v in zip(letter, low))
            h = sum(u*v for u, v in zip(letter, high))
            rho = rho0+q*J0*rho1
            value = (rho*(l+J0*h)+(rho*d+c)//q) % (J0*J1)
            high_digit = ((rho0*l+(rho0*d+c)//q)//J0
                          + rho0*h + rho1*(q*l+d)) % J1
            assert high_digit == value//J0
            assert (rho0*sum(u*v for u, v in zip(letter, direction))+q*l+d) % J1 == 0
            checked += 1

r, e, ep, a, ap = 5, 7, 11, 2731, 2741
L = r*e*ep
N0 = next(i for i in range(L) if (i-a)%(r*e)==0 and (i-ap)%(r*ep)==0)
N = N0 + (2_500_000_000-N0)//L*L
if N % 2:
    N += L
assert gcd(N, L) == 1
assert all(all(p%d for d in range(2, isqrt(p)+1)) for p in (a, ap))
count = 0
for n, t, u in product(range(50, 74), range(1, 5), range(1, 5)):
    js = (n, n+9*t, n+9*u, n+9*(t+u))
    for m, d in ((a, r*e), (ap, r*ep)):
        bs = [1+6*L*j for j in js]
        assert all(gcd(b, 6)==1 and (m*b-N)%d==0 and 0<m*b<N for b in bs)
        assert len({(N-m*b)//3 % 9 for b in bs}) == 1
        count += 1
print(checked, count, N)
```
