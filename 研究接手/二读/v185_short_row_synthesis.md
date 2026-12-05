# 第 13 篇真实短行的一个完整 Fourier 投影

2026-12-05 GMT。对一底取完整二进制 Thue–Morse 角，另一互素底保任意真实完整数字词。可在原两条乘积同余、格点起点、固定 \(N\) 和原筛权上，直接消去**活动底 Fourier 导体至 \(Q/K\) 的整个投影**，其中 \(Q\) 是完整活动周期，\(K\) 是任意可用的幂级二进制因子。这个范围可远超过原共同短行长度 \(T\)。证明通过高半词的带扭相关和真实比值平均给出逐点投影控制。它不需物理短行补齐数字周期。更高导体余项仍待估计。

[v184 整周期稀比估计](./v184_sparse_ratio_middle.md) · [v183 原真比值计数](./v183_true_short_row_digits.md) · [宽共振的原约分重组](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/跨底宽共振的约分重组.md)

## 1. 保原真行的命题

\(Q=2^j\) 为活动字商的原完整周期，\(\widetilde q\) 为固定奇底、\(P\) 为其任意幂，\(C=2\widetilde q\)。固定偶 \(N\)、单位守卫 \(b=\beta+C y\)，\(a,a'=a+rs\asymp A=X^{.33}\)、\(r\asymp R_r=X^{.328}\)、\(|s|\ll U=X^{.002}\)。原 \(e,e'\asymp X^{.162}\) 保留；满足单位条件的两条原筛约束为 \(ab\equiv N\bmod re\)、\(a'b\equiv N\bmod re'\)。尤其 \(r,a,a'\) 为奇数且 \((a,r)=1\)。各估计对原非负二进档包络归一，可取原有界模权的模再上界。每个固定 \(N\) 单独处理。

令 \(f_{2^m}(z)=(-1)^{s_2(z\bmod2^m)}\)。对活动论元 \(w_a=c+\varepsilon a b\)、\(w_{a'}=c+\varepsilon a'b\)，可直接 \(c=0,\varepsilon=1\) 或反射 \(c=N,\varepsilon=-1\)。固定个位可并入常数。用真实字商 \(x=\lfloor w_a/2\rfloor\bmod Q\) 写两线活动相为
\[
 \Omega_\rho(x)=f_Q(x)\,\overline{f_Q(\rho x+\kappa)},\quad
 \rho=a'/a\bmod 2Q,\quad
 \kappa=\left\lfloor(\rho(d_0-c)+c)/2\right\rfloor,\quad d_0=w_a\bmod2.
\]
该式在实际低个位上成立，保留反射借位。非活动底两词可取任意模长至多一的真周期函数，合为 \(G(y)\)，周期 \(P\)。完整四相为 \(F(y)=\Omega_\rho(x(y))G(y)\) 乘固定单位常数。

取 \(K=2^h\mid Q\)、\(K\ge2\)、\(K\ll AR_r\)，用 \(\widehat F\) 表示在完整周期 \(QP\) 上归一的 Fourier 系数。定义
\[
    F_0(y)=\sum_{\substack{k\bmod QP\\K\mid k}}\widehat F(k)e(ky/(QP)).
    \tag{33}
\]
则
\[
 \boxed{\quad
 \mathbb E_{r,a,s}^{\rm env}\ \sup_y|F_0(y)|
    \ll (1+\log(2U))K^{-\gamma}+U^{-1},\qquad
 \gamma=1-\tfrac12\log_2(2+\sqrt2)=0.1142233484\ldots .
 \quad} \tag{34}
\]
因此对原 \(e,e'\) 和任一真锐区间，任何实数扭相下把 \(F\) 换为 \(F_0\) 的归一真筛行绝对平均有同一界。它也支撑原固定 \(e'\) 的所有平滑约分频窗对 \(F_0\) 的带符号合成，见 §4。比如用完整 \(Q\asymp X^{.982}\)、\(K\asymp X^{.010}\)，投影涵盖活动底 \(Q/K\asymp X^{.972}\) 的全部低导体 Fourier 成分，而共同模 \(r\) 物理短行仅长 \(T\asymp X^{.342}\)。这里可令被动词也保到 \(P\asymp X^{.982}\)。\(Q/K\) 是活动底导体上限，与被动底导体相乘前的量。

## 2. 高字相关精确给出整个投影

写 \(Q=SK\)，\(x=\ell+S z\)、\(0\le\ell<S\)，并写
\[
 \ell'=(\rho\ell+\kappa)\bmod S,\qquad
 c_\ell=(\rho\ell+\kappa-\ell')/S .
\]
两线真高变量因此为 \(z\) 与 \(\rho z+c_\ell\bmod K\)。此处 \(S\) 与 \(K\) 的大小没有关系。令 \(\Pi_\mu\) 为活动 Fourier 下标 \(n\equiv\mu\pmod K\) 的投影。用对同一 \(\ell\) 之上的完整高循环平均，
\[
 (\Pi_\mu\Omega_\rho)(\ell+Sz)
  =f_S(\ell)\overline{f_S(\ell')}\,e(\mu z/K)
     \mathbb E_{v\bmod K}f_K(v)\overline{f_K(\rho v+c_\ell)}e(-\mu v/K).
 \tag{35}
\]
这也是 v179 高字相关在当前真双线上的原扭变换。展开高循环后，对任意起点、低字、反射和 \(c_\ell\) 一致有
\[
   \sup_x|(\Pi_\mu\Omega_\rho)(x)|
   \le W_\mu(\rho)
   :=\sum_{h\bmod K}|\widehat f_K(h)|\,|\widehat f_K(\mu-\rho h)|.
 \tag{36}
\]
这里按比值辨别高 Fourier 谱形状，未用原短行对 \(x\) 作周期完成。

因真二进制半周期反号，\(\widehat f_K(h)\) 只支撑奇 \(h\)。若 \(\mu\) 奇，(36) 右边恰为零。若 \(\mu\) 偶，对每个奇 \(h\)，\(\mu-\rho h\) 随 \(\rho\) 扫单位群正好扫全部奇频率。因此完全单位平均给
\[
 \mathbb E_{\rho\in(\mathbb Z/K)^\times}W_\mu(\rho)
       =\frac{\|\widehat f_K\|_1^2}{\varphi(K)}
       \qquad(\mu\text{ even}). \tag{37}
\]
将 \(\mu=0\) 放回物理 \(y\)。活动字商对 \(y\) 的斜率 \(\varepsilon a C/2\) 是奇数。若活动原 Fourier 下标为 \(n\bmod Q\)，非活动下标为 \(m\bmod P\)，完整 \(y\) Fourier 下标形为 \(k=n(\varepsilon a C/2)P+mQ\bmod QP\)。由于 \(P\) 与该斜率均奇，而 \(K\mid Q\)，\(K\mid k\) 精确等价 \(K\mid n\)。故 (33) 就是 \((\Pi_0\Omega_\rho)(x(y))G(y)\) 乘固定位相，而且这一整除筛与实际 \(a,r,e,e'\) 无关。

## 3. 内在谱幅亏损与原稀比值

若 \(K=2^h\)，\(|\widehat f_K(k)|=\prod_{j=1}^h|\sin(\pi k/2^j)|\)。按 \(k=b+\ell\,2^{h-2}\)、\(0\le\ell\le3\) 分组，最前 \(h-2\) 项模长只依 \(b\)。剩余两位的四项和，记 \(x=\pi b/2^h\)，等于
\[
 u\sqrt{1+u}+v\sqrt{1+v},\quad
 u=|\sin2x|,\quad v=|\cos2x|,\quad u^2+v^2=1.
\]
把该式写作 \(f(u^2)+f(v^2)\)，\(f(t)=\sqrt{t(1+\sqrt t)}\)。\(f\) 在 \([0,1]\) 凹。对 \(z=\sqrt t>0\)，其二阶导的符号同 \(z g''(z)-g'(z)\)，\(g(z)=z\sqrt{1+z}\)，而此量为
\[
 -\frac{4+6z+3z^2}{4(1+z)^{3/2}}.
\]
因此四项和至多 \(2f(1/2)=\sqrt{2+\sqrt2}\)，迭代得
\(\|\widehat f_K\|_1^2/\varphi(K)\ll K^{-\gamma}\)，带 (34) 的显式 \(\gamma\)。

固定实际 \(s\ne0\)。v183 的原行列式计数在模 \(K\ll AR_r\) 上给 \(r/a\) 每余类包络质量 \(O(K^{-1})\)。由于 \(\rho=1+s(r/a)\bmod K\)，每 \(\rho\) 的原质量至多 \(O(\gcd(s,K)/K)\)。将 (36)–(37) 用于这一非负质量即可，短腿支撑与真单位均可作为子集保留。真正的原 \(s\) 范围在零附近 \(|s|\ll U\)。由 \((s,K)=\sum_{m\mid(s,K)}\varphi(m)\)，
\[
 \frac1U\sum_{0<|s|\ll U}(s,K)
      \ll\sum_{\substack{m\mid K\\m\ll U}}\frac{\varphi(m)}m
      \ll1+\log(2U).
\]
最后 \(s=0\) 的整活动字为常数一，只在 \(\mu=0\) 留下，包络质量 \(O(U^{-1})\)。合并得 (34)。给定一个独立于行的 \(J\) 元 \(\mu\) 集，同样的论证可用三角不等式保整个联合投影，代价 \(J(1+\log(2U))K^{-\gamma}+U^{-1}\)。对固定 \(r,a,s\) 任意挑 \(\mu\) 则需另估。

## 4. 直接进入锐 CRT 窗和有符号 Farey 窗

原真行无论先保共同 \(r\) 一条，或保全部 \(e,e'\) 的双筛进程，实际点数与原归一尺度同阶或更小。由 (34) 对 \(y\) 的上确界，取任意实际物理区间、实扭、起点后，归一和至多该行的 \(\|F_0\|_\infty\) 乘固定常数。原带符号权可逐项取模上界再乘回。此处无 \(QP/T\) 支出。

对原固定 \(e'\) 的窄频带，继续用原 \(y=v_r+rt\)，\(T=B/r\)，原真 \(t_d\bmod d\)，\(d\mid e'\)。置 \(W(t)=e(\omega(v_r+rt))F_0(v_r+rt)\)。把每个约分 \(u/d\) 的窄频窗用相同的 \(T\) 尺度快衰减核 \(K_T\) 回收。原相位组合的精确等式为
\[
 \sum_{(u,d)=1}e(u t_d/d)
       \sum_m K_T(t-m)W(m)e(-u m/d)
 =\sum_{c\mid d}\mu(d/c)c
      \sum_{m\equiv t_c\ (c)}K_T(t-m)W(m).
\]
这里 \(t_c=t_d\bmod c\) 由原固定 \(N\) 决定。可给 \(m\) 加原锐窗，或按原截断词的全周期延拓后使用施加在真 CRT 采样点上的平滑投影。因 \(c\le e'\ll T\)，快衰减界 \(c\sum_{m\equiv t_c(c)}|K_T(t-m)|\ll1\) 对中心统一。故对原 \(e'\) 层的所有约分分母相加至多支付 \(\sum_{d\mid e'}\tau(d)\)，即固定的除子幂。在 (34) 中留一点幂余量即可。第一条 \(e\) 的采样位置在上式外原样保留。这给一个完整数字导体族的真实短行和原约分序列控制。剩余谱为 \(K\nmid k\) 的真实高导体族；整个真中段的短行估计仍需处理这族。

## 有限复算

同一个固定偶目标下，以下检查原双 CRT 行中的完整物理 Fourier 投影，另一底保原完整数字词。二进制数组及两条乘积同余用整数，奇底单位相按四次单位根。另核两位 A 常数和完整单位平均。

```python
from cmath import exp, pi
from math import gcd, prod, sin, sqrt

def phase(n,d):
    return exp(2j*pi*(n%d)/d)

def tm(n,q):
    return (-1)**((n%q).bit_count())

cmax = sqrt(2+sqrt(2))
for h in range(2,11):
    K0 = 2**h
    norm = sum(prod(abs(sin(pi*k/2**j)) for j in range(1,h+1)) for k in range(K0))
    assert norm <= cmax**(h//2)+1e-10

K = 32
spec = [abs(sum(tm(v,K)*phase(-h*v,K) for v in range(K))/K) for h in range(K)]
expected = sum(spec)**2/(K//2)
for mu in range(K):
    lhs = sum(sum(spec[h]*spec[(mu-rho*h)%K] for h in range(K))
              for rho in range(1,K,2))/(K//2)
    assert abs(lhs-(expected if mu%2==0 else 0))<1e-11

Q, P = 2**22, 3**8
S = Q//K
a, ap, r, C = 1063, 1097, 17, 6
N, T = 6*2**35, 2**15
v = ((N*pow(ap,-1,r)-1)*pow(C,-1,r))%r
kl = (N-a*(1+C*v))//r
kr = (N-ap*(1+C*v))//r
rho = (ap*pow(a,-1,2*Q))%(2*Q)
offset = (rho*((N-a)%2-N)+N)//2

def ternary(n):
    n %= P
    s = 0
    while n:
        n,d = divmod(n,3)
        s += d
    return s

def data(y):
    b = 1+C*y
    x = (N-a*b)//2 % Q
    xp = (N-ap*b)//2 % Q
    assert (xp-rho*x-offset)%Q == 0
    passive = 1j**((ternary(a*b//3)-ternary(ap*b//3))%4)
    return x,xp,passive

def F(y):
    x,xp,passive = data(y)
    return tm(x,Q)*tm(xp,Q)*passive

points = 0
largest_error = 0
for ep in (35,55,77):
    rt = kr*pow(C*ap,-1,ep)%ep
    for e in (13*19,19*23):
        assert gcd(e,ep)==1
        lt = kl*pow(C*a,-1,e)%e
        first = rt+ep*((lt-rt)*pow(ep,-1,e)%e)
        for t in range(first,T,e*ep):
            y = v+r*t
            b = 1+C*y
            assert 0<a*b<ap*b<N
            assert (a*b-N)%(r*e) == (ap*b-N)%(r*ep) == 0
            x,_,G = data(y)
            z,l = divmod(x,S)
            cl,lp = divmod(rho*l+offset,S)
            rhs = tm(l,S)*tm(lp,S)*G*sum(tm(w,K)*tm(rho*w+cl,K)
                                         for w in range(K))/K
            lhs = sum(F(y+(Q*P//K)*j) for j in range(K))/K
            largest_error = max(largest_error,abs(lhs-rhs))
            assert lhs==rhs
            points += 1
print(N, Q, Q//K, T, points, largest_error)
```

已复跑。固定 \(N=206\,158\,430\,208\)，完整二进制周期 \(4\,194\,304\)，投影保留的活动周期 \(131\,072>T=32\,768\)。在 12 个原双 CRT 点上，保真实完整三进制词并作物理投影与高字相关的重构，误差精确为零。另核 \(2^2\) 到 \(2^{10}\) 的 A 范迭代常数，以及 \(K=32\) 的全部单位平均频率。

## 一般素数幂底稿独立冷读

2026-12-05 GMT。[审读 TeX](../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/digital_conductor_projection_short_rows.tex) 的 SHA256 为 `DA0B749FCD257D2ACDE034A6E3D4FAB54C0D132D837CBF9D2646588C450CEF4B`。三位循环位移的非绕回次数为 \((q-1)q^{2-t}\)，对应 \(t=0,1,2\) 个末端 \(q-1\) 位。故非绕回项的模在 \(q>2\) 时超过一，在 \(q=2\) 时等号要求 \(\zeta=\zeta^2=-1\)，同样不可能。扭相紧化和分组迭代成立。高 gcd 尾由真实 \(p\)-赋值推出 \(q^{\lfloor\delta\log_qD\rfloor}\mid k\)，Parseval 后支付 \(|G_q(\vartheta)|^\ell\)；低尾的 \((sk,D)\) 与原 \(s\) 的除数平均吻合。原余类相位的 Ramanujan 合成在 \(c\le e'\ll T\) 下成立，第一筛同余仍只在真点采样。比较引文的定理 1.4 确实要求梯度两两线性独立，定理 1.8 为区间的素数权 Gowers 界。[Menon 原文](https://arxiv.org/pdf/2611.37382)

该版正文直接拆字在 \(D=q^m\mid Q\) 时成立。要表述任意 \(D\mid Q\)，取 \(D_0=q^{\lfloor\log_qD\rfloor}\)，则 \(D_0\mid D<qD_0\)、\(\Pi_D=\Pi_D\Pi_{D_0}\)，再用 \(\Pi_D\) 作为物理平移平均的 \(L^\infty\) 收缩即可。建议给 Farey 截断函数 \(\chi\) 明写偶性，以固定 Poisson 的符号约定。另复算 \(q=2,3,4,8\) 的高尾能量恒等式，最大误差 \(2.3\times10^{-16}\)。对 \(q=4,Q=64,D=8\)、固定偶 \(N=412\,316\,860\,416\) 的 13 个真实双 CRT 点，嵌套投影及原相位有符号重构的最大误差分别低于 \(4.2\times10^{-17}\) 与 \(1.1\times10^{-17}\)。未修改 TeX。
