# 固定 \(N\) 的 CRT 色散与真实数字频率

2026-12-01。对真实倒换的固定筛权，可精确削去一个条件主项，再保留 Poisson 相位中的真实 CRT 逆元。互素内因子上的中心化会消除可明确写出的对偶频率，但绝对频率行在剩余频率上仍可达到原来的量级。Fibonacci 有理字符、真实 \(u_N\) 的差分在这些频率上均有非零系数。另有一个与数字权无关的正对角下界，说明在较密的外层进程直接做 VdC 并不能减小所需的进位尺度。 [固定因子筛权](陈氏固定因子权能量.md) · [平衡窗的频率接口](平衡窗检验.md)

## 1．固定筛权的内因子中心化

设 \(x=AB\)，\(p\sim A,m\sim B\)，\(I\subset[1,N-1]\) 为同一个产品区间，各模共用两个有界系数和频率。权由实际的等式 \(\lambda(d)=\sum_{oi=d}\omega(o,i)\) 给出。只考虑 \((o,i)=1\)、\((oi,N)=1\) 的支撑，且 \(|\omega(o,i)|\le\tau(oi)^C\)。在 \(pm\equiv N\bmod o\) 上，把内因子的指标替为
\[
 T_{i,p}(m)=\mathbf1_{\{pm\equiv N\bmod i\}}
    -\frac{\mathbf1_{\{(pm,i)=1\}}}{\varphi(i)}.
 \tag{1}
\]
**命题。** 假定 (F)、\(A\ge x^\mu\)、\(D_o\le A^{1-\epsilon}\)、\(B\ge A^{1+\epsilon}D_o^3\) 且 \(D_i\le x^C\)（固定 \(\mu,\epsilon>0\)）。把固定权的数字和改用 (1)，两者之差为 \(O(x^{1-c})\)。不需要 \(D_i\) 在旧的带模能量范围内。

固定 \(i\) 后，减去的主项仅在两个算术系数上分别加上 \((p,i)=1\) 和 \((m,i)=1\)。以外模 \(o\) 套用 v0.6 的带模 Type II 绝对模数和。系数 \(\omega(o,i)\) 用 \(\tau(o)^C\tau(i)^C\) 控制，故对 \(i\) 只需付
\[
 \sum_{i\le D_i}\frac{\tau(i)^C}{\varphi(i)}
      \ll_C(\log(2D_i))^{C_1}.
\]
最后一个界可用 \(i/\varphi(i)\le\tau(i)\) 后按 Euler 乘积求和。该证明保留实际 \(N\) 与 \(I\)，也允许原分支 Fourier 分离后每个固定的算术系数和。取 \(o=1,i=d\) 时，不需要额外的因子性，因而同样适用于原始 Rosser 半和的真实 \(d=qd'\) 权。在这一情形主项只需无模的正幂分离 Type II，剩余的是全模中心化相关。 [v0.6 带模与无模估计](../ostrowski_carry_spectral_gap.tex)

## 2．实际逆元、零模及两种 VdC 次序

第一次 Schwarz 固定 \((o,m)\) 后，短腿必须满足 \(p\equiv p'\bmod o\) 且分别为相应模的单位。令 \(g=(i,i')\)、\(v=o[i,i']\)。记
\[
 a_o=N\overline p\bmod o,\qquad
 a_i=N\overline p\bmod i,\qquad
 a_{i'}=N\overline{p'}\bmod i'.
\]
对两腿都为内模单位的项，展开后的周期权为
\[
 W(m)=\mathbf1_{\{m\equiv a_o\bmod o\}}\,
                  T_{i,p}(m)\overline{T_{i',p'}(m)} .
\]
用 \(\widehat W(k)=v^{-1}\sum_{m\bmod v}W(m)e(-km/v)\)。直接 CRT 计数给出
\[
 \widehat W(0)=\frac{1}{v}
 \left(\mathbf1_{\{p\equiv p'\bmod g\}}-\frac1{\varphi(g)}\right).
 \tag{2}
\]
证明是展开两个中心化项。两原始类交于一个模 \(v\) 的类，当且仅当 \(p\equiv p'\bmod g\)。任一原始类和另一边单位密度的交叉平均均为 \(1/(v\varphi(g))\)，用到单位从模 \(i'\) 到模 \(g\) 的满射。两单位密度的平均相同，由 \(\varphi(i)\varphi(i')=\varphi(g)\varphi([i,i'])\)。

若 \(g=1\)，完整符号可以分解。令 \(u_b=\overline{v/b}\bmod b\) 对 \(b=o,i,i'\) 取，令 \(c_b(k)\) 为 Ramanujan 和。\(o=1\) 时外层相位取 1。则
\[
 v\widehat W(k)=e(-k a_o u_o/o)
 \left(e(-k a_i u_i/i)-\frac{c_i(k)}{\varphi(i)}\right)
 \left(e(-k a_{i'} u_{i'}/i')-\frac{c_{i'}(k)}{\varphi(i')}\right).
 \tag{3}
\]
每个中间逆元均包含对应的实际短变量。若 \(i\mid k\) 或 \(i'\mid k\)，式 (3) 为零。若 \(i,i'\) 是不同奇素数，则对于全部其余 \(k\)，
\[
 1/4\le |v\widehat W(k)|\le4 .
 \tag{4}
\]
因为在非零素数频率上 Ramanujan 和为 \(-1\)，每一括号的模至少 \(1-1/(i-1)\) 或 \(1-1/(i'-1)\)。

未中心化的两个原始类若兼容，只留下 \(m\equiv c\bmod v\)。设 \(i=ge,i'=ge'\)、\(p'-p=ogt\) 且 \((pp',v)=1\)。其 Poisson 相位可精确写成
\[
 e(kc/v)=e(kN\overline p/v)\,
         e(-kNt\,\overline{epp'}/e')
 =e(-kN\overline v/p)\,e(kN/(pv))\,
         e(-kNt\,\overline{epp'}/e').
 \tag{5}
\]
第一式由 \(c=N\bar p+og e\,u\) 代入第二条同余，得到 \(u\equiv-Nt\,\overline{epp'}\bmod e'\)。第二式是普通逆元互反。若缺少交叉单位条件，应直接保留各原模的 CRT 表达，而不使用 (5)。

**沿共同步长 \(v\) 的 VdC。** 位移 \(hv\) 固定周期权，把其在四线相关中的乘子变为 \(|W(m)|^2\)。原来已删除的零模重新出现。当 \(g=1\) 时，其精确值为
\[
 \widehat{|W|^2}(0)
   =\frac{(1-1/\varphi(i))(1-1/\varphi(i'))}{v}.
 \tag{6}
\]
这是各内模上 \(\mathbb E|T_{i,p}|^2=(1-1/\varphi(i))/i\) 的乘积。故不能把中心化的零模消失直接带进该四线二次化。

**沿较密步长 \(o\) 的 VdC。** 取 \(g=1\)、\(\varphi(i),\varphi(i')\ge2\)、\(1\le R\le B/o\)。在完整的 \(B\)-长采样区间内，真实数字读数都合法，且 \(B\gg v\)。在 \(o\) 的固定类上，\(W g_N(pm)\overline{g_N(p'm)}\) 的绝对平方总量为 \(\asymp B/v\)，因为数字权单位模，(6) 又给出周期平均。标准 VdC 的正对角项为 \(\asymp(B/oR)(B/v)\)，其中 \(R\) 是该较密进程的位移数。相对于自然归一 \((B/v)^2\)，这一项为 \(\asymp ii'/R\)。仅靠把进程步长换为 \(o\) 要得幂次小量，需要 \(R\gg ii'x^\eta\)，此时所用 carry 位移的尺度 \(AoR\) 已回到 \(\gg Avx^\eta\)。这个数量下界使用真正的数字振幅与真实 CRT 类，限制的是该 VdC 对角估计。它不提供原有符号线性和的下界。

## 3．Poisson 公式和仍存在的绝对行

固定非负非零 \(\psi\in C_c^\infty((1,2))\)，令 \(T=B/v\)。对整数 \(h=p\ell-p'\ell'\)，定义归一化核
\[
 {\cal K}_{p,p'}(h)=\frac vB\sum_{m\in\mathbb Z}
 \psi(m/B)W(m)e(h\alpha m).
\]
展开周期权后逐项 Poisson，得到准确公式
\[
 {\cal K}_{p,p'}(h)
 =\sum_{k\in\mathbb Z}v\widehat W(-k)\,
       \widehat\psi\bigl(T(k-vh\alpha)\bigr),
 \qquad
 \widehat\psi(y)=\int_{\mathbb R}\psi(t)e(-yt)\,dt .
 \tag{7}
\]
若 \(W\) 为单一 CRT 类，其符号即 (5)，没有把实际逆元取绝对值。要点是平滑振幅约束 \(k-vh\alpha\)，相位仍用 \(k\)，不可将 \(k\) 换成偏离最近整数的量。常用的不带数字 Poisson 短截断以 \(k=0\) 为中心。在这里，除 \(h=0\) 的情形外，统一的振幅窗中心必须随 \(vh\alpha\) 改变。 [Maynard，Lemma 6.3 与 Proposition 6.8](https://arxiv.org/html/2006.07088#S6)

**行下界。** 设 \(\alpha\) 部分商有界。令 \(i,i'\) 为不同奇素数，\((o,ii')=1\)，\(N\) 为任意固定且 \((N,v)=1\) 的目标。取 \(A\) 大，\(100A\le L\le A^{C_2}\)，并假定 \(B/v\) 足够大、\(AL\ge C_{\alpha,\psi}B\)，其中固定常数 \(C_{\alpha,\psi}\) 取足够大。设 \(\mathcal P\) 是同一允许外模类的素数集合，\(\mathcal P\subset[A,2A)\) 并与 \(v\) 互素。对每个固定 \(p\in\mathcal P\)，至少有一个 \(1\le\ell\le L\)，使至少
\[
 \gg_{\alpha,\psi,C_2}
     (|\mathcal P|-1)\frac{Lv}{B}
 \tag{8}
\]
个不同的乘积频率 \(n'=p'\ell'\)（\(p'\in\mathcal P\setminus\{p\}\)、\(1\le\ell'\le L\)）有 \(|{\cal K}_{p,p'}(p\ell-n')|\gg_\psi1\)。

取 \(a>0\) 小使 \(|\widehat\psi(y)|\gg_\psi1\) 在 \(|y|\le a\)。当 \(h\alpha\bmod1\) 距某个 \(b/v\) 不超过 \(a/B\)，其中 \(i\nmid b,i'\nmid b\)，(7) 的最近项由 (4) 下界，其余项 \(O_M(T^{-M})\)，所以该核下界成立。许可的 \(b\bmod v\) 有 \(\varphi(i)\varphi(i')o\asymp v\) 个，圆周小区间两两不交。取 \(H=\lfloor AL/8\rfloor\)。有界部分商保证 \(\{h\alpha:1\le h\le H\}\) 在每个长 \(\gg_\alpha 1/H\) 的圆周区间内有 \(\gg_\alpha H\) 乘该长度个点。可以选 \(q_j\asymp_\alpha H,\ q_j\le H\)，只对这段收敛分母格点近似证明。故以上许可区间总计 \(\gg ALv/B\) 个整数 \(h\)。

对每个这样 \(h\) 和每个 \(p'\ne p\)，在 \([L/4,3L/8]\) 里取 \(\ell\equiv\overline p h\bmod p'\)。有 \(\gg L/A\) 个选择，且 \(\ell'=(p\ell-h)/p'\) 为正整数并在 \([1,L]\) 内。先对 \(h,p'\) 累计，再对 \(\ell\) 平均，得到至少一个行有所称数量的成对选择。最后 \(n'\le2AL\) 且 \(L\le A^{C_2}\)，所以同一 \(n'\) 的不同素因子 \(p'\in[A,2A)\) 至多 \(O_{C_2}(1)\) 个。即得 (8)。

因此在 \(o=1\) 并取完整短素数支撑时，仍有 \(\gg ALv/(B\log A)\) 个不同乘积频率落入一个绝对行。近共振分布在不同的存活 Poisson 剩余类中。只删去 \(i\mid k\) 或 \(i'\mid k\) 的模态、再作绝对值行估计，不能在此频率框架取得幂次改进。 [所用采样行在旧能量中的位置](陈氏固定因子权能量.md)

## 4．Fibonacci 真实反射下的全非零谱

令 \(\alpha=(\sqrt5-1)/2\)，字符对固定、有理且非平凡，并采用现有 (F) 或全目标 \(U^3\)。固定任意实际 \(N\)，令 \(u_N=\{(N+2)\alpha\}\)。对充分大的低位截断 \(Q=q_j\)，\(f_{j,u_N}\) 非常数，且截断阈值可对 \(N\) 一致。对任意非零整数 \(s\) 与整数平移 \(a\)，定义
\[
 A(t)=f_{j,u_N}(t+a\alpha+s\alpha)
                 \overline{f_{j,u_N}(t+a\alpha)} .
\]
则对每个 \(\ell\in\mathbb Z\setminus\{0\}\) 有
\[
 \widehat A(\ell)\ne0 . \tag{9}
\]
如果 \(A\) 几乎处处常值，\(|f|=1\) 使 \(f(t+s\alpha)\) 为 \(f(t)\) 乘同一常相位。非空有限跳点集于是要在无理平移下不变，矛盾。所有低位端点为整数倍 \(\alpha\)，真实 \(u_N\) 与两个平移也全是这一轨道上的点，故 \(A\) 的实际跳点为有限个 \(r\alpha\)。跳差是单位根之差，属于代数数域。分布导数给
\[
 2\pi i\ell\,\widehat A(\ell)
     =\sum_{r} \Delta_r e(-\ell r\alpha).
\]
右侧为非零 Laurent 多项式作用于 \(e(-\ell\alpha)\)。Gelfond–Schneider 定理（取 \((-1)^{-2\ell\alpha}\)，分支 \(\log(-1)=i\pi\)）给这一自变量超越，故 (9) 成立。若用平方 Fejér 核卷积，以偶数 \(L\) 取相应核，则 \(0<|\ell|\le L\) 的乘子严格为正，保留全部这些非零系数。 [Gelfond 1934 原文](https://www.mathnet.ru/php/archive.phtml?jrnid=im&option_lang=eng&paperid=4924&wshow=paper) · [全目标 \(U^3\)](全目标反射立方字典.md) · [真实端点与卷积](平衡窗检验.md)

将 \(s\) 取为真实 VdC 位移 \(rpv\) 即可覆盖 (8) 两腿的实际频率。故这些 Poisson 行不能靠真实数字 Fourier 系数的精确零集合被删去。这里没有证明各系数的大小下界，\(\widehat A\) 与 (3)、(5) 的相位仍可能提供相消。后续若调用 Kloosterman 或大筛，应直接控制受 \(k\simeq v(p\ell-p'\ell')\alpha\) 限制的联合系数。 [Lichtman，Poisson 与增长目标类的谱输入](https://arxiv.org/html/2309.08522)

## 5．轻量复算

固定 \(N=58,o=7\)。取 \(i=3,i'=5,p=11,p'=53\)，按模 \(v=105\) 直接遍历。把 \(W\) 乘 8 后，全周期整数和为 0，平方和为 24，因此 (6) 给 \(\widehat{|W|^2}(0)=1/280\)。49 个满足 \(3\mid k\) 或 \(5\mid k\) 的 Fourier 槽与 (3) 的零槽一致。再取 \(i=15,i'=33,p=13\)，分别取 \(p'=83,97\)，则 \(g=3,v=1155\)。把 \(W\) 乘 160 后的两周期整数和分别为 \(-80,+80\)，对应 (2) 的不兼容和兼容情形。这些复算使用原 CRT 逆元及同一 \(N\)，解析行下界和全非零谱另由上文证明。
