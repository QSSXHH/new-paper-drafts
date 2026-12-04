# v140 · 第 04 篇 r=g=1，共享素数右模的精确分拆

时区 Europe/London，2026-12-04。接 [v139 单完成](v139_triple_signed_moduli.md)。
本轮证明两段覆盖全部自然频带的严格子项界。剩余的是指定光滑权下的跨模秩二平均。

## 1. 物理输入和共享素数尺度

令 \(N=\sqrt K\)，\(K^{h_0}\le H\le K^{1/100}\)，\(W=KH\)。固定数字底素数 \(p\in\{2,3\}\)，并令 \(C\asymp N^3/H\) 为 v139 分离项中的实际整 \(p\) 幂。右系数 \(\beta_q\ll_\epsilon K^\epsilon\) 定义在实际两个素数之积 \(q\asymp K\) 上。以下的 \(s,u,v\asymp N\) 是彼此不同的真实素数，\(q=su,\ q'=sv\)，\(\mathcal L=suv\)。主长的 \(b,b'\) 在固定紧支撑 \(b,b'\asymp N\) 上，原单位条件为 \((b,su)=(b',sv)=1\)。

物理第三腿仍使用
\[
 \lambda(w)=\sum_{id\nu=w}A(i/N)D(d/H)e(\omega d)T(\nu/N)
                  \bigl(1_{p\mid\nu}-1/p\bigr).
\]
沿用 v139 先固定一个分离项的约定。原标量为 \(\sum_w\lambda(w)\sum_q\beta_q H_q(w)\)，用 \(\|\lambda\|_2^2\ll_\epsilon WK^\epsilon\) 以及正、偶的 Schwartz 主窗 \(\Psi\) 转成 Gram 上界。这里未把 \(C\) 换成平均相位，也未将第三腿改为无符号权。

用 \(e_q(x)=e^{2\pi i x/q}\)，
\[
 F_q(k)=1_{(k,q)=1}\sum_{(b,q)=1}\eta(b/N)e_q(C\overline{kb}),\qquad
 H_q(w)=q^{-1/2}\sum_{k\bmod q} F_q(k)e_q(kw).
\]
对共享素数的一个有序右模对，Poisson 精确给出
\[
 \sum_w\Psi(w/W)H_{su}(w)\overline{H_{sv}(w)}
 =\frac{W}{\sqrt{su\cdot sv}}\sum_{m\in\mathbb Z}
 \widehat\Psi(m W/\mathcal L)T_m,\tag{1}
\]
\[
 T_m=\sum_{\substack{k\bmod su,\ \ell\bmod sv\\ vk-u\ell\equiv m\;(\bmod\mathcal L)}}
 F_{su}(k)\overline{F_{sv}(\ell)}.
\]
\(m=0\) 或 \((m,uv)>1\) 时没有单位解。用 \(|T_m|\ll N^3\) 与 Schwartz 尾，对任意固定 \(0<\epsilon_0<h_0\)，可忽略 \(|m|>(N/H)K^{\epsilon_0}\) 到任意次幂，剩余所有非零 \(m\) 都是模 \(suv\) 单位。估计求和时直接用 \(\sum_m|\widehat\Psi(mW/\mathcal L)|\ll N/H\)，所以截断本身无需损失。旧 Cauchy–Parseval 逐 \(T_m\) 给 \(sN\ll N^2\)，全共享族的上界为 \(O_\epsilon(K^{3+\epsilon})\)，目标是 \(K^{3+\epsilon}/H\)。

## 2. CRT 完整公式

固定 \(b,b'\)。两排他的素数频率为 \(k\equiv m\bar v\pmod u\)，\(\ell\equiv-m\bar u\pmod v\)。其相位之积为 \(e_u(Cv\overline{smb})e_v(Cu\overline{smb'})\)。在共享素数 \(s\) 上写 \(k=mt/v,\ \ell=m(t-1)/u\)，并在 \(\mathbb F_s\) 令 \(A=Cv/(umb)\)，\(B=Cu/(vmb')\)。保留 \(t\ne0,1\) 的精确有限和为
\[
 \sum_{t\ne0,1} e_s(A/t-B/(t-1))
   = e_s(A+B) S_s(1,AB)-1,\qquad AB=C^2/(m^2bb'),\tag{2}
\]
其中 \(S_s(a,b)=\sum_{x\bmod s}^{*}e_s(ax+b/x)\)。证明是 \(z=t/(t-1)\) 把相位写成 \(A+B-A/z-Bz\)，补上被排除的 \(z=1\)，再将 \(-Bz\) 作新变量。被补项在原总相位的值恰为 \(1\)。

把 \(e_s(A+B)\) 各自放回另外两个 CRT 局部：
\[
\begin{split}
 T_m={}&\sum_{\substack{(b,su)=1\\(b',sv)=1}}\eta(b/N)\overline{\eta(b'/N)}
 \bigl[
 e_{su}(Cv\overline{mb})e_{sv}(Cu\overline{mb'})
       S_s(1,C^2\overline{m^2bb'})\\
 &\hspace{45mm}-e_u(Cv\overline{smb})e_v(Cu\overline{smb'})\bigr].
 \tag{3}
\end{split}
\]
三处倒数均按对应的模解释，\(m^2bb'\) 在 Kloosterman 项中的逆元按 \(s\) 取。两侧排他相位都是正号。Kloosterman 参数与 \(u,v\) 无关，两个排他相位内仍有真实的 \(u,v\)。

## 3. 全自然窗内的两项节省

补项因子化为两个单逆元和，分别模 \(u,v\)。每个素数与 \(b\) 长度同阶，完成后 Fourier 一范有界，完整和由 Weil 界控制于 \(O(\sqrt N)\)。额外单位限制去掉的 \(s\mid b\) 或 \(s\mid b'\) 只有 \(O(1)\) 项。每个 \(T_m\) 的该段为 \(O(N)\)。加回右系数、\(O(N^3)\) 个三素数有序组、\(O(N/H)\) 的 Schwartz 质量和 \(W/\sqrt{qq'}\asymp H\)，整段
\[
             O_\epsilon(N^5K^\epsilon).\tag{4}
\]
相对目标 \(N^6/H\) 节省 \(H/N\le K^{-49/100}\)。

所有 \(v\mid b\) **或** \(u\mid b'\) 的项有另一个完整估计。先取 \(v\mid b\) 的一侧，在 (1) 中用 \(F_{su}^{(v)}(k)\) 表示这一截取。固定 \(k\bmod u\)，在 \(s\) 上对 \(\bar k\) 重排后，Parseval 与 \(b\asymp N\) 给
\[
 \sum_{\substack{k\bmod s\\ k\ne0}}|F_{su}^{(v)}(k)|^2\ll s,\qquad
 \sum_{\substack{\ell\bmod s\\ \ell\ne0}}|F_{sv}(\ell)|^2\ll sN.
\]
第一式只含 \(O(1)\) 个 \(v\) 的倍数，第二式每个模 \(s\) 的 \(b'\) 余类有至多 \(O(1)\) 个代表。\(k\mapsto\ell\) 是模 \(s\) 仿射置换；两处单位限制只删指数。故 \(T_m\) 的此截取 \(\ll s\sqrt N\)。同样处理 \(u\mid b'\)，重叠项用同一估计，得到总界
\[
             O_\epsilon(N^{11/2}K^\epsilon).\tag{5}
\]
相对目标节省 \(H/\sqrt N\le K^{-6/25}\)。截去任一侧的交叉倍数时，(3) 的补项界依旧成立，一边 \(O(1)\)，另一边仍 \(O(\sqrt N)\)。由此可同时剔除完整补项与所有交叉可除项。

秩二项还可除去窄比值族。在每个 \(s\) 上允许 \(\overline b b'\bmod s\) 落入任意给定的 \(R\) 个余类，包括平方对角的 \(R=1\)。每个 \(b\) 有 \(O(R)\) 个 \(b'\)，Weil 逐对给 \(O(\sqrt s)\)，故整个该族 \(\ll_\epsilon N^{11/2}R K^\epsilon\)。若 \(R\le N^{1/2-\delta}/H\)，相对目标有 \(N^{-\delta}\) 的节省。

## 4. 只用共享素数的两侧范数会饱和

固定 \(s,u,v,m\) 并在局部写 \(\xi=\bar b,\ \zeta=\bar b'\) 为模 \(s\) 的倒数。令
\[
 {\cal M}(\xi,\zeta)=
 \sum_{\substack{x\bmod s\\x(vx-m)\ne0}}
       e_s\bigl(\xi a_x-\zeta d_x\bigr),
 \quad a_x=C/(ux),\quad d_x=Cu/(v(vx-m)).
\]
\(x\mapsto a_x\) 与 \(x\mapsto d_x\) 都是单射。若 \(U_{\xi,a}=s^{-1/2}e_s(\xi a)\)，则 \({\cal M}=sUPU^*\)，其中 \(P=\sum_x e_{a_x}e_{d_x}^*\) 是秩 \(s-2\) 的部分置换。于是 \({\cal M}\) 在维数 \(s-2\) 的初始子空间上把范数恰放大 \(s\)。先限制输入的零坐标、再限制输出的零坐标，至多各损一维。限制到单位行列后仍有维数 \(\ge s-4\) 的伸缩子空间。删掉常数补项只涉及秩一矩阵；再取输入之和为零，余下的秩二核在维数 \(\ge s-5\) 的子空间仍伸缩 \(s\)。

因此仅凭固定 \(s\) 的局部算子范数和两侧 \(\ell^2\) 范数，不能得到 \(H^{-1}\) 所需的因子。这个结论适用于只使用两侧范数的估计。实际光滑 \(\eta\) 和两个排他相位的相干性是剩余工作的输入。

## 5. 可回原标量的开放量与文献接口

令 \(\mathcal K_m(s,u,v)\) 为 (3) 的秩二项，将 \(b,b'\) 限制为 \((bb',suv)=1\)。余下的精确预算为
\[
 \left|\sum_{s,u,v}
   \beta_{su}\overline{\beta_{sv}}\frac{N^2}{\sqrt{su\cdot sv}}
   \sum_{|m|\ll (N/H)K^{\epsilon_0}}
   \widehat\Psi(mW/(suv))\,\mathcal K_m(s,u,v)\right|
 \ll_\epsilon \frac{N^{6}K^\epsilon}{H^2}.\tag{6}
\]
外乘 \(H\) 才是原 Gram 能量。若 (6) 右侧再乘 \(K^{-\delta}\)，可得到共享族的固定幂节省。宽窗下的自然 \(m\) 长仅 \(N/H\)。互素右模的中心项是 v139 式 (8)，与 (6) 是两个独立输入。

Grimmelt–Merikoski 的共享模相关对固定线性变量用同一尺度的局部 Kloosterman sum，并额外有一个与 \(s,u,v\) 互素的共同差分因子 \(r\)。其 Lemma 2.4 中差分估计的一个尺度是 \(L^{1/2}s^{1/4}U^{1/2}\)。把这里的 \(s,U\) 都取为 \(N\)，要优于长度 \(L\) 需 \(L\gg N^{3/2}\)。当前 \(m\) 长为 \(N/H\)，而变换后的 \(m^{-2}\) 核还保留两个排他分式相位。引入 \(r=s\) 违反原差分的互素量词。 [Grimmelt–Merikoski，Lemma 2.4、Proposition 3.1](https://arxiv.org/pdf/2508.17979#page=7)

Blomer–Pascadi 的固定素数模区间定理使用两个约 \(\sqrt{s}\) 的区间。这里 \(b,b'\) 都在 \(s\) 量级，来自 \(u,v\) 的不同倒数相位无法由固定 \(s\) 的区间指示替代；§4 给出只用局部范数的精确限制。 [Blomer–Pascadi，Theorem 1.1](https://arxiv.org/html/2607.24311v1#S1.Thmtheoremx1)

## 6. 换席复算

    python -E -s -B -X utf8 研究接手/二读/v140_triple_shared_prime.py

脚本逐项比较有限根单位多项式，核对局部变量代换、排他相位符号、负 \(m\)、三处单位限制、共享素数整除 \(m\) 的 Ramanujan 情况及相对目标的有理指数。有限核算验证变换与参数；渐近界见 §3，所缺跨模平均是 (6)。第 04 篇现有 \(2/3\) 界的范围与条件照旧。