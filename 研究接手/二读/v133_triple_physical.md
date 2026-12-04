# v133 三自由腿的固定商类与物理移位

2026-12-04 UTC。承接第 04 篇的四阶 Heath–Brown 剩余盒。固定低商类的平均可精确写成**近全尺度 \(p\) 幂处的平滑三因子移位相关**。物理 Poisson 的零频和可扣普通有理模型逐移位等同，误差对商类一致。同时在平均后新出现的乘子 \(P/(pB_*)\) 上，控制了整个 \(0<|\nu d|\le K^{1/12}\) 谱段。在准等长盒，这是原频率坐标远超 v132 小分子范围的一族。第 04 篇任意低位权的 \(2/3\) 上界尚未推进。 [v130 自由腿归并](./v130_triple_balanced.md) [v131 固定商类接口](./v131_triple_residual.md) [v132 商类筛选](./v132_triple_ratio.md)

## 1. 固定商类的精确物理展开

底为固定 \(p\) 幂，\(p=2,3\)。取底幂 \(P\asymp Z\)，\(D\mid P\)，\(Y=P/D=B_*C_*\)，均为底幂，记 \(Q=P/B_*=DC_*\)。从 \(P\) 的常数取值保证下面的产品支集满足 \(0<uabc<P/8\)。三条自由腿尺度 \(M_i\)，\(L=M_1M_2M_3\asymp Z/u\)，\(M=M_1M_2\)，且 \((u,p)=1\)。先取分离的固定光滑盒权
\[
 W(a,b,c)=A_1(a)A_2(b)\psi(c/M_3),\qquad
 w_m=\sum_{\substack{abc=m\\p\nmid abc}}W(a,b,c).
\]
各腿支集在固定正数倍尺度之间，导数在各自尺度上有界。记 \(b_{um}=w_m\)，其它系数为零。令 \(T_\alpha(k)=\sum_m w_m e(um(\alpha+k/P))\)，\(E_j(T_\alpha)=D^{-1}\sum_{\ell<D}|T_\alpha(j+\ell Y)|^2\)。每个固定 \(t\bmod B_*\)，包括 \(t=0\)，都精确满足
\[
 \frac1{C_*}\sum_{j\equiv t(B_*)}E_j(T_\alpha)
  =\frac1Q\sum_{k\equiv t(B_*)}|T_\alpha(k)|^2
  =\sum_{|h|\ll L/Q}e(uth/B_*+\alpha u Q h)\,C_h,\qquad
 C_h=\sum_{m-m'=Qh}w_m\overline{w_{m'}}. \tag{1}
\]
此处 \(j\) 在 \([0,Y)\)，\(k\) 在 \([0,P)\)。由几何和，物理差必须满足 \(u(m-m')\equiv0\bmod Q\)，故 \(Q\mid m-m'\)。\(h\) 的长度 \(L/Q\asymp B_*/u\)。式 (1) 是固定类等式，\(\alpha\) 可任意。

## 2. 每个物理移位的 Poisson 分解

写 \(x=ab,x'=a'b'\)，\(\gamma_x=\sum_{ab=x,\ p\nmid ab}A_1(a)A_2(b)\)。对 \(h\ne0\)，记 \(g=(x,x')\)，\(x=g v,x'=g v'\)，则 \(p\nmid gvv'\)、\((v,v')=1\)，且 \(g\mid h\)。置 \(d=h/g\)、\(K=M/g\)，并记
\[
 F_{x,x',h}(s)=\psi(s/M_3)\,
       \overline{\psi((x s-Qh)/(x'M_3))}.
\]
移位相关中的第三腿要求 \(c\equiv Qd\overline v\bmod v'\)。由于 \(p\mid Q\)，\(c,c'\) 同为 \(p\) 单位或同为非单位。对 \(c\) 作 Poisson，有精确恒等式
\[
 \sum_{\substack{c\equiv Qd\bar v(v')\\p\nmid c}}F_{x,x',h}(c)
 =\frac1{v'}\sum_{\nu\in\mathbb Z}
       \Big(1_{p\mid\nu}-\tfrac1p\Big)
       \widehat F_{x,x',h}\!\left(\tfrac{\nu}{p v'}\right)
       e_{v'}\!\left(\tfrac Qp\,d\nu\,\overline v\right). \tag{2}
\]
Fourier 约定 \(\widehat F(y)=\int F(s)e(-ys)\,ds\)，\(e_v(a)=e(a/v)\)。先用步长 \(v'\)，再用步长 \(p v'\) 删去 \(p\mid c\)。第二个格类起点可取 \(p\cdot(Qd\bar v\bar p\bmod v')\)，故同一符号也适用于 \(v'=1\)。令 \(\mathsf M_h,\mathsf N_h\) 分别为用 \(\gamma_x\bar\gamma_{x'}\) 加权后的零频与非零频。于是 \(C_h=\mathsf M_h+\mathsf N_h\)。

定义 \(\delta_p=1-1/p\) 及归一乘积密度
\[
 \rho(q)=\frac{\#\{a,b\bmod q:q\mid ab\}}{q^2},\qquad
 \rho(\ell^k)=\ell^{-k}\big(k+1-k/\ell\big)
\]
（\(\ell\) 为素数），则 \(\rho\) 乘性且 \(\rho(q)\le\tau(q)/q\)。记连续产品权
\[
 \mathcal W(m)=\int W(a,b,m/(ab))\,\frac{da\,db}{ab},
 \qquad I_h=\int\mathcal W(m)\overline{\mathcal W(m-Qh)}\,dm.
\]
若 \(T_0\ge1\) 且 \(pB_*T_0\le Z^{-c}\min(M_1,M_2)\) 有固定 \(c>0\)，零频一致为
\[
 \mathsf M_h
  =\delta_p^5 I_h
     \sum_{\substack{g\mid |h|\\p\nmid g}}g
         \sum_{\substack{r\ge1\\p\nmid r}}\mu(r)\rho(gr)^2
       +O_\epsilon(L T_0^{-1}Z^\epsilon),\qquad h\ne0. \tag{3}
\]
证明把 \((v,v')=1\) 展成 \(r\mid v,v'\) 上的 \(\mu(r)\)。零频核因子 \(\delta_p/v'\) 写为 \(\delta_p g/x'\)。当 \(r>T_0\)，用 \(|\gamma_x|\ll Z^\epsilon\) 以及每一腿有 \(O(M/(gr))\) 个 \(x\asymp M\) 的 \(gr\) 倍数，总尾至多 \(\sum_{g\mid |h|} (L/g)Z^\epsilon/T_0\)。当 \(r\le T_0\)，对 \(a,b,a',b'\) 按模 \(pgr\) 分剩余类作 Poisson。由于 \(g\mid h\)、\(|h|\ll B_*/u\)，该模在四个腿尺度下有统一固定幂余量。四腿的零频密度为 \(\delta_p^4\rho(gr)^2\)，其余频率任意幂小。联合积分先令 \(m=xc\)，并用 \(1/x'\) 的 Jacobian 得 \(I_h\)。用 \(\rho(q)\le\tau(q)/q\) 将主项再补到所有 \(r\)，得到同一误差。奇偶或三进制单位因子恰为 \(\delta_p^5\)，两条移位后的第三腿在模 \(p\) 共享一个单位条件。

光滑乘积截断可加入 \(W\)；(1)–(3) 中把第三腿的平滑核随 \(a,b,a',b'\) 保留即可。对第 4 节则先在尺度化盒上做平滑多 Fourier 分解，权的分离一范有界并具有任意阶衰减。硬截断按 v130 留相对 \(Z^{-b_0}\) 的过渡带，原三重和误差 \(\ll L(Z^{-b_0}+\min M_i^{-1})\)。由光滑过渡带产生的导数损失可用任意小的额外固定幂吸收，须先固定各窗口余量再选 \(b_0\)。

## 3. 与可扣普通有理模型逐移位配对

定义 \(\mathcal I(\beta)=\int \mathcal W(s)e(\beta s)\,ds\)，以及其周期化 \(J(\beta)=\sum_{\ell\in\mathbb Z}\mathcal I(\beta+\ell)\)。对 \(q\le R\)、\(p\nmid q\)，在有效变量 \(u(\alpha+k/P)\) 的本原中心 \(a/q\) 用系数 \(\delta_p^3\rho(q)\)，并在本原中心 \(a/(pq)\) 用系数 \(-\delta_p^3\rho(q)/(p-1)\)，以 \(J\) 为形状。两族的和记 \(T_\alpha^*\)。这些系数是完全剩余类平均。模 \(q\) 先平均第三腿给 \(q\mid ab\)；模 \(p\) 平均单位乘积给 \(-1/(p-1)\)；更高 \(p\) 幂的单位主项为零。

其 \(P\) 格点逆系数（除开 \(e(\alpha um)\)）恰为
\[
 b^*_{um}
   =\delta_p^2 1_{p\nmid m}\mathcal W(m)
          \sum_{\substack{q\le R\\p\nmid q}}\rho(q)c_q(m).
 \tag{4}
\]
周期化 Fourier 系数是 \(\mathcal W(m)\)，本原中心合并为 Ramanujan 和。\(1-c_p(m)/(p-1)=\delta_p^{-1}1_{p\nmid m}\)。支集与 \(p\nmid u\) 保证没有物理格点混叠。

令 \(C_h^*\) 为 (4) 的物理移位相关。如果 \(R^2\le LZ^{-c}\)，对 \(m\bmod p[q_1,q_2]\) 作一次光滑 Poisson。Ramanujan 正交给均值
\[
 \mathbb E_{m\bmod p[q_1,q_2]}
    1_{p\nmid m}c_{q_1}(m)c_{q_2}(m-Qh)
   =\delta_p\, 1_{q_1=q_2}\, c_{q_1}(Qh).
\]
因此
\[
 C_h^*=\delta_p^5 I_h
    \sum_{\substack{q\le R\\p\nmid q}}\rho(q)^2 c_q(Qh)
       +O_A(Z^{-A}). \tag{5}
\]
当 \(h\ne0\)，\(Q\) 为 \(p\) 幂，将 \(c_q(Qh)=\sum_{g\mid(q,h)}g\mu(q/g)\) 代入，便得到 (3) 中同一绝对收敛级数的 \(q\le R\) 部分。若 \(R\gg B_*\)，余项 \(\ll_\epsilon R^{-1}Z^\epsilon\)，由 \(g\mid h\)、\(g\le R\) 和 \(\sum_{r>R/g}g\,\rho(gr)^2\ll_\epsilon R^{-1+\epsilon}g^\epsilon\) 得到。\(h=0\) 不用绝对级数，用 \(C_0+C_0^*\ll LZ^\epsilon\)，其中 (4) 带权系数界来自
\(\sum_{q\le R}\rho(q)|c_q(m)|\ll Z^\epsilon\)，将绝对 Ramanujan 和用约数展开再对 \(q\) 求和即可。

最后，取一个固定 \(\omega>0\)，满足 \(R Z^\omega\le Z^{-c}\min_i M_i\)、\(R^2 Z^\omega\le LZ^{-c}\)。有效变量上宽 \(Z^\omega/L\) 的弧不相交，三腿单位剩余类 Poisson 表明弧内 \(T_\alpha=T_\alpha^*+O_A(Z^{-A})\)，在其余格点 \(T_\alpha^*=O_A(Z^{-A})\)。所以
\[
 |T_\alpha-T_\alpha^*|^2=|T_\alpha|^2-|T_\alpha^*|^2+O_A(Z^{-A}).
\]
映回物理频率，既约分母 \(q_{\rm phys}\le p uR\)，而振幅 \(\ll Z^{1+\epsilon}/q_{\rm phys}\) 且总在 \(Z\) 宽度单位上快速衰减。理由是有效 \(a/q_0\) 的前像分母 \(q_{\rm phys}\le u q_0\)，有效振幅 \(\ll LZ^\epsilon/q_0\)。故只要 \(p uR\le\sqrt P\)，v132 §1 的任意低位权估计可以扣掉此模型。光滑过渡的任意小固定幂损失同该处一并吸收。

综上，每个固定商类 \(t\) 的归一剩余均方满足
\[
 \overline E_t^{\,\rm rem}\ll_\epsilon LZ^\epsilon
 \left(1+\tfrac{B_*}{R}+\tfrac{B_*}{T_0}\right)
  +\left| \sum_{0<|h|\ll L/Q}
             e(uth/B_*+\alpha u Qh)\mathsf N_h\right| . \tag{6}
\]
所有给定 \(t\) 和任意 \(\alpha\) 均成立。可取 \(B_*\asymp Z^\beta\)，\(R=T_0\asymp Z^{2\beta}\)，在 v130 所有剩余盒 \(M_i\ge Z^\lambda\)、\(2/3<\theta<\theta_0<3/4\)、\(u\ll Z^{5\eta}\) 中选 \(0<\beta<\min(\lambda,1-\theta_0)/10\)，后取足够小的 \(\omega,\eta\)。这时 \(B_*\mid Y\) 可选，各主模型和尾项留有固定幂余量。

## 4. 非零频新增的完整谱段

对 (6) 中每个 \(g\) 层，将 \(h=gd\) 与 \(\nu\ne0\) 一起求和。物理条件约为 \(|d|\ll L/(gQ)\)、\(|\nu|\lesssim K/M_3\)，相位分式乘子为 \(\vartheta=Q/p\)。下面的整个频率族有统一幂节省
\[
       \vartheta\le K^{151/100},\qquad
                 0<|d\nu|\le K^{1/12}.
 \tag{7}
\]
具体界为 \(O_\epsilon((L/g)K^{-1/500}Z^\epsilon)\)，包含同一商类的所有符号和位移相位。\(F\) 依赖的无量纲变量为 \(v/K,v'/K,d/(L/(gQ)),\nu/(K/M_3)\)。将 \(v'^{-1}\widehat F(\nu/(p v'))\) 提取尺度因子 \(M_3/K\)，在四变量上作可和的平滑分离。\(d\) 处于固定紧支，\(\nu\) 超出自然尺度时各导数任意阶衰减，故对 \(\nu\) 的二进尺度分离可绝对求和。每个分离项中，关于 \(v,v'\) 的权各有二范 \(\ll K^{1/2}Z^\epsilon\)。固定正负号，将 \(a=|d\nu|\) 归并，分子系数点态 \(\ll\tau(a)\)，包括 \(e(utgd/B_*+\alpha u Qgd)\) 与 \(1_{p\mid\nu}-1/p\)，故二范 \(\ll A^{1/2}Z^\epsilon\)，其中 \(A=K^{1/12}\)。互素及 \(p\) 单位约束可直接放在分母权与互素求和中。

取 Selberg 参数 \(7/64\)，Pascadi Cor. 4.8 中括号乘 \(A\) 后，代 \(\vartheta=K^{151/100}\) 可得八个有理指数，最大为 \(-101/47400<-1/500\)。连同两分母长度计为 \(K^2\)，再乘 \(M_3/K\)，即 (7) 的断言。这个计算也覆盖较小的 \(\vartheta\) 和 \(A\)；将全部分子补零至上限即可。 [Pascadi Cor. 4.8](https://arxiv.org/pdf/2611.34917#page=43)

例如 \(M_i\asymp (Z/u)^{1/3}\)、\(B_*\asymp Z^{1/200}\) 时，所有可能的非零层 \(g\ll B_*/u\) 都有 \(K\gg Z^{2/3-1/200}u^{1/3}\)，且 \((2/3-1/200)(151/100)>1-1/200\)，故 \(\vartheta\le K^{151/100}\)。由 v132 §5 的原记法，短位移频率在固定商类筛选前带因子 \(C_*=Y/B_*\)。在该例且 \(D\le Z^{\theta_0}\) 时 \(C_*\gg Z^{1-\theta_0-1/200}\)，已超过旧上界 \(K^{1/10}\)。所以 (7) 覆盖的是固定商类平均后才出现的新范围。即使在该例，典型的 \(|d\nu|\) 仍达 \(K^2/Q\) 左右，\(\vartheta|d\nu|\asymp K^2\)，现有估计无法覆盖主体。

## 5. 接回数位和需补的量

对 (6) 的带符号物理非零频和，减去 (7) 后，目标是在各 \(t\) 上给 \(O(LZ^\epsilon)\)，也允许 v131 §1 数位预算能吸收的小幂损失。若完成这一条，得到 \((Z/\sqrt u)B_*^{-\kappa}Z^\epsilon\)，按 v130 参数先选 \(\beta\) 再选 \(\eta,\epsilon\) 即可小于逐 \(u\) 预算 \(Z/u\)。此接口保留真实三自由腿与任意指定的低位权。对全部 \(t\) 做普通 Parseval 给的是平均值，不能代替固定 \(t\) 的条件。

文献的主要差别如下。

- Walsh 给固定整数移位的 \(d_k,d_l\) 相关主项，误差的常数依赖移位。本轮的移位 \(Qh\) 近全尺度、因子有三段区间限制，而且需要一族同时达到小幂精度，因此该定理未给出 (6) 所需的余项。 [Walsh Thm. 1.1](https://arxiv.org/pdf/2610.40439v2#page=2)
- Pascadi 的证明中，前端项 \(\sqrt{|\vartheta|A}/K\) 与从反演中删除的实相位有关。在临界段 \(\vartheta A\asymp K^2\) 可考虑保留这一有界尺度的相位，再处理固定 \(p\) 幂乘子；首先须验证分辨率和后续谱权条件。即使删除这个前端项，Cor. 4.8 其余各项在主体 \(A\asymp K^{1/2+o(1)}\) 也不足以抵消归并成本 \(A\)。 [Pascadi Prop. 3.3，式 (3.14)–(3.16)](https://arxiv.org/pdf/2611.34917#page=17)

本轮未找到真实三自由腿在扣模后违反 (6) 所需均方的反例。主体 \(|d\nu|\asymp K^2/Q\) 的联合消去仍是待证量。

有限复算

    python -E -s -B -X utf8 研究接手/二读/v133_triple_physical.py

脚本用整数和有理数核对固定类平均、实际乘积碰撞、单位 Poisson 核符号、普通有理模型的逆系数与移位正交，以及 (7) 的八个指数。本轮通过 209 个固定类、8 个非零物理移位、61,947 个单位核、1,350 个逆系数、4,375 个移位正交周期和 232 个 Euler 重排的核对。有限恒等式核对与临界段的误差估计各自独立。
