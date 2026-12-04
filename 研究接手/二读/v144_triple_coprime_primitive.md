# v144 第 04 篇互素物理二范的全本原归约

2026-12-04，Europe/London。接 [v143 物理位移 Gram](v143_triple_physical_shared.md)。保留实际两自由素数右腿、\(a_d=pCd\)、\(p\nmid z\) 和同一固定真短商扣项。证明互素配对中任一侧非全本原 CRT 分量的完整二范节省，并给出仍可相干的全本原黑箱见证。

## 1. 带固定短商的真实中心差

\(N=\sqrt K\)，\(K^{h_0}\le H\le K^{1/100}=N^{1/50}\)。\(q=su\asymp N^2\)，\(s,u\asymp N\) 是不同右素数，\(C\) 是原普通整数 \(p\) 幂，\(p=2,3\)，\(a_d=pCd\asymp N^3d/H\)。始终 \(d\ne0,\ |d|\ll H\)。原权
\[
 w_q(b,z,k)=\eta(b/N)\widehat T(Nz/(pq))\widehat A(Nk/q)1_{p\nmid z}.
\]
固定 \(J\le N^{1-\delta}/H\)（\(\delta>0\)），如已在 v143 扣真短商，记 \(g_{q,d}(b,z,k)=w_q(b,z,k)1_{|bzk-a_d|>qJ}\)。若未扣，则 \(g=w_q\)。中心差在**同一个固定 \((q,d)\) 的全单位 CRT 类上**定义
\[
 F_{q,d}(r)=\sum_{bzk\equiv r\ (q)}g_{q,d}
             -\frac{1}{\varphi(q)}\sum_{(bzk,q)=1}g_{q,d}.
\]
其中 \(d\) 固定于权，做 CRT 类平均时不改变 \(a_d\) 或短商切口。最终取 \(r=a_d\bmod q\)。\(\|F_{q,d}\|_\infty\ll_\epsilon N^{1+\epsilon}\) 来自 v143 定理的整乘积间距和匹配的减项，对任意 \(r\) 单位都成立。

令 \(\mathcal A_s\) 为保留 \(r_s\) 并平均 \(r_u\) 的条件均值，\(\mathcal A_u\) 类似。全均值为零，故
\[
 F_{q,d}=F_{q,d}^{*}+\mathcal A_s F_{q,d}+\mathcal A_u F_{q,d},\qquad
 F_{q,d}^{*}=(1-\mathcal A_s)(1-\mathcal A_u) F_{q,d}.                 \tag{1}
\]
最后一项在两个单位 CRT 坐标均为零均值。延拓为非单位类上的零后，它的加性 Fourier 支集也只在本原 \(k\bmod q\)。在单位群的乘法 Fourier 展开里，这正是两局部字符均非主的分量。

## 2. 整窗的单素数投影

对未扣短商的权，\(\mathcal A_s\) 精确等于
\[
 \frac1{u-1}
 \left[\sum_{\substack{(bzk,q)=1\\bzk\equiv r_s\ (s)}}w_q(b,z,k)
                     -\frac1{s-1}\sum_{(bzk,q)=1}w_q(b,z,k)\right].   \tag{2}
\]
先按模 \(s\) 对三条实整数腿分别完成。长度 \(\asymp N\asymp s\) 的光滑权各有 \(O(1)\) 的归一 Fourier 一范。\(p\nmid z\) 先分 \(p-1\) 个固定类，所余 \(u\) 单位切口每腿删去 \(O(1)\) 光滑质量，其 Fourier 一范亦 \(O(1)\)。

完成后的局部差是
\[
 \sum_{\substack{x,y,z\in\mathbb F_s^\times\\xyz=r_s}}
          e_s(h_1 x+h_2 y+h_3 z)
 -\frac{1}{s-1}\prod_{j=1}^3 \sum_{x\in\mathbb F_s^\times} e_s(h_jx). \tag{3}
\]
若任一 \(h_j=0\)，对应变量由另外两变量唯一确定，(3) **精确等于零**。三条均非零，第一项为未归一 \(\mathrm{Kl}_{3,s}(h_1h_2h_3r_s)\)，Deligne 给 \(3s\)，减项为 \(-1/(s-1)\)。因此 (2) 为 \(O(1)\)，对 \(\mathcal A_u\) 同理。不需要平均 \(d\)，也不改变实际 \(p,C,q\)。若 \(T(0)=0\)，原未扣权的完整均值本身也只有 \(O(1)\)：对 \(z\) 的 p 单位和用 Poisson，去除 \(q\) 的两个素数倍数后仍为 \(O(1)\)，乘余下两个 \(N\) 再除 \(\varphi(q)\)。主估计不要求 \(T(0)=0\)。 [Deligne 的秩 \(r\) Kloosterman 界及归一，对照原研究中 Theorem 2.1](https://msp.org/ant/2020/14-5/ant-v14-n5-p05-s.pdf#page=12)

## 3. 保留固定且锐的真短商切口

只需对被扣掉的狭带 \(|t-a_d|\le qJ\)（\(t=bzk\)）作同样条件平均。因 \(qJ/|a_d|\ll N^{-\delta}\) 对每个非零 \(d\)，狭带具有固定符号并远离零。令 \(\sigma=\operatorname{sgn}(a_d)\)。在 \(t\) 同符号上，它是 \(\log(|t|/|a_d|)\) 的一个长度 \(O(1)\) 的区间。用一维紧支光滑近似单位在对数尺度 \(\kappa\) 卷积该区间指示，\(\kappa=N^{-1/7}\)。平滑差仅在两个边缘的 \(t\)-区间，合计长度 \(O(\kappa N^3)\)。固定 \(r_s\) 的 \(t\) 个数 \(O(1+\kappa N^2)\)，再按 \(\tau_3(|t|)\) 计数和除 \(u-1\)；减项端用全 \(t\)-计数除 \((s-1)(u-1)\)。两者总边缘误差 \(O_\epsilon(\kappa N^{1+\epsilon}+N^{-1+\epsilon})\)。

对光滑体，在 log 变量 Fourier 反演。符号 \(\sigma\) 通过把 \(z,k\) 分正负，保留所需两个组合。每个 \(\tau\) 的相位精确乘进 \(|b|^{2\pi i\tau}|z|^{2\pi i\tau}|k|^{2\pi i\tau}\)，还带常数 \(|a_d|^{-2\pi i\tau}\)。三条腿用 dyadic 光滑分块，每块尺度 \(Y\ge1\) 的 \(n/Y\) 处在固定远离零的范围。以两次导数作 Poisson，在模 \(s\) 的归一 Fourier 一范给
\[
 \ll (1+|\tau|)^2(1+Y/s)
\]
乘该块的 Schwartz 振幅。固定 \(p\) 类完成只置换频率，另一素数 \(u\) 的切口仍是 \(O(1+Y/u)\) 的绝对质量。全部 dyadic 壳只付 \(N^\epsilon\)。因此对数 Fourier 一范所需权是 \((1+|\tau|)^6\)。区间指示的 Fourier 振幅为 \(O(\min(1,1/|\tau|))\)，平滑因子给任意阶的 \((1+\kappa|\tau|)^{-A}\)。与 (2)–(3) 相乘并积分，成本 \(O_\epsilon(N^\epsilon\kappa^{-6})\)。这证明保留精确短商余项时
\[
             \|\mathcal A_s F_{q,d}\|_\infty+
             \|\mathcal A_u F_{q,d}\|_\infty
                    \ll_\epsilon N^{6/7+\epsilon}.                       \tag{4}
\]
等价地可把 \(\kappa\) 的指数换成任意两个端项 \(\kappa N+\kappa^{-6}\) 都给所需余量的选择。

遍历 \(O(N^4)\) 个实际互素模对及 \(O(H)\) 的整个位移窗口，由 (1)、(4) 和 \(\|F\|_\infty,\|F^*\|_\infty\ll_\epsilon N^{1+\epsilon}\)，任一侧为非全本原 CRT 谱的贡献绝对值至多
\[
                    O_\epsilon(H N^{41/7+\epsilon}).
\]
比 \(N^6/H\) 节省 \(H^2 N^{-1/7+\epsilon}\le K^{-9/175+\epsilon}\)。未发生锐 v143 切口时，较强的 \(O_\epsilon(H N^{5+\epsilon})\) 也可用。这里是完整真实互素对的谱子块，独立于 v143 已扣的共享右模对。

另可按双乘积差细化真互素配对。定义中心化双和时，将 \(|t-t'|\le B\) 同一窗附于碰撞/均值展开的四项。两项都碰撞时 \(t-a_d=qj\)、\(t'-a_d=q'j'\)，已扣 \(j,j'\) 的轴。每个非零差值 \(t-a_d\) 在 Schwartz 主长有 \(O_\epsilon(N^\epsilon)\) 个真实 \(q,j\) 分拆。两个非零索引的距离至多 \(B\)，总 \(O_\epsilon(N^{3+\epsilon}(1+B))\)。单碰撞一侧均值时，另一侧的 \(O(N^2)\) 个模与 \(1/\varphi(q')\asymp N^{-2}\) 相抵，相同界。两均值也相同。Schwartz 尾按 dyadic 衰减。因此整个近乘积窗在 Gram 中 \(\ll_\epsilon H N^{3+\epsilon}(1+B)\)。对 \(B\le N^{3-\delta}/H^2\) 有固定幂节省。此项为原始中心差乘积的直接切分，可在 (1) 的谱扣除前使用。

## 4. 全本原剩余的真右支持黑箱见证

这个见证以另造的数组取代真实三因子中心差，保留真实 \(q=su,\ L=pC,\ a_d=Ld\) 和位移窗。它排除只依据全本原支集、点态大小、少量 Fourier 观察的黑箱估计。

取 \(B_q=\lfloor q/(100 A H)\rfloor\)，\(A\) 固定使 \(|d|\le AH\)。令 \(\mathcal M_q=\{1\le m\le B_q:(m,q)=1\}\)，并将
\[
 \frac{N}{|\mathcal M_q|}\sum_{m\in\mathcal M_q}e_q(m\bar L\,r)
\]
先限于单位 \(r\)，再投影到 (1) 的两坐标均零均值部分 \(V_q\)。具体每个叠加项 是
\[
 1_{(r,q)=1}
 \left(e_s(m\overline{Lu}\,r_s)+\frac1{s-1}\right)
 \left(e_u(m\overline{Ls}\,r_u)+\frac1{u-1}\right).
\]
它只有本原加法频率。对某个素数 \(\ell\) 的单位加法频率 \(h\)，局部归一系数精确为 \(\mathbf 1_{h=\alpha}-(\ell-1)^{-1}\)（\(\alpha\) 是原单位相位系数）；\(h=0\) 系数为零。求和时，两个等式同时成立至多一个 \(m\)；单等式有 \(O(B_q/N+1)\) 个 \(m\)。故
\[
 \|V_q\|_\infty\ll N,\qquad
 \|\widehat V_q\|_\infty\ll H/N,\qquad
 \|V_q\|_{2,\mathrm{normalized}}\ll\sqrt H .
\]
末式由原指数和正交及两次条件均值投影的收缩性。

在整段真实位移上 \(V_q(Ld)=\frac{N}{|\mathcal M_q|}\sum_m e_q(md)+O(1)\)，每个相位在同一窄扇区，任意两者乘积的实部 \(\gg N^2\)。取两段互离、固定相对宽度的真实素数盒并使右权恒一（归一后仍为正且与一同阶）。\(\gg N^2/\log^2 N\) 个真模，只有 \(O(N^3)\) 个配对共享素数。其余互素对给物理 Gram
\[
 \gg HN^6/(\log N)^4 .
\]
它比目标 \(N^6/H\) 大 \(H^2/(\log N)^4\)，在 \(H\) 为固定正幂时不可用纯范数吸收。实际 \(W_q,\Delta_q\) 没有被证明具备此相干性。

## 5. 真实的剩余输入

(1) 只留下 \(F_{q,d}^*(a_d)\overline{F_{q',d}^*(a_d)}\) 的有符号互素模相关。直接绝对上界仍 \(HN^6\)，故全本原的实际三腿与位移平均仍须给 \(H^2\)。短商恢复时这些投影按固定 \((q,d)\) 定义，不能把 \(d\)-依赖的切口当成固定模的统一权来作 Poisson。

在未扣短商时，全本原加法系数对 \(k\) 为单位有以下精确形状。令 \(k_s=k\bar u\bmod s,\ k_u=k\bar s\bmod u,\ t=bzk_0\)，则
\[
 \widehat F_q^{*}(k)=\frac1q\sum_{(t,q)=1}w_q(b,z,k_0)
       \left(e_s(-k_s t)+\frac1{s-1}\right)
       \left(e_u(-k_u t)+\frac1{u-1}\right).
\]
在物理低频 \(k=m\bar L\bmod q\)、\(|m|\lesssim q/H\) 上，主体相位经互反正好是
\[
      e_q(-m\bar L\,t)e_q(md)
      =e_L(m\bar q\,t)\,e(-mt/(qL)+md/q).
\]
实相位在实际各主长内有有界缩放导数，算术模 \(L=pC\asymp N^3/H\) 是深 \(p\) 幂。这说明如何隔离上面黑箱例聚集的频段，并保留真实三因子。有限制这段的真实相关仍需要新估计；只有低频宽度和范数不足以控制它。

复算

    python -E -s -B -X utf8 研究接手/二读/v144_triple_coprime_primitive.py

核查局部去均值、真实短商下的条件平均与本原支集、低频黑箱数组的确切系数、互反符号和有理指数。

复算通过 144 组真实锐短商 CRT 条件均值、1,080 个非本原频率消失、1,184 个局部零轴抵消、864 个秩三变换、36 个相干模型系数及 162 个互反。三页正式记录已两次编译并检查。 [TeX](../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/研究记录/非交换反射窗口/primitive_coprime_shift_gram.tex) [PDF](../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/研究记录/非交换反射窗口/primitive_coprime_shift_gram.pdf)