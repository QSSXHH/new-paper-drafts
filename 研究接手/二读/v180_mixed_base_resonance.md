# 第 13 篇真筛行的跨内因子共振估计

2026-12-05 GMT。对原 \(X^{.49}\) 因子盒，可把两底数字词的合成行周期做到 \(V^{2-\epsilon}\)，其中真实行长 \(V\asymp X^{.018}\)。可同时保两底连续数字中段，例如活动底到 \(X^{.022}\)、另一底到 \(X^{.012}\)，周期之积 \(X^{.034}\) 显著超过 \(V\)。做法先在实际物理长变量上固定数字词，再对原内因子 \(e\) 做短行平均。固定 \(N\)、两条乘积同余、原 \(e,e'\) 权和实际端点均保留。完整截断中段的上界在 \(X^{.982}\)，超过这条估计的范围。

[v179 带扭长词及条件范数](./v179_mixed_base_middle_norm.md) · [v178 两线低相循环引理](./v178_mixed_base_joint_differencing.md) · [v176 原行参数](./v176_mixed_base_factorable_moduli.md) · [Claude 00:43 分工](../../GPT和Claude之间的文件移交/claude判断结果.md)

Claude 00:43 的 GA2 归档、GV2 冷读与局部密度、GA4 定理 B、D11 §3 合稿均属于同底或一般自动序列工作。本回执只动跨底混合行的原型。

## 1. 保真同余的命题

令 \(q,\widetilde q\) 固定互素，例为 \(2,3\)。保持 v176 互素内因子盒中的
\[
 A\asymp X^{.33},\quad B\asymp X^{.67},\quad
 r\asymp X^{.328},\quad e,e'\asymp X^{.162},\quad
 L=ree',\quad U=A/r\asymp X^{.002},\quad V\asymp B/L\asymp X^{.018}.
\]
\(a\asymp A\)、\(a'=a+rs\asymp A\)，在原包络中 \(s\) 的整数区间长 \(O(U)\)，\(e,e'\) 互素且所有物理同余为单位。取 \(C=q\widetilde q\)，先固定 \(b\bmod C\) 为单位类 \(\beta\)，令 \(y=(b-\beta)/C\)。对固定 \(N\) 两条真约束
\[
 ab\equiv N\pmod{re},\qquad a'b\equiv N\pmod{re'}
\]
决定一个类 \(y=y_*(e)+Ln\)，其中实际初相可随 \(N,r,e,e',a,a'\) 变化。保任意长度 \(O(V)\) 的实际端点区间。原外 Cauchy 已去长腿系数。这里允许原剩余行系数为任意有界 \(w(r,e,e',a,a')\)，由绝对行和上界合回，或用真权的固定除子幂付少量幂余量。

令 \(Q,P\) 分别为 \(q,\widetilde q\) 的幂，\(R=QP\)。在两条短腿上保任意固定反射方向 \(w_i(m)=c_i+\varepsilon_i m b\)，包括 \(mb,N-mb\)。活动底使用 \(x=\lfloor w_1(m)/q\rfloor\bmod Q\) 的真实完整数字相 \(f_Q(x)=e(\theta s_q(x))\)，也可对其低半使用任意固定有界权，高半保真实数字相。记 \(Q_0=q^{\lceil (\log_qQ)/2\rceil}\)、\(Q_1=Q/Q_0\)。另一底用 \(z=\lfloor w_2(m)/\widetilde q\rfloor\bmod P\) 的任意有界词，特别可取完整真实数字相。两词在 \(m=a\) 与 \(a'\) 形成外 Cauchy 共轭配对。个位在这一守卫类上固定，也可保留。所得物理周期函数记为 \(F_{a,a',N}(y)\)，周期 \(R\)，\(|F|\le1\)。

**命题。** 活动角与 \((q-1)^{-1}\mathbb Z/\mathbb Z\) 固定分离，\(Q\ge X^{\delta}\)，\(R\le V^2X^{-\delta}\)，其中 \(\delta>0\) 固定。则对某个 \(\eta>0\) 有
\[
 \mathbb E_{\mathcal G}
   \left|\frac1V\sum_{n\in I_{\rm row}}
    F_{a,a',N}(y_*(e)+Ln)e\bigl(\omega(y_*(e)+Ln)\bigr)\right|
   \ll X^{-\eta}. \tag{12}
\]
包络计数沿用 v176。结论对固定 \(N\)、所有起点、截断端点和实数 \(\omega\) 一致。该实扭可依 \(r,e',a,a',N\)，在被平均的 \(e\) 变量上需要固定。原物理扭相 \(e(\xi(a-a')b)\) 属于此范围。实际筛素数支持、剩余权和条件均可保留为同一包络的子集，归一用包络总数。

## 2. 内因子平均如何控制跨周期共振

固定 \(r,e',a,a',N,\omega\)。把词在物理 \(y\) 上作 Fourier 展开，系数 \(\widehat F(k)\) 在 \(e\) 变化时固定。起点因子模为一，区间几何和按 \(V^{-1}\) 归一至多 \(O(\min(1,(V\|e\eta_k\|)^{-1}))\)，其中
\[
 \eta_k=r e'(\omega+k/R).
\]
对每个 \(k\bmod R\) 选既约 Dirichlet 分数 \(u_k/d_k\)，\(d_k\le E\)，\(|d_k\eta_k-u_k|\le1/E\)，\(E\asymp X^{.162}\) 为 \(e\) 档长。该过程不改原物理行。对任何同阶 \(e\) 档，按长度至多 \(d_k/2\) 分块，块内 \(\{e\eta_k\}\) 的圆周间隔至少 \(1/(2d_k)\)。这是因为分数 \(u_k/d_k\) 的间距至少 \(1/d_k\)，近似误差在任意两点间最多 \(1/(2E)\)；\(d_k=1\) 用平凡界。逐块将核值按格点距离排序给
\[
 \frac1E\sum_{e\sim E}\min(1,(V\|e\eta_k\|)^{-1})
   \ll d_k^{-1}+\frac{\log(2E)}V . \tag{13}
\]
允许在取绝对值后扩到整个 \(e\) 档。被扩的值只用于算术上界，无需有物理同余解。

对固定 \(d\le E\)，\(d r e' k/R\) 在圆上扫 \(R/(d,R)\) 个等距点，每点重数 \((d,R)\)。窄弧 \(\|d\eta_k\|\le1/E\) 内只有 \(O(1)\) 个这样的点，因 \(R\le E\)。故分母 \(d_k=d\) 的频率至多 \(O((d,R))\)，包括任意实平移。于是
\[
 \sum_{k\bmod R}\frac1{d_k}
 \ll \sum_{d\le E}\frac{(d,R)}d
   = \sum_{j\mid R}\frac{\varphi(j)}j\sum_{u\le E/j}\frac1u
 \ll \tau(R)\log(2E). \tag{14}
\]
应用 (13)–(14) 及 Parseval 得到任意周期词的真行估计
\[
  \mathbb E_{e\sim E}|\text{归一行和}|
    \ll \tau(R)\log X\,\|\widehat F\|_\infty
           + \frac{\sqrt R\log X}{V}. \tag{15}
\]
这里的 \(\sqrt R\) 来自 \(\|\widehat F\|_1\le\sqrt R\|F\|_2\)。核心点在于按固定 \(a,a'\) 先平均 \(e\)。若直接对 v179 的差分词用此论证，数字移位里面含 \(e\)，Fourier 词会随之变，(15) 不能照抄。

## 3. 真双线词的低导体项

CRT 上两底 Fourier 张量化，故 \(\|\widehat F\|_\infty\) 至多活动底的最大 Fourier 系数。活动底的映射 \(y\mapsto x\) 是模 \(Q\) 的仿射置换。写 \(d_0=(c_1+\varepsilon_1 a\beta)\bmod q\)、\(d=d_0-c_1\)，则 \((d,q)=1\)。取模 \(qQ\) 的 \(\rho=a'/a=1+rs/a\)，保留除 \(q\) 前的个位，得到活动词
\[
 \Omega_\rho(x)=f_Q(x)\overline{f_Q(\rho x+\lfloor(\rho d+c_1)/q\rfloor)}.
\]
固定 \(r,s\) 后可把 \(a\) 在原 \(A\) 档的非负量扩到完整的模 \(qQ\) 单位类，成本 \(O(1+qQ/A)=O(1)\)。取 \(s\ne0\) 且对每个 \(p\mid q\) 有 \(v_p(s)\le v_p(Q_0)\)。被剔除短差的比例至多 \(O_q(U^{-1}+\sum_{p\mid q}p^{-v_p(Q_0)})\)。

对每个这样的 \(s\)，当 \(a\) 在模 \(qQ\) 的单位类中变化时，\(\rho=1+rs/a\) 在满足分素数处固定 \(v_p(\rho-1)=v_p(s)\) 的可行类中等重。有 \(\rho\) 单位的额外要求也只限制其最底层。固定 \(\rho_0=\rho\bmod qQ_0\) 后，所有高半提升 \(\rho=\rho_0+qQ_0\rho_1\)、\(\rho_1\bmod Q_1\) 等重出现。并且 \(\rho_0\) 已决定 \(a\bmod q\)，因为在每个 \(p\mid q\) 上先从 \(\rho-1=(rs)/a\) 除去 \(p^{v_p(s)}\)，仍至少剩下模 \(p^{v_p(q)}\) 的信息。这一步保证反射中的 \(d_0\) 固定。

应用 v178 循环证明的 \(k=2\)，该证明本就对固定 \(\rho_0\) 条件成立。将 \(x,h_1,h_2\) 各拆成 \(Q_0\) 内的低半和模 \(Q_1\) 的高半。固定低半后，第一线除原点外的顶点按 \(\omega_1=1\) 或 \(\omega_2=1\) 分两组，分别由平移 \((x_1,h_{1,1})\mapsto(x_1+t,h_{1,1}-t)\)、\((x_1,h_{2,1})\mapsto(x_1+t,h_{2,1}-t)\) 保持。设 \(x_0,(h_i)_0\) 为低半，第二线所有顶点由下面一条方向保持：
\[
 \delta\rho_1=1,\qquad
 \delta x_1=-\rho_0^{-1}(q x_0+d),\qquad
 \delta(h_i)_1=-\rho_0^{-1}q(h_i)_0 .
\]
最后一方向在原点 \(x_1\) 上的像为单位。三次 Cauchy–Schwarz 给
\(\mathbb E_{\rho_1}\|\Omega_\rho\|_{U^2}^4
\le\|f_{Q_1}\|_{U^3}\ll Q_1^{-\kappa}\)。
真高半为固定离共振的数字相，最后一项用 v178 单字循环进位估计。低半可保任意模不超过一的值。由于 \(\sup|\widehat\Omega_\rho|\le\|\Omega_\rho\|_{U^2}\)，从而
\[
 \mathbb E_{a,s}\|\widehat F\|_\infty
     \ll Q_1^{-\kappa/4}+U^{-1}
                   +\sum_{p\mid q}p^{-v_p(Q_0)} .
\]
把这项放回 (15)，再在其他原始变量上求正包络平均即证 (12)。这里用的是长度 \(A\) 的物理短腿扫描，而 \(s\) 保持原来的窄范围。

### 范围和外部短窗

\(Q\asymp X^{.022}\)、\(P\asymp X^{.012}\) 时，\(R\asymp X^{.034}\)，(15) 的第二项为 \(O(X^{-.001}\log X)\)。两底词的物理截断高度只比 \(Q,P\) 多固定底数因子。若要保 v178 中间的活跃相，底端 \(S\asymp X^{.001}\) 可任意保留或略去，因 \(S\mid Q_0\) 且只用活动高半的均匀性。还可带任意位置的有限个固定宽度数字窗。沿单线把一个高出窗展开为真实物理频率时，Wiener 代价至多 \(\sqrt{W_0}\log X\)，\(W_0\) 是该窗的字数。两线付 \(W_0\log^2X\) 后正好进入 (15) 的实扭 \(\omega\)。固定多个窗只损对数，允许的增长字宽按 (12) 的现有幂余量支付。该工具实际给整词的原行相消，未声称给 v179 每行条件中段范数，也未拼回全筛所有因子盒。

## 4. 为什么还需要原 CRT 起点的符号

仅用 \(\|F\|_\infty\le1,\ \|\widehat F\|_2=1,\ \|\widehat F\|_\infty=R^{-1/2}\) 加逐频绝对值，\(\sqrt R/V\) 是真预算。取偶周期 \(R\) 上的实物理相位 \(F(y)=e(y^2/(2R))\)。其循环自相关在零移外为零，因为差相为 \(e(h^2/(2R))e(hy/R)\)，故 \(|\widehat F(k)|=R^{-1/2}\) 全平。任一真实单位行及任意共同 \(\omega\)，斜率 \(L(\omega+k/R)\) 是完整平移网格。当 \(|I|\asymp V\) 且 \(R\gg V\) 时，有 \(\gg R/V\) 个频率的 \(\|\cdot\|\le c/V\)，各项的归一**实际几何和之模**都有固定下界。因此该逐频绝对和对每条真实行都 \(\gg\sqrt R/V\)，再平均 \(e,e'\) 也一样。它约束只调用这些范数的黑盒，平方相位没有被当成实际数字相位。实际数字词上绕过此界需要保留近频之间的关联。

可供下一轮验证的具体对象是截断窗口附近频率 \(k\ne k'\) 的带起点核。固定 \(r,e',a,a',N\)，\(y_*(e)\) 是模 \(L=ree'\) 的实际 CRT 类，\(I(e)\) 由共同物理区间截断。设
\[
 {\cal K}_{k,k'} =
 \mathbb E_{e\sim E}^{\rm true}\!
    e\bigl((k-k')y_*(e)/R\bigr)
       {\cal D}_{I(e)}(L(\omega+k/R))
       \overline{{\cal D}_{I(e)}(L(\omega+k'/R))},\qquad
 {\cal D}_{I}(\xi)=V^{-1}\sum_{n\in I}e(n\xi).
\]
在 \(|\omega+k/R|\) 对应的近共振团中，须估计这个核的非对角带符号和或数字系数的能量。若把 \(y_*(e)\) 改成对 \(R\) 独立的均匀初相，该核直接消失，但原固定 \(N\) 无此自由度。Nath Lemma 6.2 的单音 n 几何估计和 DMR Proposition 2 的同底循环 Fourier 均值均不包含这个真 CRT 初相与数字跨频的联合量。Spiegelhofer Proposition 3.1 处理单底单轨，给高阶循环 Gowers 工具而不保第二条真实乘积同余。[Nath 原文](https://arxiv.org/pdf/2108.09212#page=26) · [DMR 原文](https://www.dmg.tuwien.ac.at/drmota/base2and3v19.pdf#page=12) · [Spiegelhofer 原文](https://arxiv.org/pdf/1803.01689#page=8)

## 有限复算

从仓库根运行 [本轮复算脚本](./v180_mixed_base_resonance.py)。

```powershell
& 'E:/Anaconda/python.exe' '研究接手/二读/v180_mixed_base_resonance.py'
```

复算通过 216 个平移 Dirichlet 格点、734 个完整的单位比值高层提升（包括复合底 \(6\)）。固定偶目标 \(10^{16}+2\)，用 9 个真实内模 \(e\)、一个固定 \(e'\) 和同一对不同短素数。1,233 个真 CRT 点都满足两条乘积同余。数字周期 \(576\) 超过行长 \(137\)，真数字相位与 Fourier 几何重构的最大误差 \(2.3\times10^{-14}\)。同比值提升与同余本身用精确整数。
