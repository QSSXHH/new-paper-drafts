# v128 双全数字素数折频二读

2026-12-04，UTC。本文核近对数商长上的大定长二幂底数字乘子，并独立证明固定小底的 Thue–Morse 真素数折频。目标模 \(D\) 是二幂，\(Y=X/D\)。偶概率目标测度 \(\nu\) 位于一个预先指定的类 \(N\bmod D\)，支撑于 \([X,2X]\)。对偶数 \(t\)，本文的 \(\xi\) 用商尺度归一，\(\|\widehat\nu\|_t^t\ll Y^{-1+\xi}\)。沿用 v127 的 \({\cal A}_D\) 纤维平方平均。 [v127 输入与式 (1)](./v127_prime_fold_input.md)

## 一、大定长二幂底的乘子

取固定 \(Q=2^a\) 很大，\(D'=Q^{\lceil(\log_2 D)/a\rceil}\) 为 \(D\) 的常数倍。由每条 \(D\)-纤维是 \(D'\)-纤维的子集，
\[
 {\cal A}_D H\le (D'/D)^{1/2}{\cal A}_{D'}H .
\]
因此只需在 \(D'=Q^h\) 处估计两条腿的折范，目标测度仍以原 \(D\) 为准。以下暂写 \(D=D'\)。

谐波 \(f(n)=e(\omega s_Q(n))\) 在 \(r+Dv\) 按 \(f(r)f(v)\) 分解。若有限行长 \(\ll X/D\)，取 \(T=Q^K\ge 2X/D+1\)，且 \(T\ll_Q Y\)，对 quotients \(v\) 的 \(f(v)\) 作周期 \(T\) 延拓。它的正规 DFT 系数 \(a_K(t)\) 形成一个精确商卷积。在所有整数上定义低位因子 \(f(r)\) 与这个周期高位因子，可将乘子作用于任何 \(L^2\) Fourier 函数的整数系数，特别也作用在支撑不限的 \(S^\dagger\) 和差项上。

设 \(K_\omega(\beta)=Q^{-1}\sum_{0\le d<Q}e(d(\omega-\beta))\)。由四舍到最近峰与谐和级数，
\[
 \sup_v\sum_{0\le j<Q}|K_\omega(v+j/Q)|\le C\log(2Q).
\]
先按最低一位写 \(n=d+Qv\)，精确得到 \(a_K(t)=K_\omega(t/Q^K)a_{K-1}(t\bmod Q^{K-1})\)。再把 Fourier 指标写成 \(t=t_0+j Q^{K-1}\)，\(0\le t_0<Q^{K-1}\)，并先加总 \(j\)。归纳得 \(\sum_t |a_K(t)|\le (C\log(2Q))^K\ll_Q Y^{c_Q}\)，\(c_Q=\log(C\log(2Q))/\log Q\to0\)。这一不等式对 \(\omega\) 一致。用于物理全频率时，取长度 \(D T\asymp_Q X\) 的周期，得到 \(L^1\) 算子范数 \(O_Q(X^{c_Q})\)。

在 \({\cal A}_D\) 的行表示里，\(f(r)\) 只是对角单位相位，商移位系数 \(a_K(t)\) 与 \(r\) 无关，故乘子的商折范代价为 \(O(Y^{c_Q})\) 而非 \(O(X^{c_Q})\)。按 \(m\mid D\) 的物理余类 \(b\bmod m\) 投影仅选择相容行，折范可收缩。全频率 \(L^1\) 也不增加物理投影代价，因为对 \(m\) 的 Fourier 表达本身的系数绝对值和等于 1。对 \(L^2\) 可先行投影再乘数字，因 \(|f|=1\) 为等距。

GRH 下对 v127 取商主弧参数 \(P=Y^{1/6}\)。精确参数使 (14) 的三项相对于 \(X/\sqrt D=\sqrt X\sqrt Y\) 分别为 \(Y^{-1/3},Y^{-1/6},Y^{-1/6}\) 乘以 \((\log X)^C\)。这里 \(P\) 界的是约分后的商分母。显式公式误差 \(O(\sqrt X\log^C X)\)，而平方自由模型的折频计数在二幂 \(D\) 下至多 2，φ 的代价也可统一写成对数。于是模型误差经数字乘子后相对折上界为 \(Y^{-1/6+c_Q}(\log X)^C\)。若指定素数低位字，\(\|E_m\|_2\ll \sqrt{X/m}(\log X)^C\) 由真素数的系数支撑及普通模型的半周期配对得到，经数字乘子不变。

在交叉项 \(F_1\cdot(f\,\widehat{\phantom x}S^\dagger)\) 中，按模型原物理分母 \(d\le R=X^r\) 切低段。低段先物理投影，再数字乘子，\(L^1\ll R X^{c_Q}\log X\)，另一条全数字偏差 \(F_1\) 用其全局 \(X^{1-\sigma_1}(\log X)^C\) 的 MMR。于是只需 \(r+c_Q<\sigma_1\)。高段先用折频分母稀疏性，数字卷积后保 \(\ll (X/\sqrt D)Y^{c_Q}R^{-1}(\log X)^C\)，再代 v127 式 (1)。可取 \(c_Q<r<\sigma_1-c_Q\)。若 \(R>2P\) 高段为空，低段估计照常成立。若再固定 \(m\mid D\) 的奇低位字，要在主项 \(X/m\) 下归一，最坏乘 \(m^{1/2+1/t}\) 对应商模型替换项。低段乘至多 \(m\)，高段普通收缩也可承受 \(m\)；如需要可用原模型 \(m^{-1/2}\) 折增益，因为选行与商卷积可交换。取 \(m\le Y^\kappa\) 及小固定 \(\xi,\kappa\) 即可。非交叉项照 v127 普通模型加两侧各自的全局 MMR。全保余类时 \(\gcd(k,Q-1)=1\) 保证各非零的 \(s_Q\bmod k\) 谐波为 MMR 的非退化项。 [MMR 原论文 Theorem 1](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/en/publishing-house/journals-and-series/acta-arithmetica/all/165/1/83070/theoreme-des-nombres-premiers-pour-les-fonctions-digitales)

## 二、商长到 \((\log X)^A\) 的主项冷核

当 \(Y\ge(\log X)^A\)，第一节各误差有一个固定负 \(Y\) 幂乘以对数。取足够大的 \(A\) 可保持一个负 \(Y\) 幂。模型主项本身在该极端只需给正下界。令 \(a_q=\mu(q)^2|c_q(N)|/\varphi(q)^2\)，\(N\) 偶，\(\delta=(\log\log X)^{-1}\)。对 \(2\le N\le2X\)，
\[
 \sum_q a_q q^\delta
  \le \Bigl(\sum_q a_q\Bigr)
       \exp\Bigl(\sum_p a_p(p^\delta-1)\Bigr)
  \ll \mathfrak S(N).
\]
其最后一步可分三块。若 \(p\mid N\) 且 \(p\le(\log X)^2\)，\(a_p(p^\delta-1)\ll \delta\log p/(p-1)\)，总和 \(O(1)\) 来自 \(\sum_{p\le z}(\log p)/p=O(\log z)\)。若 \(p\mid N\) 且 \(p>(\log X)^2\)，至多 \(O(\log X/\log\log X)\) 个且每项 \(O((\log X)^{-2})\)。剩余 \(p\nmid N\) 有 \(a_p=(p-1)^{-2}\)，平方分母给一致收敛。在 \(N\) 偶时 \(\sum a_q\asymp\mathfrak S(N)\)，只须比较 \(p>2\) 且 \(p\nmid N\) 的 \(1+a_p\) 和 \(1-a_p\)。

在残余 \(q>P^{1/2}\) 上，截尾和把弧延长积分到全圈的总相对误差均 \(O(P^{-\delta/2})\le O(e^{-A/12})\)。在余下 \(q\le P^{1/2}\)，延长积分逐弧误差相对为 \(O(q/P)\le O(P^{-1/2})\)，对 \(\mathfrak S(N)\) 成同一比例。固定二幂物理 \(m\) 时，平方自由原中心的 \(1/2\) 对移保持同一残余 \(q\) 与弧宽，主项和这一误差都除以 \(\varphi(m)\)。奇低位相容时，取 \(A\) 大而固定，保统一正下界 \(\gg X/m\)。与第一节各均误差配合后，每个指定目标余类的坏质量为 \(O(Y^{-\eta})\)；在横跨全部 \(m,b\) 时需进一步缩小 \(\kappa\) 再并坏质量。

## 三、Thue–Morse 的行上任意低位权

**命题。** 令 \(T(n)=(-1)^{s_2(n)}\)，固定 \(0\le \theta<1/3\)。存在 \(\varepsilon_\theta>0\)，一致对 \(D=2^h\le X^\theta\)、任意复权 \(|w(r)|\le1\) 和任意 \(\alpha\)，有
\[
 \left|\sum_{n\le 2X}\Lambda'(n) T(n)w(n\bmod D)e(\alpha n)\right|
 \ll_\theta X^{1-\varepsilon_\theta}.
 \tag{1}
\]
从而 \(\|{\cal A}_D(\widehat{\Lambda' T})\|_\infty\ll (X/\sqrt D) X^{-\varepsilon_\theta/2}(\log X)^C\)。这里的上界对符号任意的低位 mask 有效，与单独指定少量数字的 Fourier 展开不同。

### Type I 的大筛

记 \(H(n)=T(n)w(n\bmod D)\)。在局部尺度 \(Z\le n\le2Z\) 上，令 \(d\asymp L\) 是加权小变量，长变量自由或带 \(\log(n/d)\)，并设 \(L\ll Z^u\)，\(u<1/2\)，\(D\le Z^{u_0}\) 且 \(u_0<1\)。证明任意有界 \(d\) 权的 Type I 估计时，可去绝对值后把 \(\log(n/d)=\log n-\log d\) 归到普通前缀和部分求和。以下全用共同的 product 区间。

共同区间分解成标准二进对齐块，块长记 \(B\)。每个 \(d\) 以 \(d^{-1}\sum_{k\bmod d}e(kn/d)\) 展开条件 \(d\mid n\)。取二幂 \(C\asymp\max(D,(2L)^2)\)。若 \(B<C\)，逐 \(d\) 用 \(B/d+1\)，整块代价 \(O(B+L)\)。若 \(B\ge C\)，块内按低 \(C\) 位和后续位分解。因 \(D\mid C\)，逐个偏移 \(u'\) 都有
\[
 \bigl|\Phi_B(\alpha+u')\bigr|
 \ll (B/C)^{1-\gamma}\bigl|\Phi_C(\alpha+u')\bigr|,
 \qquad \gamma=1-\log_4 3>0,
\]
其中 \(\Phi_C\) 的低字系数至多 1；对齐块起点只改变统一相位或符号。可用 Gelfond 定理，或用 \(16/(3\sqrt3)<4\) 的两位乘积上界取略小的 \(\gamma\)。对 \(g=(k,d)\) 固定后，既约 \(k/d\) 的分母长约 \(L/g\)，点数 \(O((L/g)^2)\)，分离度 \(\gg (g/L)^2\)。同组一个既约点只出现一次。加性大筛给
\(\sum|\Phi_C(\alpha+k/d)|^2\ll (C+(2L/g)^2) C\ll C^2\)，由 Cauchy 及 \(d^{-1}\ll L^{-1}\) 得单组 \(\ll g^{-1} C^\gamma B^{1-\gamma}\)。对 \(g\) 及块求和，Type I 整体
\[
 \ll (\log Z)^C \bigl(\max(D,L^2)+Z^{1-\gamma}\max(D,L^2)^\gamma\bigr).
\]
在 \(u<1/2,u_0<1\) 保固定幂节省，也可乘固定阶除数函数权的任意小幂。 [Fan–Konieczny 对原 Gelfond 指数的叙述](https://arxiv.org/abs/1806.04267) [MMR 原论文 §6 分母分组背景](https://www.impan.pl/shop/publication/transaction/download/product/83070)

### Type II 的不等长位分解

设 \(M\le N_1\)、\(MN_1\asymp Z\)、\(M\ge c Z^u\)，\(D\le Z^{u_0}\)，固定 \(u>u_0>0\)。记 \(S_{\rm II}\) 为 \(m\asymp M\)、\(n\asymp N_1\)、\(mn\in I\subseteq[Z,2Z]\) 上任意 1-有界双线性系数与 \(H(mn)e(\alpha mn)\) 的和。取 \(R=\lfloor M^\beta\rfloor\) 且 \(\beta>0\) 足够小，\(\lambda=\lceil\log_2(MR^2)\rceil\)。记 \(a=\max(h,\lceil\lambda/2\rceil)\)、\(b=\lambda-a\)。由 \(u_0<u\)，对大 \(Z\) 存在预先只依赖这两个指数的 \(c_0>0\) 使 \(b\ge c_0\log_2 M\)，不需要用 \(R\) 放大这一余量。

Cauchy 于 \(m\) 且对 \(n\) 作 Van der Corput，可将 \(|S_{\rm II}/(M N_1)|^2\) 界为 \(O(R^{-1}+R/N_1)\) 加上 \(1\le r\le R\) 的平均相关。若 \([mn,m(n+r)]\) 跨 \(2^\lambda\) 的倍数，则对每个 \(m\) 有 \(O(R(MN_1/2^\lambda+1))\) 个坏 \(n\)。归一化后 \(O(R^{-1}+R/N_1)\)。其余项的 Thue–Morse 上位相位相消，且 \(D\mid 2^\lambda\)，故可用
\[
 H_\lambda(v)=T(v\bmod 2^\lambda)w(v\bmod D)
\]
替换。补全 \(m\)-区间（含 \(e(\alpha r m)\)）的正规 Fourier \(A\) 范为 \(O(\log(2^\lambda))\)。因 \(U^2\) 控线性系数，完成周期平均归一化 \(2^\lambda/M\ll R^2\)。在 \(n\)-方向将非负 \(U^2\) 平均扩到完整周期再付 \(1+2^\lambda/N_1\ll R^2\)。取 \(G=\mathbb Z/2^\lambda\)，剩余主要项至多
\[
 R^4\log(2^\lambda)\cdot
  \mathbb E_{n\in G}
     \bigl\|m\mapsto H_\lambda((n+r)m)\overline{H_\lambda(nm)}\bigr\|_{U^2(G)}.
\]
对 \(x\in G^\times\) 以 \(m\mapsto x^{-1}m,n\mapsto xn\) 的不变性把 \(r\) 换成 \(rx\)。从 \(rG^\times\) 扩到全 \(G\) 的密度损失为 \(O((r,2^\lambda))\le O(R)\)。再 Hölder 四次方，得到该式 \(\ll R^5\log(2^\lambda)J^{1/4}\)，
\[
 J=\mathbb E_{n,k\in G}
        \bigl\|m\mapsto H_\lambda(nm)\overline{H_\lambda(km)}\bigr\|_{U^2(G)}^4 .
\]

对 \(n,k,m\) 都按 \(v=v_0+2^a v_1\) 分解。因为 \(2a\ge\lambda\)，高×高项模 \(2^\lambda\) 消失。写 \(T_b(v)=T(v\bmod2^b)\)，则
\[
 H_\lambda(nm)=H_a(n_0m_0)\,
   T_b\left(n_0m_1+n_1m_0+\Big\lfloor n_0m_0/2^a\Big\rfloor\right).
\]
\(H_a\) 中有全部任意低权，因 \(a\ge h\)。将 U² 展开后冻结低位，低余数的进位成为各上位顶点的固定平移。Gowers–Cauchy–Schwarz 加 Hölder 给
\[
 \|F\|_{U^2(G)}^4\le
       \mathbb E_{m_0\bmod2^a}\|F(m_0+2^a\,\cdot)\|_{U^2(\mathbb Z/2^b)}^4 .
\]
这条不等式同样适用于 \(a\ne b\)。低位权的模 \(\le1\) 可去掉。由于 \(a\ge b\)，三个低位变量 \(m_0,n_0,k_0\) 投到 \(\mathbb Z/2^b\) 都均匀。若其中任一公因数 \(d_j=(j_0,2^b)>2^l\)，其总质量 \(O(2^{-l})\)。在其余部分，把 \(n_1m_0\) 与 \(k_1m_0\) 引出的独立平移从各自陪集扩全，付 \(d_m^2\)。在 U² 展开对两个高增量作 Cauchy，随后把乘 \(n_0\) 及乘 \(k_0\) 的分布分别从陪集扩全。第一次扩全损失的平方根为 \(d_n\)，第二次为 \(d_k\)，再得到同一个 \(U^3(T_b)^8\)。故
\[
 J\ll 2^{-l}+2^{4l}\|T_b\|_{U^3(\mathbb Z/2^b)}^8 .
\]
用 Spiegelhofer Proposition 3.3 的周期 \(U^3\) 幂节省，取 \(l\) 为 \(b\) 的合适小比例，有 \(J\ll2^{-c_1 b}\)。先按 \(u_0,u\) 固定 \(c_0\)，然后取 \(\beta<\min(1/4,c_0c_1/40)\) 使 \(R^5\log(2^\lambda)J^{1/4}\) 为负 \(M\) 幂。其他两项也为负幂。至此 Type II 均匀于 \(H\) 的所有低位权。等长位分解的上游依据见 Menon 的 (3.10)–(3.14)，这里的 bilinear 线性测试只需 \(U^2/U^3\)。Toumi Theorem 1.7 第二式也直接适用，取第八页的周期截断版本。 [Menon Lemma 3.3](https://arxiv.org/abs/2611.37382) [Spiegelhofer Proposition 3.3](https://arxiv.org/pdf/1803.01689#page=8) [Toumi Theorem 1.7](https://arxiv.org/pdf/2504.02784#page=8)

### Heath–Brown 组合与对偶

对局部尺度 \(Z\ge X^{a_0}\) 选 \(\theta/a_0<u<1/3\)、\(3\theta<a_0<1\)。应用三阶 Heath–Brown 恒等式，截断 Möbius 变量 \(m_i\le\lceil(2Z)^{1/3}\rceil\)，自由变量权为 1 或对数。按所有因子的二进箱下端 \(L_i\) 分类。若某自由变量 \(i\) 的补集下端积 \(\prod_{j\ne i}L_j\le Z^u\)，实际补积 \(d\ll Z^u\)，而自由变量 \(\gg Z^{1-u}\)。两个变量同时符合这条件不可能，因为 \(u<1/2\) 且实际总积至多 \(2Z\)。该条件与该自由变量的分箱无关，合并它的所有箱，得到 Type I 的公共 product 区间。其他箱的每一自由变量的补集下端积 \(>Z^u\)。截断 Möbius 变量的补集下端积 \(\gg Z^{2/3}\) 也满足。此时若某 \(L_i\ge Z^u\)，它和其余各成一组。若全小，贪心乘到第一次跨 \(Z^u\)，第一组 \(\le Z^{2u}\)，另一组 \(\gg Z^{1-2u}\gg Z^u\)。分组权的固定阶除数函数和对数可被任意小幂吸收，分组至多常数倍再作 dyadic 分割，Type II 适用。低尺度 \(n<X^{a_0}\) 及高次素数幂平凡处理。结构分组只用局部 \(Z\) 刻度，因 \(D\le X^\theta\le Z^{\theta/a_0}\)，两个大组长度均自带固定余量。 [Heath–Brown 1982 恒等式原论文](https://doi.org/10.4153/CJM-1982-095-9)

Type I 也可保留不同 \(d\) 的长变量端点。将每个 product 区间分解成对齐二进块，每种长度至多两个。\(B\ge C\ge D\) 时块起点对幅度无影响，照样用共同的大筛。\(B<C\) 时逐块计倍数可总控 \(O(C+L\log Z)\)。Type II 若将整箱先分离 product 截断，可用半整数上下端的有限 Perron，积分线实部 \(1/\log Z\)、高 \(Z^3\)。因每个 \(mn\) 与阈值至少相距 \(1/2\)，每项的截断误差 \(O(Z^{-2})\)。全箱误差 \(O(Z^{-1+\epsilon})\) 且积分绝对范 \(O(\log Z)\)，余下相因子并入任意系数。

将 \({\cal A}_D(\widehat{\Lambda'T})(\alpha)\) 写成各模 \(D\) 行 \(c_r(\alpha)\) 的二范。按相位取 \(w\) 可使 (1) 给 \(\sum_r |c_r|\ll X^{1-\varepsilon_\theta}\)，每行至多 \(O((X/D+1)\log X)\)。将行一范乘无穷范后开方，即得所需折范。若直接固定奇物理 \(m\mid D\)，投影是行收缩，具该限制的误差腿 \(L^2\) 相对可节省 \(m^{-1/2}\)。带 \(X/m\) 主项时只需缩小可允许的 \(\kappa\)。

同一命题适用于固定任意底 \(q\) 的非退化谐波 \(e(\ell s_q(n)/k)\)，其中 \((k,q-1)=1\)、\(\ell\not\equiv0\pmod k\)，目标模 \(D=q^h\)。Type I 换为 \(q\) 进对齐块。两个相邻数字的正规几何和绝对值积一致小于 1，因为二者同为最大值将迫使 \((q-1)\ell/k\in\mathbb Z\)，故有整数 Fourier 的某个固定幂节省。Type II 里 \(r(\mathbb Z/q^\lambda)^\times\) 的密度 \(\gg_q (r,q^\lambda)^{-1}\)，而公因数 \(>q^l\) 意味着有某个 \(p\mid q\) 的幂部分超过 \(q^{l/\omega(q)}\)，坏概率 \(O_q(q^{-l/\omega(q)})\)。上块用 Toumi 的周期 \(U^3\)，其余推导相同。于是例如三幂目标模也可容同一 TM 与三进模 3 双边问题，由三进腿负责折范。

## 四、同原小底的应用及现有模型障碍

对任意预指定的二进 Thue–Morse 奇偶和任意预指定的三进数位和模 3 单类，交叉项用第三节二进腿的折范及三进腿 \(L^2\ll \sqrt X\log X\)。式 (1) 型混合界给出 \(O(X Y^{\xi/t} X^{-\varepsilon_\theta/t}(\log X)^C)\)，取小固定 \(\xi\) 有相对幂节省。其他项用 v127 商主弧模型与 MMR，因此 GRH 下每个 \(\theta<1/3\) 都容许该双边单类。以 \(B=7/8\) 零点半平面输入时，已完成的普通主项预算给每个 \(\theta<1/4\)，而第三节的数位折范本身无零点假设。Menon Theorem 1.7 的任意预置数字数为小比例，经其 Fourier A 范处理；第三节的整段底位允许任意掩码，来自直接更换截断内的位切分。Menon 中小组足够大的限制与新的 Heath–Brown \(1/3\) 分组均显式保留。 [Menon Theorems 1.7–1.8](https://arxiv.org/abs/2611.37382)

对更深度的指定单类，仅用 v127 的普通折范和全局数字上界存在抽象障碍。取完整尺度 \(X=DY\)，选长度 \(D\) 的平谱实符号 \(\epsilon_r\)（Rudin–Shapiro），令 \(E(r+Dv)=\epsilon_r T(r+Dv)\) 对 \(0\le v<Y\)。有
\[
 \|{\cal A}_D\widehat E\|_\infty
 \ll (X/\sqrt D)Y^{-\gamma},\qquad
 \|{\cal A}_D\widehat{T E}\|_\infty=X/\sqrt D,\qquad
 \|\widehat{TE}\|_\infty\ll X/\sqrt D .
\]
第一式逐行用 Gelfond 的 \(\gamma>1/6\)，第二式在商频率零达到。第三式用 Rudin–Shapiro 的多项式 \(P_{j+1}=P_j+z^{2^j}Q_j\)、\(Q_{j+1}=P_j-z^{2^j}Q_j\)，从 \(P_0=Q_0=1\) 出发有 \(|P_j|^2+|Q_j|^2=2^{j+1}\)，再乘商 Dirichlet 核。小量加入普通非负模型，可保非负及系数有界。一旦 \(D\ge X^{2\sigma}\)，最后的全局上界与数字 \(X^{1-\sigma}\) 一致。这个模型说明深模上的小底乘子需要额外的带低位权素数输入。它只涉及抽象序列及一条腿的折范，对实际素数双边结果不构成反例。 [Konieczny 关于 Rudin–Shapiro 的背景](https://www.numdam.org/articles/10.5802/aif.3285/)

另有无需交叉估计的严格弱化。若三进条件是排除任一指定余类，允许两个余类，归一边际 \(1/2+2/3\) 的容斥下界为 \(1/6-o(1)\)，所以 v127 的两条单边定理即可在同一目标余类上合并。每个好目标也至少有一个三进余类同时和两种 Thue–Morse 奇偶各配到归一质量 \(1/12-o(1)\)。证明是把 \(2\times3\) 表的第一行三个数夹在 \(0\) 与 \(1/3+o(1)\) 之间。若每列的两行最小值都小于 \(m<1/12\)，夹逼第一行的和会落在以 \(0,1/3,2/3,1\) 为中心的互不够近的区间，无法取 \(1/2+o(1)\)。严格常数的两个极端为第一行 \((1/3,1/12,1/12)\) 或 \((0,1/4,1/4)\)。这里不主张同一个事先指定的三进单类与指定奇偶在 \(\theta\ge1/3\) 仍可通过。

## 五、有限复算

在仓库根目录运行下列命令。共通过 270,756 个数字卷积相位、367,584 个任意低位权的不等长乘法切分、136 个有限 Gowers 选行不等式、1,012 个单位轨道与 8,543 个 Heath–Brown 分组检查。所有检查只有整数运算。 [复算源文件](./v128_paired_digit_prime_fold.py)

    python -I -B -X utf8 研究接手/二读/v128_paired_digit_prime_fold.py

