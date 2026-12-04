# v127 真素数折频及低位字复核

2026-12-03 23:59 UTC。独立二读。本文沿用 v126 的逐指定输出类矩，记录一条无条件商次弧估计，以及对有条件平方自由主弧模型和实际低位字素数腿的复核。下文 \(D=2^h\) 是目标模，\(m=2^\ell\mid D\) 是素数腿的物理低位模，\(q,d\) 是有理频率的分母。三者在各估计中分别出现。 [v126 条件余类稿](../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/研究记录/非交换反射窗口/prescribed_residue_layers.tex) [v127 整数折频](./v127_residue_fold_review.md)

设 \(X\le N\le 2X\)，\(\nu\) 是任一指定偶目标类 \(N\equiv a\bmod D\) 上的概率测度，偶数 \(t\ge 2\) 满足
\[
 \int_{\mathbb T}|\widehat\nu|^t\ll D X^{-1+\xi}.
\]
令 \(S(\alpha)=\sum_{n\le 2X}\Lambda'(n)e(n\alpha)\)，其中 \(\Lambda'\) 只取素数。对一个三角多项式，记
\[
 {\cal A}_D H(\alpha)^2=\frac1D\sum_{j\bmod D}|H(\alpha+j/D)|^2.
\]
有 \(\|{\cal A}_D H\|_2=\|H\|_2\)。若 \(|c_N|\le1\)，\(|\widehat{c\nu}|\) 以 \(1/D\) 为周期，且展开偶次矩后 \(\|\widehat{c\nu}\|_t\le\|\widehat\nu\|_t\)。在 \(1/D\) 周期域 \(U\) 内，对两腿沿每个折频纤维用 Cauchy，再用 Hölder，有
\[
 \int_U |H_1H_2\widehat{c\nu}|
 \le \|{\cal A}_D H_1\|_{\infty,U}^{2/t}
       \|H_1\|_2^{1-2/t}\|H_2\|_2
       \|\widehat{\nu}\|_t .
 \tag{1}
\]
这里 \(t=2\) 时第一腿只用折后的上确界。全程可对一个指定 \(a\) 选择误差的符号。

## 一、无条件商次弧有素数幂节省

写 \(Y=X/D\)、\(R=X^\tau\)。商频率 \(\beta=D\alpha\bmod 1\) 的主弧定义为 \(q\le R\) 且 \(\|\beta-b/q\|\le R/(qY)\)。令 \(U\) 为这些主弧在物理频率上的原像的补集。若
\[
 D\le X^\theta,\qquad
 \theta+\tau<\eta,\qquad \theta+2\eta<1,\qquad
 \theta+\tau<2/5 ,
 \tag{2}
\]
则一致地有
\[
 \sup_U{\cal A}_D S\ll_\epsilon X^{1+\epsilon}(DR)^{-1/2}.
 \tag{3}
\]
尤其每个固定 \(\theta<1/3\) 都可选正 \(\tau\)。估计也适用于在一个任意给定的子区间内截断的普通素数腿。

取 \(L=\lfloor X^{1-\eta}/D\rfloor\)。Dirichlet 给互素 \(b,q\)，\(q\le L\)，且 \(|\beta-b/q|\le 1/(q(L+1))\)，周期代表元可随轨道平移。第 \(j\) 个折点的物理有理近似有分母和误差
\[
 d_j=Dq/g_j,\qquad
 g_j=(b+jq,D),\qquad \lambda=(\beta-b/q)/D.
\]
故 \(|\lambda|\le 1/d_j\)，且 \(d_j(1+X|\lambda|)\ll X^{1-\eta}\)。后项来自 \(X|\lambda|d_j\le X/(L+1)\le D X^\eta\) 和 (2)。商次弧上有 \(q(1+Y|\beta-b/q|)>R\)，不论 \(q\) 是否超过 \(R\)。

Salmensuu Lemma 4.7 取物理 AP 模 \(1\) 后，允许 \(|\lambda|\le 1/d\)，给出
\[
 |S(a/d+\lambda)|\ll_\epsilon X^\epsilon
 \left(\sqrt{Xd(1+X|\lambda|)}+X^{4/5}
             +\frac{X}{\sqrt{d(1+X|\lambda|)}}+d\right).
\]
子区间由两个前缀之差处理。对较短的前缀 \(Z\le2X\)，如有 \(d>Z\)，其平凡界 \(\ll d\log X\) 已被吸收。其余项中 \(Z/\sqrt{1+Z|\lambda|}\) 单调。去掉高次素数幂的改动为 \(O(X^{1/2+o(1)})\)。由 (2)，除分母倒平方根项外，每项均由 (3) 控制。倒平方根项的折平方均值满足
\[
 \frac1D\sum_{j\bmod D}
       \frac{X^2}{d_j(1+X|\lambda|)}
 \le \frac{X^2}{DR}\frac1D\sum_j g_j,\qquad
 \frac1D\sum_j g_j=
 \begin{cases}
 1,&2\mid q,\\
 1+h/2,&2\nmid q .
 \end{cases}
\]
奇 \(q\) 时 \(b+jq\) 遍历模 \(D\) 的所有类，\(h/2\) 来自每档二进赋值，额外 1 包含零类项。此即 (3)。 [Salmensuu 原论文 Lemma 4.7](https://doi.org/10.1093/qmath/haac008)

令第二腿满足 \(L^2\ll X^{1/2+o(1)}\)，并用 \(\|S\|_2\ll X^{1/2+o(1)}\)。式 (1) 给商次弧贡献
\[
 \ll_\epsilon X^{1-(\tau-\xi)/t+\epsilon}.
\]
若给第一腿加固定物理余类模 \(Q\)，可用 \(Q\) 个加性移位表示，取商主弧与这些移位 \(Dk/Q\) 的并。商次弧仍给同一绝对界。要用于按 \(X/Q\) 归一的正主项，还需额外对冲 \(Q\) 的尺度。商主弧的物理分母是 \(Dq/g_j\)，其中可有很高的二幂。扩大或交叉商主弧并不能直接沿用 v126 的小物理分母主项。此处完成的是逐类次弧预算。 [Salmensuu 原论文 §§4–5](https://arxiv.org/abs/2106.00778)

## 二、条件主弧模型的冷核

假设 Dirichlet \(L\) 函数的非平凡零点满足 \(\Re s\le B\)，其中 \(1/2\le B<1\)。取 \(\rho=2(1-B)/3\)、\(P=X^\rho\)。物理主弧 \(a/q+\lambda\) 取 \(q\le P\)、\(|\lambda|\le P/(qX)\)。令 \(V(\lambda)=\sum_{1\le n\le 2X}e(n\lambda)\)，\(S^*=\mu(q)V/\varphi(q)\) 于该主弧，弧外为零。

- 补弧取 \(H=\lfloor X/P\rfloor\)。Dirichlet 近似用 \(H+1\) 个圆周点的最小邻接间距，可取 \(q\le H\)、误差 \(\le1/(q(H+1))\le P/(qX)\)。因此补弧分母 \(q>P\)，同时近似误差不超过 \(q^{-2}\)。Vaughan 上界为 \(X^{1+\epsilon}P^{-1/2}+X^{4/5+\epsilon}\)。
- 在主弧用模 \(q\) 的完整字符系，\(\sum_\chi |\tau_a(\chi)|^2=\varphi(q)^2\)，展开系数的绝对值和至多 \(\sqrt{\varphi(q)}\)。主字符的 Gauss 和恰为 \(\mu(q)\)。用原始字符显式公式，\(\Re s=B\) 上的零点贡献同样由 \(X^B\log^C X\) 覆盖。提升到模 \(q\) 去掉的素数幂项是对数大小，去掉普通素数幂的成本可被 \(B\ge1/2\) 吸收。对相位作部分求和后误差 \(\ll_\epsilon X^{B+\epsilon}(\sqrt q+P/\sqrt q)\)。于是
\[
 \|S-S^*\|_\infty\ll_\epsilon X^{1-\rho/2+\epsilon}.
 \tag{4}
\]
- 当 \(DP^2=o(X)\)，模 \(D\) 折频后，平方自由主弧的分母 \(q\) 化为它的奇部 \(d\)。每个折后中心至多对应两个原中心，分别来自 \(q=d,2d\)。例如 \(d=1\) 对应 \(0\) 和 \(1/2\)。不同折后中心的间距 \(\ge1/(dd')\)，乘过分母后两条弧的半宽和 \(\le 2DP^2/X\)，所以只在同中心可能重叠。
- 对 \(R=X^u\)，定义 \(S^*_{>R}\) 为 \(q>R\) 的部分，则
\[
 \|{\cal A}_D S^*_{>R}\|_\infty\ll_\epsilon
        \frac{X^{1+\epsilon}}{R\sqrt D},
 \qquad
 \|S^*_{\le R}\|_1\ll R\log X.
 \tag{5}
\]
由 \(\int_{|\lambda|\le P/(qX)}|V|^2\ll X\)，有 \(\|S^*\|_2\ll X^{1/2+o(1)}\)，因 \(\sum_{q\le P}\mu(q)^2/\varphi(q)\ll(\log X)^C\)。弧间互斥由同一个间距检验给出。
- 平方模型的主项由互斥原弧上的 \(S^{*2}\) 得来。延长 \(V^2 e(-N\lambda)\) 的积分每个 \(q\) 误差 \(O(Xq/P)\)，因此总误差由 \((X/P)\sum_{q\le P}\mu(q)^2q|c_q(N)|/\varphi(q)^2\ll X^{1+o(1)}/P\) 控制。绝对收敛的奇异级数尾也为 \(P^{-1+o(1)}\)，可在平方自由 \(q=d s\)、\(d=(q,N)\) 上按 \(\varphi(d)^{-1}\varphi(s)^{-2}\) 求和。全圆周上 \(V^2\) 的第 \(N\) 项正好等于 \(N-1\)，故主项 \((N-1)\mathfrak S(N)\) 对 \(N\) 偶一致地 \(\gg X\)。

GRH 情形 \(B=1/2\) 给 \(\rho=1/3\)。假设无零点区域为 \(\Re s>7/8\) 时给 \(\rho=1/12\)。若 \(\theta+\xi<\rho\) 且 \(\theta+2\rho<1\)，把 (4) 代进 (1)，替换模型的均误差是 \(O(X^{1-(\rho-\theta-\xi)/t+\epsilon})\)。设一条真素数全数字和腿 \(S_A=c_A S+F_A\) 且数字中心化 \(\|F_A\|_\infty\ll X^{1-\sigma+\epsilon}\)、\(\|F_A\|_2\ll X^{1/2+o(1)}\)。用 (5) 处理 \(F_A S^*\)，低 \(q\) 点态误差为 \(O(X^{1-\sigma+u+\epsilon})\)，高 \(q\) 均误差为 \(O(X^{1+(\xi-2u)/t+\epsilon})\)。可取 \(\xi/2<u<\min(\sigma,\rho)\) 时，适用于任一目标类。由模型均绝对误差可得任一目标类内的相对幂小坏质量。 [Vaughan 主次弧输入及本项目记号](../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/研究记录/非交换反射窗口/binary_goldbach_transfer.tex)

## 三、实际第二腿的任意低位字

选择 \(m=2^\ell\mid D\)、\(m\le X^\kappa\) 和任一奇 \(b\bmod m\)，取
\[
 B_S(\alpha)=\frac1m\sum_{j\bmod m}e(-bj/m)S(\alpha+j/m),
 \qquad B_*(\alpha)=\frac1m\sum_{j\bmod m}e(-bj/m)S^*(\alpha+j/m).
\]
第一式恰为物理 AP 中的真素数 Fourier 多项式。第二式的同时活动移位至多两个。证明中，两移位的弧中心差若不等于 \(j/m\)，间距至少 \(1/(mqq')\)。有 \(mP^2=o(X)\) 时弧不交。因此两移位若活动，差恰为 \(0\) 或 \(1/2\)（两中心的分母平方自由，\(m\) 为二幂）。原 \(S^*\) 的奇分母 \(d\) 弧在与偶分母 \(2d\) 对齐的共同内弧上贡献 \(B_*=(2/m)S^*\)。因 \(b\) 奇，\(e(-b/2)=-1\) 抵消 \(\mu(2d)/\varphi(2d)\) 的反号。若 \(2d>P\) 或位于奇弧外半环，则在原弧内只有 \(j=0\)。\(q=1,2\) 完全服从此计算，\(m=1\) 直接用前节。

在 \(S^*\) 非零的区域使用上述精确式。奇弧外半环用 \(\int_{|\lambda|>P/(2qX)}|V|^2\ll Xq/P\)， \(q>P/2\) 用 Ramanujan 尾界，得到
\[
 \widehat{S^* B_*}(N)
    =\frac{(N-1)\mathfrak S(N)}{\varphi(m)}
            +O(X^{1+o(1)}/(mP)).
 \tag{6}
\]
这里及下文，\(\widehat{G}(N)\) 对频率函数意为 \(\int_{\mathbb T}G(\alpha)e(-N\alpha)\,d\alpha\)。上式局部因子由奇 \(b\) 的符号计算直接给出。未指定任何目标余类平均。

对 \(B_{*,>R}\)，先按 \(S^*\) 的分母切分后再投影。由于一次最多两个活动项且 \(m\mid D\)，Cauchy 后加总 \(j\bmod m\) 时，每个 \(\alpha+j/m\) 都只是置换纤维 \(\alpha+k/D\)。精确地
\[
 {\cal A}_D B_{*,>R}\le (2/m)^{1/2}{\cal A}_D S^*_{>R},
 \qquad \|B_*\|_2\le(2/m)^{1/2}\|S^*\|_2,\qquad
 \|B_{*,\le R}\|_1\le \|S^*_{\le R}\|_1 .
 \tag{7}
\]
对第一个不等式，无须区分每个纤维活动项的重数。第二个沿积分用同一论证。第三个用平移不变性及三角不等式。\(E_B=B_S-B_*\) 的上确界由 \(\|S-S^*\|_\infty\) 控制；物理 AP 支持和第二个不等式给 \(\|E_B\|_2\ll (X/m)^{1/2+o(1)}\)，精确可写 \(X^{1/2+o(1)}/\sqrt m\)，因为 \(m\le X\)。

对目标主项 \(X/m\) 归一后，数字误差低段、数字误差高段和 \(E_B\) 的充分界依次为
\[
 mX^{u-\sigma+o(1)},\qquad
 m^{1/2}X^{(\xi-2u)/t+o(1)},\qquad
 m^{1/2+1/t}X^{-(\rho-\theta-\xi)/t+o(1)} .
 \tag{8}
\]
第三项把 \(E_B\) 作为 (1) 的第一腿。普通第一腿换模型时可用 \(B_*\) 或 \(B_S\) 的物理 \(L^2\) 节省，最多消耗 \(m^{1/2}\) 乘同一个 \(X\) 负幂。由 (6)–(8)，取
\[
 \kappa<\min\left\{\sigma-u,\quad\frac{2(2u-\xi)}t,\quad
             \frac{\rho-\theta-\xi}{1+t/2}\right\}
\]
即可得到两个真素数，在该目标类中只有相对幂小坏质量，第一腿满足固定模的全数字和条件，第二腿是任一指定奇低位字，长度可增长。若要求同一好目标对所有奇 \(b\)、所有 \(m\le X^\kappa\) 同时有效，则继续缩小 \(\kappa\)，用 \(\sum_{m\le X^\kappa,\ m\text{ 为二幂}} m=O(X^\kappa)\) 并坏质量。常数指定字也允许随 \(X\) 改变。

## 四、一手输入的范围

- Salmensuu Lemma 4.7 的弧估计足以证明第一节。其数学问题为固定物理余类的普通 Goldbach，下一步主弧依赖 \(rq\) 模分布，见 Lemma 4.9 及证明。将其物理进程变量中的模 \(r\) 设成目标模 \(D\)，对单独预指定的输出偶类及稀目标矩，仍需所有实际素数腿余类相容的相对预算。 [Salmensuu，QJM 2022](https://doi.org/10.1093/qmath/haac008)
- Cumberbatch 限制目标的固定进制数字字形，证明受限目标中的例外集结果。该定理的素数腿未要求独立数字和或低位字，也没有本稿的任意二幂输出类及稀测度假设。 [Cumberbatch 原稿](https://arxiv.org/abs/2402.07921)
- Green Proposition 4.6 提供含零点修正的真素数 Fourier 模型。GRH 或假设 \(\Re s\le7/8\) 时可选其 \(\sigma_0=1/9\) 消去修正，结合本稿折频可给更小的 \(\theta+\xi\) 范围。无条件模型的修正项 \(n^{\varrho-1} F_{\chi,Q}(n)\) 在 \(q=\operatorname{cond}(\chi)s\)、\((s,\operatorname{cond}\chi)=1\) 的频率上，系数约 \(\sqrt{\operatorname{cond}\chi}/\varphi(q)\)。一旦导体含高二幂，折后中心可有 \((q,D)\) 个物理原像，折频平方根增益可能抵消分母衰减。例如 \(q=\operatorname{cond}\chi\) 为 \(D\) 的高二幂因子时，形式权 \(\sqrt{\operatorname{cond}\chi\cdot(q,D)}/\varphi(q)\) 约为常数。导体的二幂部分至多 \(8\) 的实原始字符不产生这一情形。此观察定位的是非实字符零点修正的估计缺口。 [Green，Proposition 4.6 和 Lemma 6.2](https://arxiv.org/abs/2206.08001)
- 当两条腿都施加相互独立的全数字和条件，仍有 \(F_{A_1}F_{A_2}\) 一项。平方自由普通素数模型无法替换数字误差 \(F_{A_i}\)。仅用普通全局 Fourier 上界时，先前的 \(\theta+\xi<2\sigma\) 预算依然适用于这一项。第三节的第二腿只限定真实、可随小幂增长的二进低位字，因此其模型可以沿 \(m\) 个物理加性移位精确转移。 [既有双全数字和转移稿](../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/研究记录/非交换反射窗口/binary_goldbach_transfer.tex)


## 五、推广到任意目标模

仍设 \(D P^2=o(X)\)，只把 \(D\) 改为任意正整数。对平方自由的物理分母 \(r\) 写
\[
 s=(r,D),\qquad d=r/s,\qquad (d,D)=1.
\]
投影中心是 \((D/s)a/d\)。固定投影的既约中心 \(b/d\) 和 \(s\)，CRT 唯一确定 \(a\bmod d\)，而 \(a\bmod s\) 可取任一单位类，所以至多 \(\varphi(s)\) 个物理弧中心。不同投影中心给出的弧互不相交，因为将中心间距乘 \(dd'\) 后，半宽之和最多 \(2DP^2/X\)。同一中心处 \(s\) 的种类至多 \(\tau(D)\)。

在物理高分母 \(r>R\) 上，一个固定 \(s\) 的折平方预算是
\[
 \ll\frac{X^2}{D}\frac{1}{\varphi(d)^2\varphi(s)} .
\]
从 \(ds>R\) 分别得到 \(d^2s>R\) 和 \(d^2s>R^2/s\)。求和后，插值得
\[
 \|{\cal A}_D S^*_{>R}\|_\infty
 \ll_\epsilon\frac{X^{1+\epsilon}}{\sqrt D}
       \min\{R^{-1/2},\sqrt{\operatorname{rad}D}/R\}.
 \tag{9}
\]
当 \(\operatorname{rad}D\) 固定时，仍有 \(R^{-1}\) 的增益。第二腿若要求任意奇低位字 \(b\bmod m\)，仍取二幂 \(m\mid D\)；每个物理 \(m\)-投影有至多两个活动项，与 \(D\) 的奇部无关。式 (7) 照常给 (9) 额外 \(m^{-1/2}\)。若 \(\operatorname{rad}D\le X^\omega\)，式 (8) 第二项中的 \(2u\) 因而可换成 \(\max(u,2u-\omega)\)。对任意 \(D\) 可取 \(u>\xi\)。固定素因子集合时可取 \(u>\xi/2\)。

第一节的无条件商次弧同样可推广到任意 \(D\)。若 \(p^a\parallel D\) 且 \(p\mid q\)，则 \((b+jq,p^a)=1\)；若 \(p\nmid q\)，则 \(b+jq\) 在模 \(p^a\) 上均匀。CRT 给精确平均式
\[
 \frac1D\sum_j (b+jq,D)
 =\prod_{\substack{p^a\parallel D\\p\nmid q}}(1+a(1-1/p))
 \le\tau(D).
\]
因此所有 \(D\le X^\theta\) 都保留式 (3)，仍逐任一支持类成立。

## 六、直接在商主弧取特征二范

本节沿用第二节的零点区域假设 \(\Re s\le B\)，沿用第一节的商弧阈值 \(R=X^\tau\)，并准许任意 \(D\)。这一写法保留素数分布在模 \(D\) 的各行上，特别可扩展 \(B=7/8\) 时的目标模范围。对商主弧中心 \(b/q\) 写
\[
 \alpha+j/D=(b+jq)/(Dq)+\lambda,\qquad
 |\lambda|\le R/(qX),\qquad q\le R.
\]
令 \(L=Dq\)，\(d_j\) 为该物理中心的既约分母。商模型设为
\[
 S^\dagger(\alpha+j/D)=\frac{\mu(d_j)}{\varphi(d_j)}V(\lambda)
\]
于商主弧，商次弧上为零。商域的弧互斥由 \(D R^2=o(X)\) 保证。在物理频率上，模型恰是一组平方自由分母 \(d\) 且 \(d/(d,D)\le R\) 的弧，单弧宽度参数为 \(R/(X[d/(d,D)])\)。

固定商弧并令 \(x\) 遍历模 \(L\) 的单位类。用
\[
 E_x(\lambda)=\sum_{\substack{n\le2X\\ n\equiv x\ (L)}}\Lambda'(n)e(n\lambda)
                            -V(\lambda)/\varphi(L).
\]
先以显式公式估每个全字符的中心化前缀和，再部分求和乘上 \(C(1+X|\lambda|)\)。模 \(L\) 的全字符 Parseval 给
\[
 \sum_{(x,L)=1}|E_x(\lambda)|^2
 \ll_\epsilon X^{2B+\epsilon}(1+X|\lambda|)^2.
 \tag{10}
\]
这一步的正规化是 \(1/\varphi(L)\) 乘全字符平方和。导体与其诱导字符的去素数幂代价为 \(X^{1/2+o(1)}\) 或对数级，已由 \(B\ge1/2\) 覆盖。每个 \(D\)-行中至多 \(q\) 个 \(L\)-类，把 \(E_x\) 乘 \(e(bx/L)\) 后加总，行内 Cauchy 给平方和最多 \(q\) 乘 (10)。从行系数到 \(D\) 个频率移位的 Parseval 恰好给 \({\cal A}_D^2\)，没有 \(D\) 或 \(L\) 额外因子。中心化主项正确，因为
\[
 \frac{c_L(b+jq)}{\varphi(L)}
   =\frac{\mu(d_j)}{\varphi(d_j)}.
\]
这里可用单位群 \((\mathbb Z/L)^\times\to(\mathbb Z/d_j)^\times\) 等大小纤维验证等式。素数 \(p\mid L\) 的总漏项 \(\le\log L\)。由此
\[
 {\cal A}_D(S-S^\dagger)\ll_\epsilon X^{B+\epsilon}
                          \sqrt q\, (1+X|\lambda|)
             \ll_\epsilon X^{B+\tau+\epsilon}
\]
在商主弧成立。商次弧用式 (3)，得到整圈界
\[
 \|{\cal A}_D(S-S^\dagger)\|_\infty
 \ll_\epsilon X^\epsilon\left(X^{B+\tau}
                              +\frac{X}{\sqrt{D R}}\right).
 \tag{11}
\]

模型 \(L^2\) 预算仍为 \(X^{1/2+o(1)}\)，因为物理分母 \(d\le D R\)，\(\int |V|^2=O(X)\)，且平方自由 Ramanujan 平方和按 \(\mu(d)^2/\varphi(d)\) 计。平方模型省略的原分母满足 \(d/(d,D)>R\) 并且 \(d>R\)。奇异级数尾因而为 \(R^{-1+o(1)}\)。各弧的积分截尾 \(O(X[d/(d,D)]/R)\le O(Xd/R)\)，按原分母的 Ramanujan 绝对和照常求和，得到主项 \((N-1)\mathfrak S(N)+O(X^{1+o(1)}/R)\)。式 (9) 对新模型的物理高分母 \(d>H=X^u\) 照用。平方自由物理低分母 \(d\le H\) 的 \(L^1\) 仍 \(O(H\log X)\)，因每个分母在全圆有不超过 \(\varphi(d)\) 个原弧，且 \(\|V\|_1\ll\log X\)。可以取 \(u>\tau\)，无须 \(H\le R\)。

代入式 (1) 后，模型的相对平均误差为
\[
 O_\epsilon\!\left(X^{(\xi-\tau)/t+\epsilon}
          +X^{(\theta+\xi-2(1-B-\tau))/t+\epsilon}\right).
\]
因此充分条件为
\[
 3\theta+2\tau<1,\qquad \theta+\tau<2/5,\qquad
 \xi<\tau,\qquad \theta+\xi+2\tau<2(1-B).
 \tag{12}
\]
首项来自 (2) 消去 \(\eta\)，也包含弧互斥。配合 \(u<\sigma\) 及 \(\xi< u\)（固定素因子集合时用 \(\xi<2u\)）即可处理一条全数字和真素数腿。对任意固定 \(\theta<\min(1/3,2(1-B))\)，可先选择足够小的 \(\xi>0\)，再选 \(\tau,u\)。例如 \(B=7/8\) 时给出任意固定 \(\theta<1/4\)。

若另规定第二腿的奇低位字 \(b_0\bmod m=2^\ell\mid D\)，把 \(S^\dagger\) 作同一投影。\(m\ge2\) 则 \(D\) 偶，平方自由原弧的 \(1/2\) 对移保持商中心和弧宽。只要 \(S^\dagger\) 活动，另一条配对物理弧也活动，故有精确关系 \(B^\dagger=(2/m)S^\dagger\) 于 \(S^\dagger\) 的非零集。主项为 \((N-1)\mathfrak S(N)/\varphi(m)+O(X^{1+o(1)}/(mR))\)。

投影误差 \(E_B=m^{-1}\sum_j e(-b_0j/m)(S-S^\dagger)(\alpha+j/m)\) 还可以直接比较折频范数。沿每个 \(\alpha+k/D\) 取 Jensen，再以 \(m\mid D\) 置换 \(D\) 个纤维，得到 \({\cal A}_D E_B\le{\cal A}_D(S-S^\dagger)\)。\(E_B\) 的总 \(L^2\ll X^{1/2+o(1)}/\sqrt m\)。对目标主项归一后，新模型的相对替换误差为上面两项乘以 \(m^{1/2+1/t}\)，低物理分母项为 \(mX^{u-\sigma+o(1)}\)，高物理分母项为 \(m^{1/2}X^{(\xi-\max(u,2u-\omega))/t+o(1)}\)。取足够小的固定 \(\kappa\) 便允许每个指定奇字 \(m\le X^\kappa\)。该推导的零点假设只用于 (10)。


## 七、GRH 情形的目标模达到任意固定 \(\theta<1\)

可以保留第六节商模型，并对商次弧使用全字符二范的第二种估法。令 \(Y=X/D\)，取 \(H=\lfloor Y^{2/3}\rfloor\)。对任意商次弧频率，Dirichlet 给商分母 \(q\le H\) 且 \(|\lambda|\le 1/(Dq(H+1))\)。在此近似处照用 (10) 及折 Parseval，原始非主误差不超过
\[
 X^{B+\epsilon}\sqrt q(1+X|\lambda|)
 \ll_\epsilon X^{B+\epsilon}\bigl(\sqrt H+Y/(H+1)\bigr)
 \ll_\epsilon X^{B+\epsilon}Y^{1/3}.
 \tag{13}
\]
\(L=Dq\ll X\)，故显式公式在此仍均匀。用第五节的 CRT 分组，副近似的主字符部分在纤维上的折范至多 \(\ll X^\epsilon |V(\lambda)|/(q\sqrt D)\)。详言之，每个非零原分母为 \(s q\)，组内有 \(\varphi(s)\) 个原中心，折平方权为 \(1/(D\varphi(q)^2\varphi(s))\)，且 \(\sum_{s\mid\operatorname{rad}D}1/\varphi(s)\ll X^\epsilon\)。若 \(q>R\)，由 \(|V|\ll X\) 得 \(O_\epsilon(X^{1+\epsilon}/(R\sqrt D))\)。若 \(q\le R\)，因频率在商次弧，\(|\lambda|>R/(qX)\)，故 \(|V|\ll q X/R\) 给同一界。商次弧上的 \(S^\dagger\) 为零。结合主弧的 (10)，得到第二种统一估计
\[
 \|{\cal A}_D(S-S^\dagger)\|_\infty
 \ll_\epsilon X^\epsilon
      \bigl(X^{B+\tau}+X^B(X/D)^{1/3}+X/(R\sqrt D)\bigr).
 \tag{14}
\]
从 (1)，充分条件为
\[
 \theta+\xi+2\tau<2(1-B),\quad
 \xi+2B-\tfrac43+\tfrac{\theta}3<0,\quad
 \xi<2\tau,\quad \theta+2\tau<1 .
 \tag{15}
\]
第二个条件先把 \(D^{1/t}\) 与 \((X/D)^{2/(3t)}\) 合并为 \(D^{1/(3t)}X^{2/(3t)}\)，再用 \(D\le X^\theta\)。GRH 给 \(B=1/2\)，所以每个固定 \(\theta<1\) 都可先取小 \(\xi>0\)，再取 \(\xi/2<\tau<(1-\theta-\xi)/2\)。若要一条全数字和真素数腿，仍用 (9) 的数字高分母预算，取合适 \(u<\sigma\)。若要第二腿再指定奇低位字，用第六节末尾的 Jensen 和物理 \(L^2\)，继续缩小 \(\kappa\)。式 (14) 也可与 (11) 取最小值。该证明把强零点区域与目标模的增益精确区分。 [Alpöge 的 Dirichlet GRH 公告](https://alpo.ge/remark.pdf) [Lean 社区公开形式化](https://github.com/leanprover-community/riemann-hypothesis)

## 八、复算记录和结论的范围

在仓库根目录运行下面命令，复核缩模公因数、任意模 CRT 组重数、两种平方自由模型在截止与外半环处的半周期配对，以及第九节选行后的 Ramanujan 正交。 [复算源代码](./v127_prime_fold_input.py)

    python -I -B -X utf8 研究接手/二读/v127_prime_fold_input.py

本次通过 8,640 个公因数与分母测试、8,400 个平方自由 CRT 分组、5,040 个半周期及截尾弧测试，以及 7,320 个物理余类正交测试。检查采用精确有理数。数字误差的一阶 Fourier 输入取 Martin–Mauduit–Rivat，数位和模数可取与进制减一互素，以便直接使用常数密度。 [Martin–Mauduit–Rivat 2014 原论文](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/en/publishing-house/journals-and-series/acta-arithmetica/all/165/1/83070/theoreme-des-nombres-premiers-pour-les-fonctions-digitales)

相较 v126，扩展的是指定目标余类的模长和第二腿实际可指定的低位字。第六、七节均把 Dirichlet 零点半平面作为显式定理输入，可依该输入的验证状态选择引用方式。第一、五节的商次弧与 CRT 折频预算直接无条件。若两条腿都要求全数字和，仍缺交叉数字误差的折频或相关估计。将任一指定目标类内的相对坏质量降为逐偶无例外的下界，也需要新的点态输入。


## 九、商模型兼容任意物理余类

此节的 \(m\mid D\) 可以任意。取 \((b_0,m)=1\)，若要有正主项，目标另满足 \((N-b_0,m)=1\)。固定一个商模型的非零商中心，它的既约分母 \(q\) 平方自由且 \((q,D)=1\)。选取位于该中心上方的物理 \(q\) 分母中心作为纤维基点，另加公共偏移 \(\lambda\)。用 \(D\)-DFT 将 \(S^\dagger\) 的移位值写为模 \(D\) 行系数。对保留原物理分母 \(sq>H\) 的部分，精确行系数为
\[
 \frac{\mu(q)V(\lambda)}{D\varphi(q)}
 \sum_{\substack{s\mid\operatorname{rad}D\\ sq>H}}
                \frac{\mu(s)c_s(r)}{\varphi(s)} .
 \tag{16}
\]
因为 \(j/D\) 的既约分母为 \(s\) 的移位恰遍历模 \(s\) 的单位类，DFT 得 Ramanujan 和 \(c_s(r)\)。纤维变换正规化为 \(1/D\)。对任意给定物理 \(m\) 类的投影恰选择 \(r\equiv b_0\bmod m\) 的行，故可直接用这些行的平方和算折范。

对完整模型，式 (16) 的和可写成 \(\prod_{p\mid D}(1-c_p(r)/(p-1))\)，只有 \(r\bmod D\) 为单位时非零，且每个非零行同样大小。于是
\[
 {\cal A}_D B^\dagger=(\varphi(m))^{-1/2}{\cal A}_D S^\dagger .
\]
对截断模型，把 \(s\) 唯一写成 \(s=s_m s'\)，\(s_m\mid\operatorname{rad}m\)，\((s',m)=1\)。所选各行满足 \(\mu(s_m)c_{s_m}(r)=1\)，内系数
\[
 K(s')=\sum_{\substack{s_m\mid\operatorname{rad}m\\ qs' s_m>H}}
                   \frac{1}{\varphi(s_m)}
 \ll_\epsilon X^\epsilon\min(1,qs'/H).
\]
模 \(m\) 选行后，\(r\) 对其余素因子仍均匀。不同 \(s'\) 的 Ramanujan 和正交，平方均值为 \(\varphi(s')\)。式 (16) 给出
\[
 {\cal A}_D B^\dagger_{>H}{}^2
 \ll_\epsilon \frac{X^\epsilon |V(\lambda)|^2}{D m q^2}
       \sum_{\substack{s'\mid\operatorname{rad}D\\(s',m)=1}}
          \frac{\min(1,(qs'/H)^2)}{s'}.
\]
记 \(D_{\mathrm{away}}\) 为 \(D\) 中素因子不整除 \(m\) 的最大因子，逐项上界分别给
\[
 \|{\cal A}_D B^\dagger_{>H}\|_\infty
   \ll_\epsilon\frac{X^{1+\epsilon}}{\sqrt{D m}}
                 \min\{H^{-1/2},\sqrt{\operatorname{rad}D_{\mathrm{away}}}/H\}.
 \tag{17}
\]
当 \(m\) 包含 \(D\) 的所有素因子时，高段重新取 \(H^{-1}\)，无需 \(D\) 光滑。

模型的主项可直接按原中心的 CRT 坐标求。记 \(g_p(0)=1\)，\(g_p(a)=-1/(p-1)\) 对 \(a\ne0\bmod p\)。给定物理 \(m\) 移位在 \(S^\dagger\) 原弧非零的频率上，只有分母整除 \(\operatorname{rad}m\) 的移位保留平方自由条件。该子群恰逐个遍历所有 \(p\mid m\) 的独立坐标，且由于 \(m\mid D\)，这些移位共享弧宽和偏移。对每个 \(p\mid m\)，有
\[
 \sum_{c\bmod p} e(-b_0c/p)\,g_p(a+c)
       =e(b_0 a/p)\frac p{p-1}.
\]
\(m^{-1}\) 乘上这些因子给 \(\varphi(m)^{-1}\)。再乘另一条普通模型腿并取第 \(N\) 项，得到 \(p\mid m\) 的局部因子 \(\sum_{a\bmod p}g_p(a)e(-(N-b_0)a/p)=\frac p{p-1}\mathbf1_{p\nmid N-b_0}\)。\(p\nmid m\) 的局部因子保持 \(1+c_p(N)/(p-1)^2\)。故最终主项为
\[
 \frac{N-1}{\varphi(m)}
 \prod_{p\mid m}\left(\frac p{p-1}\mathbf1_{p\nmid N-b_0}\right)
 \prod_{p\nmid m}\left(1+\frac{c_p(N)}{(p-1)^2}\right).
 \tag{18}
\]
所有 \(p\mid D\) 的局部因子都可先精确求和，再在残余分母 \(q\le R\)、\((q,D)=1\) 上应用 \(\int_{|\lambda|>R/(qX)}|V|^2\ll Xq/R\) 和 Ramanujan 尾。固定因子积至多 \(X^{o(1)}\)，所以误差为 \(O(X^{1+o(1)}/(mR))\)。在 \(N\) 偶且 \((N-b_0,m)=1\) 时主项一致 \(\gg X/m\)。当 \(m\) 为二幂，退化为第六节低位字式。取式 (17) 代替 (7) 后，低段及模型替换预算仍适用，可允许任意 \(m\mid D\)、\(m\le X^\kappa\) 的相容物理类。由于 \(m\mid D\)，局部相容性对每个指定目标类恒定。

