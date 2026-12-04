# v148 本原零双侧削减冷核

2026-12-04 GMT。核对商格归一、完整零向量和删零向量的积分预算、跨角收缩，并复核不等噪声附命题。作者稿只读。[待核原稿](v148_primitive_two_sided_zero_reduction.tex)

## 商格和符号

记 \(T_a(\beta)=\sum_{p\equiv a(D)}(\log p)t(\lfloor p/D\rfloor)\mathrm e(\beta\lfloor p/D\rfloor)\)。则 \(Q_\chi=\sum_a\chi(a)T_a\)，单位变换满足 \((\mathcal FQ)_a=\sqrt{\varphi(D)}T_a\)。双线性式的两个平方根共给 \(\varphi(D)\)，恰由分母抵消。反射 \(a\mapsto b_r(a)\) 是奇行置换，乘子 \(t(a)t(b_r(a))\mathrm e(c(a)\beta)\) 绝对值为一。故任意两向量的配对二范满足
\[
\|\mathcal B_r(A,B)\|_2^2
\le\frac{\min\{S(A)I(B),S(B)I(A)\}}{\varphi(D)^2},
\quad S(Q)=\sup_\beta\sum_\chi|Q_\chi|^2,\quad
I(Q)=\int_{\mathbb T}\sum_\chi|Q_\chi|^2 .
\]
这是商相位的归一 Haar 测度，取系数时没有额外的 \(D\) 或 \(Y\)。有限复放用 \(D=8,r=2,p\in\{3,7,17,41\}\) 和单位测试权，得到商系数 \(-2,1,-2,1\)，位置分别为 \(1,4,7,10\)。两种进位同时出现。零类的进位恒一，且删零条件在共轭下不变，所以导出 \(\chi(-1)R_\chi(\beta)\overline{R_\chi(-\beta)}\) 的符号和角度均正确。

## 最危险尺度是完整 \(U\) 的旧积分预算

\(\sup_\beta\sum|Q-U|^2\ll X^{2-c_0}\) 单独不足以推出 \(I(U)\ll DX L^C\)。应保留 v147 中的三项拆账。

1. 平滑的 \(\Lambda\) 向量 \(Q^\circ\) 的每个列系数是 \(u_{a,k}=\sum_{n\equiv a(D)}\Lambda(n)V(n)m_k(n)\)。一块的支持长度严格小于 \(2D\)，同一行至多两个整数。两次 Parseval 后，用 \(|u_{a,k}|^2\le2\sum_{n\equiv a}\Lambda(n)^2m_k(n)\) 和 \(\sum_k m_k(n)\le1\)，得 \(I(Q^\circ)\ll\varphi(D)XL^2\)。
2. 显式公式中的主极点仅一条特征。对它直接用商 Parseval，\(\int |W_\beta(1)|^2=\sum_k|\int V m_k|^2\le D\int V\ll DX\)。这一层用不到点态数字节省。
3. 左边在 \(-1/4\) 时，\(|W_\beta|\ll X^{-1/4+\epsilon/4}\)，每特征每角度可粗估左积分 \(O(T X^{-1/4+\epsilon/4}L^C)\)。因此向量平方预算为 \(O(DY^2X^{-1/2+O(\epsilon)}L^C)\)，小于 \(DX\) 一个固定幂。横边的 \(T/(Y X^\epsilon)=X^\epsilon\) 允许固定次数分部积分。高边移入一个单位窗时，额外零只配同一高度的快速衰减核。零处平凡留数与导诱修正方和 \(O(DL^C)\)。

经 \(Q^\circ=U+1_{\rm pr}W(1)+E\) 得旧 \(I(U)\ll DX L^C\)。点态替换另外用普通边界改动的 \(\varphi(D)Y X^{1-\epsilon}L^C\) 预算，以及主极点在固定 Thue--Morse 角的点态节省。这两种预算用途不同。旧稿的这个积分尺度成立，本稿建议把第 2、3 项的定量尺度写在公式旁。[旧显式公式和预算](v147_primitive_reflected_zero_core.tex)

## 删零向量及跨角

对任一与 \(\beta\) 无关的删零集合，商 Parseval 与加权 Cauchy 给
\[
I(P_\chi)\le D\int |V(x)\sum_{\rho\in S_\chi}x^{\rho-1}|^2\,dx .
\]
在平方积分中先放大到 \(V\) 的整个支持并去掉权，令 \(x=Xu\)。Gram 项的 \(X\) 因子是 \(X^{-1}X^\rho X^{\overline{\rho'}}\)，归一后至多 \(O(X^\epsilon L/(1+|\gamma-\gamma'|))\)。单特征每单位纵窗 \(O(L)\) 个零，逐壳层求和给 Schur 范 \(O(X^\epsilon L^C)\)。于是 \(I(P)\ll X^\epsilon L^CB_S/Y\)。点态的两变量 Sobolev 也一致成立，因对归一核的 \(\sigma,t\) 求导只乘 \(\log u\)，在当前支撑上只花对数。

曲线 \(\Gamma\) 对应三条密度指数之最小值的倒数乘 2。幂二导子在把局部高度放大到至少 2 后满足光滑模条件。对实部分箱，最大斜率的绝对值为 2。在最左一个跨 \(1/2\) 的箱可直接沿用普通零计数。极右条带的 \(3\delta_0+o(1)\) 可直接引用 \(30/13\) 指数并利用 \(T=YX^{2\epsilon}\)，取 \(\epsilon\) 小到 \((30/13)(1+2\epsilon)<3\)。[CGL Theorem 1.2 及两条经典公式](https://arxiv.org/html/2507.08296v2#S1)

最紧的双侧角是 \(P_1P_1\)。代入平方上确界与积分预算后，其相对 \(X^4/(D^2Y)\) 的指数为 \(-2c_2+9\delta_0+\epsilon+o(1)\)。取 \(\delta_0<c_2/10\) 且 \(\epsilon\ll\min(c_1,c_2,\nu)\) 即有余量。混角 \(P_0P_1\) 把极右 \(P_1\) 放上确界，把 \(P_0\) 放积分。全向量乘删零向量使用 \(I(U)\ll DX=X^2/Y\)。所有角开平方和除以 \(\varphi(D)\asymp D\) 后的基准均为 \(X^2/(D\sqrt Y)=X\sqrt Y\)。在零类，近对的纵窗 Schur 估计可施于两个留存子集。

近右核的曲率尺度亦可直接写为 \(O(X^{\vartheta_+-1+4\epsilon})\)。在长度 \(X^{1/20}\) 的块上线性化后，残相位总变差有界且节省独立于充分小的 \(\epsilon\)。没有发现阻断双侧削减的归一漏洞。

## 附核范围

条件零类结论的窗口归一和指数亦已核对。GRH 下保留集为临界线上上下截断的高度，\(d\le DX^{-2\nu}\) 为空。矩形的签名 Stieltjes 界求和花 \(TL^C\)，恢复两个临界线核的权 \(X\) 并除以 \(\varphi(D)\) 后为 \(O(XTD^{-1/4}L^C)\)。相对 \(X\sqrt Y\) 的幂是 \((2-3\vartheta_-)/4+2\epsilon<0\)。普通项及两个边缘项使用 v145 的掩码定理取 \(W=1\)。该签名矩形假设本身仍为条件输入。

不等噪声稿的有限有理势附命题成立。价格非负来自固定物理周期、只对一轴反复插点时风险不增而该轴密度可趋无穷。已有非负价格向上有理化只会在 \(n_i-p<0\) 时损失，合计不超 \(\eta p/4\)。势在紧盒取有限仿射极小再有理化，两个端点合计误差小于 \(\eta A/4<\eta p/4\)。这两处误差均能由严格风险余量支付。
