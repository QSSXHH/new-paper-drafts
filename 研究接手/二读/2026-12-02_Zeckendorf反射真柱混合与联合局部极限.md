# Zeckendorf 固定反射的真柱混合与联合局部极限

设 \(\alpha=(\sqrt5-1)/2=\varphi^{-1}\)，\(q_0=q_1=1\)、\(q_{j+1}=q_j+q_{j-1}\)，\(E_j=q_j\alpha-p_j=(-1)^j e_j\)，\(e_j=\alpha^{j+1}\)。\(d_j\) 为该记号下第 \(j\) 位数字，\(d_0=0\)。给定 \(N\)，令 \(n\) 均匀取自 \(\{0,\ldots,N\}\)，\(k\) 取 \(q_{k-1}\le N<q_k\)。记
\[
 S_N=(z(n),z(N-n)),\quad
 \mu_N=\mathbb E S_N,\qquad \Sigma_N=\operatorname{Cov}(S_N).
\]
圆周版令 \(x\) 为 Haar，将 \(d_j(n),d_j(N-n)\) 换为 \(d_j(x),d_j(U-x)\)，以任意 \(U\in\mathbb T\) 固定，记前 \(k\) 位和为 \(S_{k,U}^{\mathbb T}\)。

**结论。** 两个数字序列均有统一指数绝对正则性，任一固定阶联合累积量为 \(O_r(k)\)。配 v0.51 的全整数反射 Gowers 界和同阶圆周界，得到
\[
 c k I_2\preceq\Sigma_N\preceq C k I_2,\qquad
 \Sigma_N^{-1/2}(S_N-\mu_N)\ \xrightarrow{\rm law}\ N(0,I_2)
\]
以及二元全格点界
\[
 \sup_{a\in\mathbb Z^2}\left|
   \mathbb P(S_N=a)-\frac{\exp[-(a-\mu_N)^T\Sigma_N^{-1}(a-\mu_N)/2]}
                             {2\pi\sqrt{\det\Sigma_N}}\right|
  \ll k^{-5/4}(1+\log k)^3 .
\]
圆周版的相同结论对所有 \(U\) 一致。数字混合和协方差部分可独立证明，格点 Fourier 包络取自当前工作稿的已陈述证明。详见以下确切输入。 [v0.51 真柱坐标](<E:/code/chen/新论文成稿/12_Ostrowski进位谱隙与共振/研究记录/chen_exact_rosser_proof_v0.51.tex:2420>) [整数 Gowers 界](<E:/code/chen/新论文成稿/12_Ostrowski进位谱隙与共振/研究记录/chen_exact_rosser_proof_v0.51.tex:2318>) [圆周 Gowers 界](<E:/code/chen/新论文成稿/12_Ostrowski进位谱隙与共振/研究记录/chen_exact_rosser_proof_v0.51.tex:2044>)

## 1. 短弧 discrepancy 及两种混合

**短弧引理。** 若 \(I\) 是圆周弧，\(|I|\le C_0/q_i\)，\(V\) 遍历任一连续整数段，长度 \(L\ll q_j\)，其中 \(j\ge i\)，则对任意偏移 \(s\)
\[
 \#\{V:V\alpha+s\in I\}-L|I|=O_{C_0}(1+j-i).
\]
将整数段由大到小贪心拆成收敛分母长的段，各尺度仅用 \(O(1)\) 段。长度 \(q_h\) 段的圆周点与平移过的有理均匀网格逐点相距 \(\le 1/q_h\)，因此每段计数误差有界。拆至 \(q_i\) 后，余段长度 \(O(q_i)\)，坏逼近性使其中轨道点间隔 \(\gg1/q_i\)，所以余段的实计数与 Haar 预期均有界。起点和弧端任取。此引理亦对 \(2\alpha\) 成立，后者有同类坏逼近不等式。

**Haar 双腿。** 深度 \(j\) 真柱的低词 \(V\) 满足 \(0\le V<q_j\)，末旗 \(b=0,1\) 分别对应整数区间
\[
 D_0=[0,q_{j-1}),\qquad D_1=[q_{j-1},q_j).
\]
记 \(\varepsilon_j=(-1)^j\)、\(I_b=(-1,\varphi-b)\)。在柱内 \(x=V\alpha+\varepsilon_j e_j r\pmod1\)，\(r\in I_b\)。真实子柱的分界为 \(r=\alpha\)，数字零对应 \((-1,\alpha)\)，数字一对应 \((\alpha,\varphi)\)，若 \(b=1\) 则数字一禁用。下一位更新 \(r\mapsto-\varphi(r-d)\)，旗更新为 \(d\)。

固定反射 \(U\)，把深度 \(j\) 双腿共分割按 \((A,w,b,b')\) 分组，其中 \(A=V+V'\)，\(w\) 为使两剩余坐标满足下式的整平移。每组记
\[
 h=\frac{\varepsilon_j(U-A\alpha-w)}{e_j},\qquad
 J=I_b\cap(h-I_{b'}),\qquad {\cal D}=D_b\cap(A-D_{b'}).
\]
该组恰由 \(V\alpha+\varepsilon_j e_j J\pmod1\) 组成，\(V\in{\cal D}\) 为一个连续整数段。第二腿余坐标是 \(h-r\)。非空组的 \(A\) 满足 \(0\le A<2q_j\) 和 \(\|U-A\alpha\|\ll e_j\)。坏逼近使这条小弧只容 \(O(1)\) 个 \(A\)，每个 \(A\) 的 \(w,b,b'\) 也只有 \(O(1)\) 种。各组未来两腿的全体数字由 \(r,h-r,b,b'\) 决定，故任意未来事件 \(B\) 在每组由某个 \(0\)-\(1\) 函数 \(B_{\rm group}(r)\) 表示。对深度 \(i\) 共分割的任意原子弧 \(I\) 式为
\[
 {\mathbb P}(I\cap B)
  =e_j\sum_{\rm group}\int_J B_{\rm group}(r)
          \sum_{V\in{\cal D}}\mathbf 1_I(V\alpha+\varepsilon_j e_j r)\,dr .
\]
内和换为 \(\#{\cal D}|I|\)，总误差 \(O((1+j-i)e_j)\)，统一于 \(B\)。打断 \(I\) 的端点至多 \(2q_i\) 个，可用更细的原子弧，最后合回同一数字标签。由此得前缀与从 \(j\) 位起的全部未来的绝对正则系数
\[
 \beta_{\rm abs}(i,j)\ll(1+j-i)\frac{q_i}{q_j}
                   \ll(1+j-i)\alpha^{j-i}.
\]
这里 \(\beta_{\rm abs}(i,j)\) 是把过去原子的 \(\sup_B|\mathbb P(I\cap B)-\mathbb P(I)\mathbb P(B)|\) 求和。短共柱可任意小，估计按其原始概率加总。组型更新同时给固定 \(U\) 下计算前缀均值、协方差的有限宽度递推。只需每层维护允许组型质量及其一、二阶累计矩，每个组的余坐标在给定其完整低词时均匀，分到子组的条件概率是相应子区间长度与当前长度之比。组型宽度 \(O(1)\) 对 \(U,j\) 一致。

**整数双腿。** 从高位往低位固定两腿自 \(j\) 起的全体数字。任一腿的高词对应连续整数区间，整段长度为 \(q_j\) 或 \(q_{j-1}\)，由其首个高位是否为一决定。两腿高词的共分割因此至多有 \(O(1+N/q_j)\) 个整数区间 \(I_H\)，每个长度 \(L_H\ll q_j\)。在 \(I_H\) 上前缀数字由 \(n\alpha,U-n\alpha\) 的共真柱给出，其中 \(U=N\alpha\)。其过去原子弧至多 \(2q_i\) 个，各长 \(O(1/q_i)\)。短弧引理给
\[
 \big\|\operatorname{Law}_N(D_{<i}\mid I_H)
             -\operatorname{Law}^{\mathbb T}_{U}(D_{<i})\big\|_{\rm TV}
       \ll \min\big(1,(1+j-i)q_i/L_H\big),
 \quad D_\ell=(d_\ell,d'_\ell).
\]
按概率 \(L_H/(N+1)\) 求和，再用三角不等式以整数真实边际代替 Haar 边际，即得整数版相同 \(\beta_{\rm abs}(i,j)\) 界。只需 \(j\le k\)，因 \(q_k\le2(N+1)\)。此处条件取高词后做真实整数区间计数。无需先对一个短高词使用下限概率，也无均匀椭圆性假设。


**逐条件混合的边界。** 取深度二的 \(d_1=1\) 真柱 \(J=(a,a+\ell)\)，\(\ell=\alpha^2<1/2\)。固定任意远位 \(j\)，令 \(U=2a+\epsilon\pmod1\) 且 \(\epsilon>0\) 足小。过去事件 \(d_1(x)=d_1(U-x)=1\) 恰限制 \(x\in(a,a+\epsilon)\)。在这段内可让 \(d_j(x)\) 恒等为其右极限，从而其该值的条件概率为一。逐腿无条件边际概率一致远离一，故对所有 \(U\) 统一的 \(\phi\)-混合系数无随间距衰减的上界。这是平均总变差适用而统一初始条件耦合受阻的具体例子。

上述圆周组型可以用于固定有限个平移或反射。相对第一腿，把每条附加腿的低词与第一腿的线性组合列为整数差或和，候选数仍一律 \(O(1)\)。固定这些整数及末旗后，第一腿的合法词仍由一组整数区间的交给出。该延伸给混合，若需多腿全格点极限须另验证相位包络及其非退化方向。

## 2. 累积量、方差下界及 Fourier 反演

固定 \(r\ge2\)，把任意一组 \(r\) 个有界数字坐标按深度排序，选最大相邻距离 \(d\) 分为两组。以位置分组的独立乘法律替换联合矩，所有跨组混合矩变化 \(O_r((1+d)\alpha^d)\)。用矩到累积量的有限分拆公式，独立替代的混合累积量为零，所以原联合累积量也是 \(O_r((1+d)\alpha^d)\)。对所有位置求和，固定首位时最大间距 \(d\) 的其余间距有 \(O_r((1+d)^{r-2})\) 种，得 \(O_r(k)\)。特别地任一块的中心化二阶矩是 \(O(B)\)，四阶矩 \(O(B^2)\)，其中 \(B\) 为该块长度。大的 \(r\) 始终固定。

**全频输入。** 取 v0.51 的固定阶 \(s=4\)。长度 \(H=N+1\) 的整数归一化 cube sum 对每个实数字相位对的绝对界是 \(C H^{-c\max_a\|\theta_a\|^2}\)。其完整盒证明亦可把丢弃盒的 \(H^{-1/2}\) 单列，常数和相位无关。对整数分布的 Fourier 角 \(t=2\pi\theta\in[-\pi,\pi]^2\)，将 \(F=\mathbf1_{[0,N]}\mathrm e(\theta_1 z(\cdot)+\theta_2z(N-\cdot))\) 零延拓到整数代表之间没有 cube 环绕的循环群，群阶与 \(H\) 同阶。群均值的模由 \(U^s\) 控制，转换正规化只付固定常数和 \(2^s\) 次根。因此
\[
 |\mathbb E e^{it\cdot S_N}|\ll e^{-c k|t|^2},\qquad -\pi\le t_a\le\pi .
\]
圆周版直接以 \(U^s\) 控制 Haar 均值，同形成立。取任一单位向量 \(u\)，在 \(t=T u/\sqrt{k}\) 处以固定足大的 \(T\) 令包络 \(<1/2\)。另一方面中心化实部至少 \(1-\frac{T^2}{2k}u^T\Sigma_Nu\)，所以 \(u^T\Sigma_Nu\gg k\)。允许 Fourier 包络的常数前因子大于一，不影响这一步。上界来自混合。 [Zeckendorf 整数全相位估计与循环嵌入](<E:/code/chen/新论文成稿/12_Ostrowski进位谱隙与共振/研究记录/chen_exact_rosser_proof_v0.51.tex:2318>) [整数盒损失的原始记账](<E:/code/chen/新论文成稿/12_Ostrowski进位谱隙与共振/研究记录/chen_exact_rosser_proof_v0.51.tex:9713>)

由标准化的真均值、协方差及 \(r\ge3\) 的 \(O_r(k^{1-r/2})\) 累积量得 CLT。下面给局部误差率的直接证明。分成长度 \(B\asymp\sqrt{k}\) 的保留块及每缝 \(L\asymp\log k\) 个被丢位，允许最后一个保留块缩短。令 \(\beta_{\rm abs}(L)\ll (1+L)\alpha^L\)，取 \(L\) 常数足大使 \((k/B)\beta_{\rm abs}(L)=O(k^{-3})\)。删项在中心化及除 \(\sqrt{k}\) 后的 \(L^2\) 成本是 \(O(\sqrt{L/B})\)。逐块接上其独立边际时，合计 TV 成本为 \(O((k/B)\beta_{\rm abs}(L))\)。独立块三阶绝对矩之和经归一是 \(O(\sqrt{B/k})\)。Taylor 展开各特征函数到二阶，与各自的高斯特征函数相乘比较，补一个 \(O(|t|^4 B/k)\) 项。全行协方差和独立块协方差和的差为 \(O(k L/B)\)，因为任意丢位协方差行的绝对和有界，跨不同保留块的项可按边界加总，每条边界的跨项和由 \(\sum_{d\ge1}d(1+d)\alpha^d<\infty\) 控制。故
\[
 \left|\mathbb E e^{it\cdot(S_N-\mu_N)/\sqrt k}
          -e^{-t^T(\Sigma_N/k)t/2}\right|
 \ll |t|\sqrt{L/B}+|t|^2 L/B+|t|^3\sqrt{B/k}
                     +|t|^4 B/k+k^{-3}.
\]
在 \(|t|\le\sqrt{A\log k}\) 积分该界，在外部用全频指数包络及 \(\Sigma_N\gg k I\)。Fourier 反演变量换为 \(t/\sqrt k\)，行列式 \(k^{-1}\) 给上述二元点误差率。高斯和在整个 \(\mathbb R^2\) 反演，原格点在基本频域反演。统一性对所有格点和目标同时成立。

写 \(g_{\Sigma}\) 为中心高斯密度，同样得到任意整数模 \(m\ge1\) 的包装轮廓
\[
 \mathbb P(S_N\equiv a\bmod m)
 =\sum_{b\equiv a\bmod m}g_{\Sigma_N}(b-\mu_N)
         +o(k^{-1}+m^{-2})
\]
对 \(N,a,m\) 一致。取任意固定 \(0<\gamma<1/8\)，在以 \(\mu_N\) 为中心的宽 \(k^{1/2+\gamma}\) 方盒内，每个类至多有 \(O(k^{2\gamma}(1+k/m^2))\) 格点，逐点应用误差率。外部概率由固定足高的偶数矩压到 \(o(k^{-1})\)，高斯尾指数小。当 \(m=o(\sqrt k)\) 时 Poisson 求和给相对误差 \(o(1)\) 的 \(m^{-2}\)。当 \(m\asymp\sqrt k\) 时保留实际均值和协方差进入包装高斯。这一推论是整数均匀测度，素数加权另需近频输入。

## 3. 整数与圆周协方差全深度只差 \(O(1)\)

令 \(U=N\alpha\)、\(q_{k-1}\le N<q_k\)。用全整数区间对深度 \(j\) 共柱应用短弧引理，深度 \(j\) 前缀的 TV 差为 \(O(\min(1,(1+k-j)\alpha^{k-j}))\)。均值逐位求和只付 \(O(1)\)。对于位置 \(i\le j\) 的任一对坐标，其协方差差一方面由该前缀 TV（深度取 \(j+1\)）控制，另一方面由两个过程共同的混合界控制。因此总差由
\[
 \sum_{d\ge0,h\ge0}
 \min\big((1+d)\alpha^d,(1+h)\alpha^h\big)<\infty
\]
给出，这里 \(d=j-i\)、\(h=k-1-j\)。求和有限可用两项乘积平方根上界。于是 \(|\mu_N-\mu_{k,U}^{\mathbb T}|+\|\Sigma_N-\Sigma_{k,U}^{\mathbb T}\|\ll1\)。

类似地，若 \(\|U-U'\|\ll q_k^{-1}\)，对位置 \(j\) 之前的圆周词，反射腿只在 \(O(q_{j+1})\) 个真柱边界邻区变化，概率 \(O(q_{j+1}\|U-U'\|)\)。同样和混合界取小者双求和，得 \(\|\Sigma_{k,U}^{\mathbb T}-\Sigma_{k,U'}^{\mathbb T}\|\ll1\)。单腿的确切转移是 \(P(0\to1)=\alpha^2\)、\(P(1\to0)=1\)，第二特征值 \(-\alpha^2\)。所以
\[
 \mu_N=\mu k(1,1)+O(1),\quad
 (\Sigma_N)_{11}=(\Sigma_N)_{22}=\frac{k}{5\sqrt5}+O(1),
 \qquad \mu=\frac1{1+\varphi^2}.
\]
方差常数来自 \(\mu(1-\mu)(1-\alpha^2)/(1+\alpha^2)=1/(5\sqrt5)\)。初始分布到稳态的逐位边际误差几何衰减，协方差按第二特征值传播，因此累计余量有界。


同一论证适用于任意固定阶。对 \(r\) 个位置，前缀差由最大位置距终点的深度控制，联合累积量差又由最大相邻间距的混合控制。固定最大位置与最大间距 \(d\) 后仅有 \(O_r((1+d)^{r-2})\) 种间距表。两个几何因子的乘积平方根仍可双重求和，故任一固定阶的完整和累积量在整数与 Haar 之间差 \(O_r(1)\)。在 \(\|U-U'\|\ll q_k^{-1}\) 时，两个圆周版也有相同 \(O_r(1)\) 稳定性。

## 4. 交协方差的目标依赖

**Fibonacci 目标。** \(N=q_j\) 时 \(U=E_j\pmod1\)，所以 \(\Sigma_N\) 与深度 \(k=j+1\) 的圆周 \(U=0\) 版只差 \(O(1)\)。直接算 \(U=0\) 的条件真柱，在组型 \((h,b,b')=(\varphi,0,0)\) 时，第一余坐标 \(r\in(0,\varphi)\) 均匀。经数字更新后，返回此态的两种独立完整周期为

| 概率 | 周期长度 | 两腿累计数字 |
|---|---|---|
| \(p=2\alpha^2=3-\sqrt5\) | 2 | \((1,0)\) 或 \((0,1)\)，各半 |
| \(q=\alpha^3=\sqrt5-2\) | 3 | \((1,1)\) |

第一行由 \(r\in(0,\alpha)\) 或 \(r\in(1,\varphi)\) 产生，下一态 \(h=-1\)，两腿位皆零后返回。第二行 \(r\in(\alpha,1)\)，下一态 \(h=\alpha\) 双旗一，再有两次双零返回。起始深度一，\(h\) 取 \(0\) 或 \(\varphi^2\)，双旗零。后一初态两步进入再生态。前一在双零分支按概率 \(\alpha\) 自循环，退出后经过固定两步进入再生态。各正长子区间的线性更新把均匀律送入完整下一组，故返回时恢复相同条件均匀律。

周期长度 \(L\) 期望为 \(2p+3q=\sqrt5\)。和方向的周期奖励为 \(L-1\)，差方向的周期奖励为均值零的 \(\pm1,0\)，两者的单位长度渐近方差分别为
\[
 v_+=\frac{pq}{5\sqrt5},\qquad v_-=\frac{p}{\sqrt5}.
\]
证明可用周期累计长度第一次超过观察终点的停时，对中心奖励使用鞅二阶等式。停时的期望除以 \(k\) 趋 \((\mathbb E L)^{-1}\)，截断周期奖励有界，前段进入时间有几何尾，对方差影响 \(o(k)\)。从和、差方差作差除以四，得到
\[
 \frac{(\Sigma_{q_j})_{12}}{j}\longrightarrow
  \kappa_{\rm Fib}:=\frac12-\frac{13}{10\sqrt5}<0 .
\]
此子列可取 \(q_j\) 偶数（每三个 \(j\) 有一个）。

**交协方差有界的目标。** 设 \(C_k(U)=\operatorname{Cov}(S^{\mathbb T,1}_{k,U},S^{\mathbb T,2}_{k,U})\)。它是中心化数字和在圆周上的自卷积，故连续且 \(\int_\mathbb T C_k(U)\,dU=0\)。每 \(k\) 有一个零点 \(U_k\)。Fibonacci 块 \([q_{k-1},q_k)\) 中的偶整数的 \(N\alpha\) 轨道是一个 \(O(q_k^{-1})\)-net。取 \(2\alpha\) 的分母长子段与有理均匀网格比较即得。选择 \(N_k\) 使 \(\|N_k\alpha-U_k\|\ll q_k^{-1}\)，利用第 3 节的两条稳定性得到 \((\Sigma_{N_k})_{12}=O(1)\)。这给出与 Fibonacci 目标不同的协方差极限，排除实际协方差可以统一以固定矩阵替代。

**典型偶目标。** 对整数 Fourier 频率 \(h\ne0\)，\(d_j=1\) 的真柱为 \(V\in[q_j,q_{j+1})\) 的同区间平移，长度 \(e_j\)。用几何和及真区间 Fourier 长度界可得
\[
 |\widehat{d_j}(h)|\ll
 \min(e_j,|h|^{-1})\min(q_{j-1},|h|)
 \ll \min(|h|/q_j,q_j/|h|).
\]
所以中心化位和 \(Z_k^0\) 的 Fourier 系数在全 \(h\ne0\) 一致有界。因 \(C_k=Z_k^0* Z_k^0\) 且 \(\|Z_k^0\|_2^2=O(k)\)，有 \(\|C_k\|_2^2=\sum_{h\ne0}|\widehat{Z_k^0}(h)|^4=O(k)\)。从深度 \(k\) 裁掉最高 \(A\log k\) 位，交协方差改变 \(O(\log k)\)。新深度 \(j\) 有 \(\operatorname{TV}(C_j^2)\ll j^3q_j\)，用 \(\|C_j\|_\infty\ll j\) 与 \(Z_j^0\) 的 \(q_j\) 个跃迁。对偶目标块以 \(2\alpha\) 的常规旋转 discrepancy 平均 \(C_j^2(N\alpha)\)，误差 \(O(kj^3 q_j/q_k)\)，取 \(A\) 足大使其有界。因此每个 Fibonacci 块内，偶 \(N\) 的平方交协方差平均 \(O(k)\)。归一交协方差在偶目标密度意义下趋零，同时 Fibonacci 子列留下非零极限。

**一段连续可达值。** 对任何固定 \(0<\vartheta<1\)，令 \(h=\lfloor\vartheta k\rfloor\)，把圆周目标 \(U\) 限在原点附近长度 \(\asymp e_h\) 的弧 \(J_h\)。最低 \(h\) 位的交协方差为 \(C_h(0)+O(1)\)。在高段起点留 \(L\asymp\log k\) 位间隔，低、高的跨项总和有界，中间位整体代价 \(O(\log k)\)。取高段中心位和 \(A_{h+L,k}(x)\)，其自卷积在 \(J_h\) 的均值为 \(O(k^2(1+L)\alpha^L)\)。理由是对每个 \(x\)，一腿深度 \(h+L\) 以后的全尾事件在 \(J_h-x\) 内的条件律距 Haar 为 \(O((1+L)\alpha^L)\)。这由第 1 节圆周分组去掉第二腿，逐真柱类进行同一短弧计数，然后除以 \(|J_h|\asymp e_h\)。该卷积连续，从而在弧内有点令绝对值不超过均值绝对值。用偶 \(N\) 轨道替代目标，再按第 3 节稳定性比较完整协方差，得到 \((\Sigma_N)_{12}/k\to\vartheta\kappa_{\rm Fib}\)。

## 5. 适用边界及一手研究

全区间条件有实质内容。令 \(N=2q_K\)，只在对称窗 \([q_K-q_h,q_K+q_h]\) 取均匀点，其中 \(h/K\to\vartheta\in(0,1)\)、\(K-h\) 为偶数。对 \(1\le j\le q_h\)，有
\[
 z(q_K-j)=(K-h)/2+z(q_h-j),\qquad z(q_K+j)=1+z(j).
\]
第一式用 \(q_K-q_h=q_{K-1}+q_{K-3}+\cdots+q_{h+1}\) 的固定高字，第二式的最高一位与 \(j\) 的最高位有至少一个零相隔。左右半窗分别给中心化差方向 \(\pm (K-h)/2+O_{\mathbb P}(\sqrt h+1)\)。对称性给真实差均值零，且差的方差以 \(((K-h)/2)^2\) 为首项。实际方差标准化后，差趋于等权 \(\pm1\)。所以任意子区间的结论即使在 \(\log|I|\asymp\log N\) 时也有反例。全区间的效应来自一行内高词块的计数规律。

- Hosten 的 Proposition 19 给一条 Zeckendorf-adic 齐次数字链的 \(\phi\)-混合界 \(2\varphi^{-2r}\)。Theorem 6 的 \(\alpha\)-混合针对先固定正移位 \(r\)、再把 \(z(n+r)-z(n)\) 分成 \(r\) 的 \([10]\) 块作用；其估计按块数距离，且对 \(r\) 一致。论文把 Zeckendorf 正移位方差估计及相应 CLT 留为后续。固定反射的两腿共同真柱，及其随目标改变的协方差，超出这些定理的观测对象。 [Hosten，JIS 2024 原文，Proposition 19 和 Theorem 6](https://cs.uwaterloo.ca/journals/JIS/VOL27/Hosten/hosten5.pdf)
- Dolgopyat–Sarig 的 Markov array 工具以统一椭圆性得到指数混合，Theorem 2.3 处理中心化后方差发散的有界标量累加量，格点版 Theorem 4.2′ 另有 hereditary 和 irreducible 等条件。这里的输入来自真柱组合及旋转 discrepancy，使用原始概率平均的总变差，可以容纳近空双柱。方差下界和二维无峰由精确数字相位估计给出。 [Dolgopyat–Sarig 原刊专著](https://link.springer.com/book/10.1007/978-3-031-32601-1) [作者版 §1.2、Theorems 2.3 和 4.2′](https://math.umd.edu/~dolgop/MC-LLT-Monograph9.pdf)
- Wolfgang Steiner 的 Theorem 1 其实已覆盖 Fibonacci 目标上的负相关常数，经过如下换元。按通常 Fibonacci 下标 \(F_2=1,F_3=2\)，记 \(T_m=F_m-2=\sum_{j=2}^{m-2}F_j\)，\(z_{\rm lazy}\) 为同一数的 lazy 数字和。若 \(n\ge F_{m-2}-1\)，则 \(T_m-n<F_{m-1}\)，把该数的 greedy 词补到位置 \(m-2\) 后逐位取补，得到 \(n\) 的 lazy 词。补词无相邻零，因而满足 Steiner Lemma 1 的禁字 \(100\)。若 \(n\le F_{m-2}-2\)，则 \(T_m-n=F_{m-1}+(T_{m-2}-n)\)，反射的 greedy 词首位取一后递归。全区间内因此有 \(z(T_m-n)=m-3-z_{\rm lazy}(n)-R_m(n)\)，递归次数 \(R_m(n)\) 的尾为 \(O(\varphi^{-2r})\)，所以余项在 \(L^2\) 有界。Steiner 的协方差计算给 greedy/lazy 相关 \(9-5\varphi\)，取补后相关变为 \(-(9-5\varphi)=5\sqrt5\,\kappa_{\rm Fib}\)。Hosten Proposition 23 应用于固定 \(+2\) 及二阶矩，足以从 \(T_m\) 移至 \(F_m\)。第 4 节的再生给此特例的直接复核。任意反射目标的共同混合、格点极限及变化的协方差是本轮继续推进的部分。 [Steiner，Fibonacci Quarterly 43 (2005)，Theorem 1、Lemma 1 及 pp.67–68 协方差](https://www.fq.math.ca/Papers1/43-1/paper43-1-8.pdf) [Hosten Proposition 23](https://cs.uwaterloo.ca/journals/JIS/VOL27/Hosten/hosten5.pdf)

- Drmota–Müllner–Spiegelhofer 的 Theorem 1.2 是素数的单腿 Zeckendorf 局部极限定理。§8 的近频由素数样本的单腿矩比较处理。联合固定反射需要控制同一 \(N\) 上的交协方差与全部二维相位。已检索的一手定理中未见这里对全部目标统一的双腿格点结论。 [Drmota–Müllner–Spiegelhofer，Theorem 1.2 及 §8 作者版](https://arxiv.org/html/2109.04068)

## 6. 精确小规模复算

贪心 recurrence 给 \(z(n)=1+z(n-q_i)\)，其中 \(q_i\le n<q_{i+1}\)。以下脚本仅用标准库，输出有理协方差。它核对符号和目标依赖的有限例，并由上文的圆周更新证明极限。

~~~python
from fractions import Fraction

q = [1, 1]
while q[-1] < 75030:
    q.append(q[-2] + q[-1])
z = [0] * (q[-1] + 1)
i = 1
for n in range(1, len(z)):
    while i + 1 < len(q) and q[i + 1] <= n:
        i += 1
    z[n] = 1 + z[n-q[i]]
prefix = [0]
for x in z:
    prefix.append(prefix[-1] + x)

def cov(N):
    size = N + 1
    paired = sum(z[n]*z[N-n] for n in range(size))
    return Fraction(size*paired-prefix[size]**2, size**2)

for j in [8, 12, 16, 20, 24]:
    print(j, q[j], cov(q[j]), float(cov(q[j])/j))
for j in [10, 12, 14, 16]:
    N = min(range(q[j-1], q[j]), key=lambda n: abs(cov(n)))
    print(j, N, cov(N))
~~~

实跑的 Fibonacci 目标 \(j=20,24\) 的交协方差分别为 \(-118309075/119836809\)、\(-7396636417/5628900676\)，除以 \(j\) 后为 \(-.04936258,-.05475193\)。另一列的有限例 \(N=1126\) 的交协方差为 \(-9/1270129\)。Fibonacci 渐近常数约 \(-.08137767\)，该有限检查本身未用作渐近证据。

