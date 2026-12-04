# 第 04 篇二读 · 稀疏目标的真实双窗素数

2026-12-03 GMT。用一个目标集合的高偶矩，同时控制双窗素数次弧、潜在大异常导子的坏目标和数字剩余项。下面保持第 04 篇已审主弧、整数相容质量与两侧非负格胞，并独立核算新增的极大端点量词。 [八页双素数 TeX](<../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/研究记录/非交换反射窗口/binary_goldbach_transfer.tex>) · [旧主弧独立复核](v116_prime_cells_audit.md)

## 1. 同一个高矩怎样用三次

记 \(T=T_X\subset [X,2X]\cap2\mathbb Z\)、\(M_T=|T|\ge1\)，假设对所需的固定 \(\xi>0\)，存在固定偶整数 \(t\ge4\)，有
\[
\int_{\mathbb T}\left|\sum_{N\in T}e(N\alpha)\right|^t d\alpha
\ll M_T^t X^{-1+\xi}.
\tag{1}
\]
若对每个固定 \(\xi>0\) 可各选一个 \(t\)，则下述定理可用于任意固定的底、自动机和 Zeckendorf 余类。偶矩展开说明，对任何子集 \(U\subseteq T\) 和 \(|b_N|\le B\)，其加权和 \(L^t\) 范数至多 \(O(BM_T X^{(-1+\xi)/t})\)。在某个固定类 \(N\equiv a\bmod Q\) 上，把频率索引换成 \((N-a)/Q\)，所有平衡和式的等式条件相同，故同样成立。

对任何 \(F,G\) 且 \(\|F\|_2,\|G\|_2\ll X^{1/2}\log^C X\)，若在 \(E\subset\mathbb T\) 上 \(|F|\ll X^{1-\sigma}\)，记 \(r(N)=\int_E FG e(-N\alpha)d\alpha\)。选各自的复相位使 \(\eta_N r(N)=|r(N)|\)，再交换积分和有限和。对相应的加权目标和 \(K\) 用
\[
\int_E|FGK|
\le \|F\|_{\infty,E}^{2/t}\|F\|_2^{1-2/t}\|G\|_2\|K\|_t
\ll M_T X^{1-(2\sigma-\xi)/t}\log^C X.
\tag{2}
\]
该估计保留相对 \(M_T\) 的小量。只有全局 Bessel 时，得到的 \(X^{1-c}\) 绝对坏集可能覆盖全部 \(T\)。

同一 (1) 也给出对任意 \(1\le d\le X\) 及任意整数 \(a\)
\[
\big|T\cap(a+d\mathbb Z)\big|
\ll_t M_T \left(\frac{X^\xi}{d}\right)^{1/t}.
\tag{3}
\]
理由是子集 \(U=T\cap(a+d\mathbb Z)\) 的傅里叶模在 \(d\) 个 \(j/d\) 处有等高峰。各自取中心宽 \(c/X\)，去常相位后所有相角绝对值 \(\le 2\pi c\)，故高度 \(\gg |U|\)，而相邻峰区间互不相交。该子集的偶矩在下方至少 \(c_t(d/X)|U|^t\)，在上方受 (1) 支配。由 (3) 可直接支付异常导子所需的除数稀释，因而无需单设这一假设。

## 2. 同时端点的纯双素数下界

取第 04 篇已审主弧的充分小固定 \(\rho>0\)，令 \(P=X^\rho\)、\(w=P/X\)，并要求 (1) 的 \(\xi\le\rho/32\)。设 \(\gamma=\rho/(2t)\)。固定平方自由 \(W\ni2\)。除去 \(O(M_T X^{-\gamma/4})\) 个目标，以下断言对所有 \(Q\le X^{\gamma/16}\)、\(\operatorname{rad}(Q)\mid W\)、约化类 \(a_i\)、任意物理窗 \(I_i\subseteq[\sqrt X,2X]\) 同时成立。若 \(N\equiv a_1+a_2\bmod Q\)、\(\ell=|I_1\cap(N-I_2)|\ge X^{1-\gamma/16}\)，则对每个固定 \(\epsilon>0\)
\[
\sum_{\substack{p_1+p_2=N\\p_i\in I_i,\ p_i\equiv a_i\pmod Q}}\log p_1\log p_2
\gg_\epsilon X^{-\epsilon}\frac{Q}{\varphi(Q)^2}\mathfrak S^{(Q)}(N)\ell.
\tag{4}
\]
例外集与窗口及 \(\epsilon\) 无关。

**主弧与大异常导子。** 沿用第 04 篇的商坐标同宽弧 \(q\le P\)、\(|\alpha-u/q|\le w\) 与 Gallagher 导子层 \(P^2\)。纯素数的主弧下界是一个点态估计，未使用 Bessel。该论证在两输入区间长度均 \(O(\ell)\)、实际交叠 \(\gg\ell\) 时同样成立。完备物理积分只看到实际交叠，误差范数只需要每腿长度不超过 \(O(\ell)\)。\(Q\le P^{1/128}\)、\(\ell\ge XP^{-1/64}\) 的两条旧条件在这里都有余量。

若异常导子的有效因子 \(s=r/(r,Q)\) 不超过 \(P^{1/2}\)，旧的正剩余类模型给主项 \(\gg \mu Q\varphi(Q)^{-2}\mathfrak S^{(Q)}(N)\ell\)，其中 \(\mu=\min(1,(1-\beta)\log X)\)。无异常时写 \(\mu=1\)。若 \(s>P^{1/2}\)，沿用 \(r_*=\prod_{p\mid r,\ p\nmid6W}p\gg_W P^{1/2}\) 和排除 \((N,r_*)>\sqrt{r_*}\) 的条件。不再作全局整数计数，改由 (3) 给
\[
\sum_{\substack{d\mid r_*\\ d>\sqrt{r_*}}}|T\cap d\mathbb Z|
\ll_W M_T X^{-(\rho/4-\xi)/t+o(1)}
\ll_W M_T X^{-\gamma/4}.
\tag{5}
\]
这里 \(r_*\) 对固定 \(W\) 的所有模数通用，且 \(r_*\le P^2\ll X\)。留下的目标上，原 Jacobi 局部乘积把异常项总和压到相对 \(P^{-1/4+o(1)}\)。故主弧保住同样的下界，实际上该大导子分支的 \(\mu\) 可取一。Siegel 的下界用于 \(P^2\) 各层，给所需 \(\mu\gg_\epsilon X^{-\epsilon}\)，包括误差比较时取的固定 \(\mu\gg X^{-\gamma/8}\)。

**同时端点的次弧估计。** 原始窗先换成匹配的 \(J_1=I_1\cap(N-I_2)\) 与 \(J_2=N-J_1\)。下面对其内侧的平滑窗估计。取商坐标 \(k_i=(n-a_i)/Q\)，令 \(H=\lfloor X/(QP^{1/4})\rfloor\)。设 \(\kappa_H\) 为长度约 \(H\) 的两个对称均匀概率和的卷积，支撑于 \([-H,H]\)。在每条匹配窗的商坐标两端先各缩去 \(H+2\) 个整数位置，得到内窗 \(L_{i,N}\)，再用
\[
u_{i,N}(k)=({\bf1}_{L_{i,N}}*\kappa_H)(k).
\]
权为非负且不超过一，支撑仍在原窗。各分量窗的平移量在物理坐标仅 \(O(QH)\)，实际相交长度仍为 \(\ell+O(QH+Q)\asymp\ell\)。主弧积分按 \(\kappa_H\) 在这些平移上正平均，保住上一段每对平移窗的下界。

现在只需在 \(\mathfrak m\) 上控制平滑窗。令 \(F_i\) 为 \([\sqrt X,2X]\) 内第 \(a_i\) 类的完整商坐标素数和。对任何所选平滑窗，
\[
F_{i,u}(\alpha)=\int_{\mathbb T}F_i(\alpha+\theta)\widehat u_{i,N}(-\theta)d\theta,\qquad
|\widehat u_{i,N}(\theta)|\ll
m_H(\theta)=\min(X,\|\theta\|^{-1})
\min\{1,(H\|\theta\|)^{-2}\}.
\]
有 \(\int m_H\ll\log X\) 及 \(\int_{\|\theta\|>w/2}m_H(\theta)d\theta\ll(Hw)^{-2}\ll P^{-95/64}\)。为估计某个类对在所有 \(N\in T\) 的最大次弧绝对值，可逐 \(N\) 任选取得最大值的平滑窗与复相位。展开两次频率完成后，目标和系数为
\(\eta_N\widehat u_{1,N}(-\theta)\widehat u_{2,N}(-\theta')\)，其高矩由 (1) 按系数的统一上界 \(O(m_H(\theta)m_H(\theta'))\) 支配。这一步容许窗随目标任意变化。

对 \(\|\theta\|,\|\theta'\|\le w/2\)，原次弧的两个平移落在半宽次弧上。对 \((\alpha+h)/Q\) 使用 Dirichlet 高度 \(\lceil4QX/P\rceil\)，仍有分母 \(>P\) 且 \(O(QX/P)\)。故 Vaughan 的上界 \(XP^{-1/3}\) 在该域一致，用 (2) 取 \(\sigma=\rho/3\)。某一频移超出 \(w/2\) 时，目标和用平凡上界，两素数腿用 Parseval，然后积分 \(m_H\) 的短尾。综上对该类对
\[
\sum_{\substack{N\in T\\N\equiv a_1+a_2\ (Q)}}
\sup_{I_1,I_2}|r_{u_{1,N},u_{2,N}}(N;\mathfrak m)|
\ll M_T X^{1-\gamma}.
\tag{6}
\]
其中短移指数余量为 \((2\rho/3-\xi)/t-\gamma>0\)，吸收所有对数。

以 \(X^{1-\gamma/2}\) 为阈得到每个类对的例外大小 \(O(M_T X^{-\gamma/2})\)。固定素支撑上的模数只有 \(X^{o(1)}\) 个，类对数最多 \(X^{\gamma/8}\) 每模。加上 (5)，全部例外 \(O(M_T X^{-\gamma/4})\)。门槛上主弧 \(\mu\ell/Q\gg X^{1-\gamma/4}\)，故超过次弧阈。原始两个尖窗的真素数计数逐点不小于平滑窗的真素数计数，得到 (4)。

若只需较短的写法，可统一使用物理网格宽 \(X^{1-h}\)，每次向内把两窗端点舍入并损 \(O(X^{1-h})\) 交叠，枚举 \(O(X^{4h})\) 对窗口。此法需 \(h\ll\gamma\) 并把窗与例外节省同时加严。式 (6) 保持同一幂次余量，且避开网格个数。

## 3. 同一批稀疏目标上的数字迁移

第 04 篇 §2 里每个数字条件写为好胞上的 \(A_i^g=\Phi_i+U_i\)，\(\Phi_i\) 为非负常结构值。其同步坏胞剔除是逐目标的整数计数，仍损 \(O(X^{1-b\tau}+\sqrt X)\)；固定深度指数 \(\tau\) 可任意缩小。两侧统一 \(Q=\operatorname{lcm}(W,Q_1,Q_2)\le X^{3\tau}\)，每腿至多 \(X^{4\tau}\) 胞。各胞的单轨素数与整数加扭节省先固定为 \(\sigma_*>0\)，取 \(\tau\) 足够小后，整条 \(U_i\) 及 \(\Lambda_0 U_i\) 的 Fourier 上界仍为 \(X^{1-\sigma_*/2}\)。Zeckendorf 余类仍按同一稿的有限相位和处理。

先取 \(\xi<\min(\rho/32,\sigma_*/8)\)，固定满足 (1) 的 \(t\)，再取 \(\tau<\gamma/1024\) 且满足上述频谱支出。对整数与纯素数两个卷积中的
\[
U_1*A_2^g+\Phi_1*U_2
\quad\text{或}\quad
(\Lambda_0U_1)*(\Lambda_0 A_2^g)+(\Lambda_0\Phi_1)*(\Lambda_0U_2)
\]
分别在全频上应用 (2)。置 \(\gamma_D=\sigma_* /(2t)\)，所得目标 \(L^1\) 误差均 \(\ll M_T X^{1-\gamma_D}\)。故在 \(O(M_T X^{-\gamma_D/2})\) 个例外之外，所有数字卷积误差 \(\ll X^{1-\gamma_D/2}\)。

固定
\[
0<\delta<\min(b\tau/4,\gamma/128,\gamma_D/16).
\]
只保留 \(\ell\ge X^{1-\gamma/16}\) 的单位格胞对，短对的质量至多 \(O(X^{8\tau}(X^{1-\gamma/16}+1))=o(X^{1-\delta})\)。取整误差同样足够小。若原双单位整数相容质量 \(D(N)\ge X^{1-\delta}\)，长胞结构质量 \(\sum\Phi_1\Phi_2\ell/Q\ge D(N)/2\)。把 (4) 逐对以这些非负系数相加，同一目标例外集适用全体窗口与约化类。以 \(\epsilon'\le\min(\epsilon,\gamma_D/16)\) 回填，得到
\[
\#\{p_1+p_2=N:A_i(p_i)=1\}
\gg_\epsilon D(N)X^{-\epsilon}/\log^2 X
\]
及相对例外 \(O(M_T X^{-\min(\gamma/4,\gamma_D/2)})\)。整数相容条件 \(D(N)\ge X^{1-\delta}\) 继续约束短差和数位锁定。

## 4. 可检验目标族和实质适用域

- **一般有限数位积及稀疏非恒定块。** 对混合基数 \(B_j\in[2,B]\)，块 \(D_j\subset[0,B_j-1]\) 有至少两值且差生成 \(\mathbb Z/B_j\mathbb Z\)。给定前块的进位，一个 \(t\) 元正负平衡和式在该块满足指定剩余类的组合数至多
  \[
  B_j^{-1}|D_j|^t[1+(B-1)\vartheta^t],
  \quad
  \vartheta=\max_{j,\ 0<a<B_j}\left||D_j|^{-1}\sum_{d\in D_j}e(ad/B_j)\right|<1.
  \]
  这个最大值可在固定 \(B\) 的有限模式内一次验证。逐块相乘，选 \(t\) 使 \(\log(1+(B-1)\vartheta^t)\le\xi\log2\)，得到 (1)。固定基数固定 \(D\) 时可先平移减 \(\min D\) 并除以所有数位差的公因子。同一个整数平移及伸缩不改全面偶矩；所得块差生成整循环群。这个步骤使用数位差而非数位本身的公因子，例如基 \(6\) 数位 \(\{1,3,5\}\) 有一个模 \(6\) 的非平凡满峰，仿射归约立刻去掉。Cumberbatch 的逐数位高矩方法是先例。有限的非同质块还允许任意安排固定数位与有界空档的自由数位，只要每个分组从具有本基差生成条件的自由低位开始。 [Cumberbatch 原 Lemma 3.1](https://arxiv.org/html/2402.07921#S3)
- **多项式与素数参数。** 对 \(T=\{2\Phi(m)\in[X,2X]\}\)，固定正首项的整数多项式 \(\Phi\) 在大参数区单调，设 \(Y\asymp X^{1/\deg\Phi}\)。Brüdern–Kawada–Wooley 的公式 (7) 给 \(t\) 足够大时的 \(\int|\sum_{m\le O(Y)}e(2\Phi(m)\alpha)|^t\ll Y^{t-(1-\xi')\deg\Phi}\)，\(\xi'>0\) 可固定任小，故 (1) 成立。也可以只收同区间的素数 \(m\)。偶矩对此子集不增，而 \(M_T\asymp Y/\log Y\)，归一化只付多对数，选 \(\xi'<\xi\) 即可。对 \(\Phi(m)=m^k\)，经典 Hua \(2^k\) 次矩已足够，\(k\ge2\)。BKW 的 Theorem 1 已处理没有两侧数字条件的多项式目标。 [BKW，Theorem 1 和 Lemma 1](https://www.math.purdue.edu/~twooley/publ/2000%20arts2.pdf#page=2)
- **真正两侧的例子。** 令 \(T=\{2b^k+2\sum_{j<k}\epsilon_j b^j:\epsilon_j\in\{0,1\}\}\)，固定 \(b\ge3\)、\(X=2b^k\)。维数 \(\log2/\log b\) 可任意小。给两素数腿分别指定 \(s_2\bmod2\) 与 \(s_3\bmod3\) 的任意余类。在各自基数 \(q=2,3\)，每个非平凡模式的数位乘积有正幂节省，因为连续两位的归一化核 \(|A_q(x) A_q(qx)|/q^2\) 的上确界严格小于一，\(A_q(x)=\sum_{j<q}e(j(x+h/q)),\ h\not\equiv0\bmod q\)。把余类指示展开，普通整数平衡卷积可用 (2) 在同一 \(T\) 上核实 \(D(N)=D_{\rm unit}(N)/6+O(X^{1-c})\)，相对坏集仍为幂次。\(D_{\rm unit}(N)\asymp_W N\) 是每个偶 \(N\) 的 CRT 单位质量。故结论给出这批稀疏偶目标中几乎全部的真两素数表示，并保留双侧独立的数字条件。上述多项式与素数参数族上同样可使用这对约束。

## 5. 文献重合和条件边界

Cumberbatch 已证明固定允许数位集的稀疏目标有相对幂次的普通 Goldbach 例外，期刊版为 *Bull. Aust. Math. Soc.* 111 (2025), 469–477。原 arXiv §4.1 已用相位线性化和高偶矩来控制次弧，§4.2 已用除数稀释处理大零导子。这里新加的两个接口是目标高矩自身推出所有类的稀释，以及用逐目标的 Fourier 窗权把同一高矩送入双同余腿与端点极大值。最后一层才加上两个独立数字系的真实单位相容与核验。原 arXiv (2.1) 的分母范围印为 \(q<X\)，按此读 Dirichlet 会覆盖全圆。本回执使用第 04 篇已经核明的 \(q\le P\) 同宽弧，且以 BKW 及期刊摘要明示文献边界，不把排版差异当成结果差异。 [Cumberbatch 已出版结果](https://doi.org/10.1017/S0004972724001096) · [Cumberbatch 原预印本 §4](https://arxiv.org/html/2402.07921#S4)

仅靠 \(|T|\) 或小差集并不能替代 (1)。例如步长 \(d=X^\kappa\) 的单一进程，由 (3) 的峰簇下界有偶矩 \(\gg |T|^t d/X\)，当 \(\xi<\kappa\) 即不满足 (1)。集中在长 \(X^\kappa\) 的单一短段同样由零附近的宽峰阻断任意小 \(\xi\)。任何满足 (1) 的 \(T\) 还须有 \(|T|\gg X^{2(1-\xi)/t}\)，因为平衡碰撞至少有对角的 \(|T|^{t/2}\) 项。该条件精确区分了可用的“低密度但扩展到全尺度”的集合与未控制的指定个别目标。逐个偶数的传统 \(1+1\) 仍留下问题。

## 6. 草稿冷读与新增文献核实

冷读了 `v117_sparse_digit_goldbach_draft.tex` 的第 1–3 节及第 5 节两项应用。物理坐标平滑、真实端点、异常导子和双数字估计均与上面的独立推导吻合。 [稀疏目标 TeX](v117_sparse_digit_goldbach_draft.tex)

- **物理窗与商坐标。** 草稿取物理宽度 \(H=\lfloor XP^{-1/4}\rfloor\)。由 \(n=a+Qk\) 可直接复算 \(e(n\zeta)=e(a\zeta)e(kQ\zeta)\)，因而 Fourier 完成在原来的 \(d\zeta\) 上给出 \(e(a\zeta)F_a(\alpha+Q\zeta)\)。系数的频率仍是 \((N-a_1-a_2)/Q\)。短移 \(\|\zeta\|\le w/(2Q)\) 使 \(\|Q\zeta\|\le w/2\)。长移尾 \((QX/(HP))^m\ll P^{-95m/128}\)，即使 \(m=1\) 也足够，因为草稿的 \(\kappa=(2\rho/3-\xi)/t\le \rho/3\)。两次平滑的非负平均保留逐对主弧下界，表示的实际交叠误差为 \(O(H+1)\)。次弧的同时量词用于内平滑窗，最终真正的尖窗计数用非负性保下界。
- **例外与参数。** \(r_*\) 由异常导子和固定 \(W\) 决定，导子 \(r\) 在 Gallagher 层 \(P^2\) 统一选取。处于大导子分支时由 \(\sqrt{r_*}\gg_W P^{1/4}\) 和 (3) 得相对节省 \((\rho/4-\xi)/t-o(1)>\rho/(8t)\)。窗口参数 \(\beta\le\min(\rho/256,\kappa/64)\) 确保类对取并付至多 \(X^{2\beta+o(1)}\)，故可以取纯素数例外指数 \(\eta=\rho/(8t)\)。用 \(\epsilon'=\min(\epsilon,\kappa/12)\) 比较次弧，主弧指数损失 \(2\beta+\epsilon'<\kappa/3\)。数字端 \(\tau<\beta/32\) 保证增长模 \(Q\le X^{3\tau}\) 在范围内，短胞损失的指数节省 \(\beta-8\tau>3\beta/4\)。草稿的 \(\delta<\min(b\tau/4,\beta/4,\kappa_d/16)\) 足以吸收整数与素数误差，可取全定理异常指数 \(\min(\rho/(8t),\kappa_d/2)\)。
- **文本核对。** 初稿第 206 行的英文应为 `outside the single relative exceptional set`。初稿第 539 行的 sibling 数字谱位置实际在第 2.2 节的例子推论。BKW 的已刊出处为 *Additive representation in thin sequences, II: The binary Goldbach problem*, *Mathematika* 47 (2000), 117–125。初稿给出的 AIF DOI 属于 Brüdern–Perelli 另一篇论文。Byeon–Jeong 第 2 版的多项式目标结果确实对两素数分别指定固定等差类。 [BKW 期刊](https://londmathsoc.onlinelibrary.wiley.com/doi/pdf/10.1112/S002557930001576X) · [Brüdern–Perelli 期刊](https://aif.centre-mersenne.org/articles/10.5802/aif.1621/) · [Byeon–Jeong 原文](https://arxiv.org/abs/1510.04145) · [Cumberbatch 期刊](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/abs/digitally-restricted-sets-and-the-goldbach-conjecture/ECA908616B8D8239FF4673830C71A245)
- **新增先例。** Siddarth Menon 2026-11-27 的 Theorems 1.4、1.8 对固定数位和同余给出相对素数的 Gowers 幂次均匀性，并处理系数向量两两线性独立的线性形式。逐目标反射的系数为 \(1,-1\)，薄目标平均又需要额外的目标集合控制。Menon 的 \(U^2\) 可以供固定数字和例子的单腿谱估计。Bhowmik–Grimmelt 2026-09-23 的第 7 节用核展开相对 \(N\) 的固定光滑纯 Goldbach 权和主弧，其显式零项与本文同余双真窗的均匀下界属于不同量词。 [Menon 原文 §1](https://arxiv.org/html/2611.37382v1#S1) · [Bhowmik–Grimmelt 原文 §7](https://link.springer.com/content/pdf/10.1007/s10476-026-00191-z.pdf#page=32)
