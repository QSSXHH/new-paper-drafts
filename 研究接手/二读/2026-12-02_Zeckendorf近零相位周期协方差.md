# Zeckendorf 反射数字和的局部极限与两个周期协方差

令 \(F_0=0,F_1=1\)，第 \(i\) 位权为 \(F_{i+2}\)（\(i\ge0\)），令 \(z(n)\) 为合法无相邻 1 字的数字和。对 \(n\) 在 \([0,N]\cap\mathbb Z\) 上均匀，记 \(S_N=(z(n),z(N-n))\)，\(K\) 为 \(N\) 的位数。取目标从高到低分别为 \((10)^m\) 和 \((100)^m\)。两族的协方差矩阵除以 \(K\) 后，都趋于

\[
\begin{pmatrix}v&c_w\\c_w&v\end{pmatrix},\qquad
v=\frac{\sqrt5}{25},\qquad
c_{10}=\frac12-\frac{13\sqrt5}{50},\qquad
c_{100}=-1+\frac{137\sqrt5}{300}.
\]

两个交叉项符号相反，分别约为 \(-0.081378\) 和 \(0.021138\)。取 \(K\) 为 12 的倍数，两族同位数且都是偶目标。周期 \(10\) 的目标为 \(F_{K+2}-1\)，而周期 \(100\) 的每个取用项 \(F_{3j+1}\) 为奇数，取项数为偶数。由于 \(\log N=K\log\varphi+O(1)\)，用 \(\log N\) 归一也会得到不同的矩阵。下文的有限状态计算同时证明两族各自以实际协方差标准化的联合 CLT 和 LLT。

结合已有的真实低位柱和定量圆周 \(U^2\) 估计，本文末节给出任意整数目标的同一 CLT 和 LLT，标准化使用各自的实际协方差。两个周期的常数由有限进位独立算出。

## 高位加法与进位界

处理第 \(i\) 位之前，已读高位的差记为 \(rF_{i+2}+sF_{i+1}\)。把 \((r,s)\) 当成递推定义的形式系数。若两腿所选数字为 \(x_i,y_i\)，目标数字为 \(t_i\)，置 \(d=x_i+y_i-t_i\)。状态转移为

\[
(r,s;a,b)\longmapsto (r+s+d,r+d;x_i,y_i),\qquad
x_i\le 1-a,\quad y_i\le 1-b .
\]

这里 \(a,b\) 是两腿最近已读的数字。起点为 \(O=(0,0;0,0)\)，最低位处理完后差为 \(rF_1+sF_0=r\)，所以终点条件精确为 \(r=0\)。每个通过的合法路径唯一对应 \((n,N-n)\)。

设 \(\varphi=(1+\sqrt5)/2\)，取 \(A=r-\varphi s\)、\(B=r+s/\varphi\)。逐步有 \(A'=-\varphi^{-1}(A+d)\) 和 \(B'=\varphi(B+d)\)。从顶端展开第一个式子，用 \(-1\le d\le 2\) 和交替几何级数，得到 \(-\varphi^2<A<2\varphi-1\)。在接受终点该式给出 \(s\in\{-1,0,1\}\)，从而 \(|B_{\rm end}|\le\varphi^{-1}\)。

若尚有 \(L\) 个数字，逆推第二个式子得到

\[
B=\varphi^{-L}B_{\rm end}-\sum_{j=0}^{L-1}\varphi^{-j}(x_j+y_j-t_j),
\]

此处三列都按由高到低编号。合法腿的相应带权和至多 \(\varphi^{1-a}-\varphi^{-L}\)，因为在给定前一位 \(a\) 时，最大填法从位置 \(a\) 起隔位放 1，无限几何级数比截断至少多 \(\varphi^{-L}\)。对 \(y\) 同理，对目标可用无条件上界 \(\varphi-\varphi^{-L}\)。故

\[
-((2-a-b)\varphi+a+b)<B<\varphi.
\]

这些严格界也在接受终点成立。由 \(B-A=\sqrt5s\) 得 \(|s|\le2\)，继而 \(|r|\le5\)。脚本在此有限框内按 \(\mathbb Z[\varphi]\) 精确比较，界外状态可删除。任意合法接受路径均保留，保留的每条接受路径仍满足原整数恒等式。

## 周期矩阵与协方差

每块的边赋权 \(X^{\sum x_i}Y^{\sum y_i}\)。只保留从 \(O\) 可达、且可到达接受端的块边界状态。周期 \(10\) 有五态，其中三个 \(r=0,s=1\) 态的整行和接受性完全相同，可合为 \(P\)。其余两态是 \(O\) 和 \(B_0=(-1,0;0,0)\)。按此顺序矩阵为

\[
M_{10}(X,Y)=\begin{pmatrix}X+Y&XY&0\\0&X+Y&1\\XY&0&0\end{pmatrix},
\qquad\text{接受 }O,P .
\]

周期 \(100\) 的八态如下。表内列出全部非零边。

| 状态 | 坐标 \((r,s;a,b)\) | 末态和权 |
| --- | --- | --- |
| \(A_0\) | \((-1,-1;0,0)\) | \(B_0:XY^2,\ C_0:X^2Y,\ D_0:X^2Y^2\) |
| \(B_0\) | \((-1,0;0,1)\) | \(A_0:XY,\ Q:X^2Y\) |
| \(C_0\) | \((-1,0;1,0)\) | \(A_0:XY,\ P:XY^2\) |
| \(O\) | \((0,0;0,0)\) | \(A_0:X+Y,\ O:X+Y,\ P:XY,\ Q:XY,\ G:XY\) |
| \(P\) | \((0,0;0,1)\) | \(A_0:X+Y,\ O:X,\ P:XY,\ Q:XY,\ G:XY\) |
| \(Q\) | \((0,0;1,0)\) | \(A_0:X+Y,\ O:Y,\ P:XY,\ Q:XY,\ G:XY\) |
| \(D_0\) | \((0,1;1,1)\) | \(A_0:1,\ P:Y,\ Q:X,\ G:X+Y\) |
| \(G\) | \((1,0;0,0)\) | \(O:1\) |

接受态为 \(O,P,Q,D_0\)。两图都强连通且有自圈。令块权中的 \((X,Y)=(e^t,e^{-t})\)，置 \(u=2\cosh t\)，谱变量记为 \(L\)。去掉零根因子后，两个特征多项式分别为

\[
\begin{aligned}
P_{10}(L,t)&=L(L-u)^2-1,\\
P_{100}(L,t)&=L^4-(2+u)L^3-2L^2+(2+u)L+u^3-u^2-2u+1.
\end{aligned}
\]

在 \(t=0\) 分别分解成 \((L-1)(L^2-3L+1)\) 和 \((L^2-1)(L^2-4L-1)\)，Perron 根分别为 \(\varphi^2,\varphi^3\)。块矩阵的有限幂在起点与接受向量之间，等于原始数字和枚举。对 \(t\) 小，其首项为解析非零前因子乘 Perron 根的 \(m\) 次幂，其余以固定相对几何率衰减。解析谱分解也适用于所需导数。

由于 \(u'(0)=0\)，记 \(\lambda(t)\) 为 Perron 根，则 \((\log\lambda)''(0)=-P_{tt}/(\lambda P_L)\)。对应每位差向方差为

\[
\lim_{m\to\infty}\frac{\operatorname{Var}(z(n)-z(N-n))}{K}
=\begin{cases}
\dfrac{2}{\varphi^2\sqrt5},&w=10,\\[5pt]
2-\dfrac{5\sqrt5}{6},&w=100 .
\end{cases}
\]

边缘方差对于任意目标长度 \(K\) 都是 \(vK+O(1)\)。全体合法 \(j\) 位字的生成多项式满足 \(Z_j(W)=Z_{j-1}(W)+WZ_{j-2}(W)\)。其主根 \((1+\sqrt{1+4e^t})/2\) 的对数在零点的一阶、二阶导数分别为 \(\mu=(1-1/\sqrt5)/2\) 和 \(v\)。因此全字盒的每边均值为 \(\mu j+O(1)\)，方差为 \(vj+O(1)\)。给定任意 \(N\)，按首次低于目标的位分盒，这一位目标为 1，样本为 0，低于此位的 \(j\) 位字全部允许。此前固定的高数字给均值至多 \(O(K-j)\) 的偏移，各盒权重为 \(O(\varphi^{j-K})\)。剩下恰等于 \(N\) 的单点盒权重为 \(O(\varphi^{-K})\)。全方差公式给出上述统一边缘方差。最后用 \(\operatorname{Var}(z(n)-z(N-n))=2\operatorname{Var}(z(n))-2\operatorname{Cov}(z(n),z(N-n))\) 即得交叉项。

## 两周期的局部极限

两变量的同一谱分解显示协方差矩阵等于 \(K\) 倍上述极限加 \(O(1)\)。两族的两条特征值均严格正。令 \(X=e^{i\theta},Y=e^{i\psi}\)。若带相位矩阵的谱半径等于无相位 Perron 根，则对特征向量用三角不等式和正的 Perron 左向量，得到各边相位与同一个特征相位相容。同起止、同长度的两条路径因而具有相同相位。

- 两图在 \(O\) 的一块自圈各有增量 \((1,0),(0,1)\)，故 \(\theta=\psi\pmod{2\pi}\)。
- 在 \(10\) 图中，\(O\to P\to B_0\to O\) 的三块路径增量为 \((2,2)\)。与三次取 \((1,0)\) 的自圈比较，得到 \(\theta=0\pmod{2\pi}\)。
- 在 \(100\) 图中，\(O\to P\to O\) 有增量 \((2,1)\)。与两次取 \((1,0)\) 的自圈比较，得到 \(\psi=0\pmod{2\pi}\)。

因此离开零点任一邻域后，矩阵幂以固定相对几何率衰减。零点附近将 Perron 根的对数展开至二阶，实部给高斯可积控制。 Fourier 反演给出两周期上的联合 LLT。若 \(\mu_N=\mathbb E S_N\)、\(\Sigma_N=\operatorname{Cov}(S_N)\)，则

\[
\sup_{z\in\mathbb Z^2}\left|\sqrt{\det\Sigma_N}\,\mathbb P(S_N=z)
-\frac1{2\pi}\exp\left(-\tfrac12(z-\mu_N)^\top\Sigma_N^{-1}(z-\mu_N)\right)\right|\longrightarrow0.
\]

## 任意目标的统一局部极限

这部分使用两个已有输入。第一，令 \(q_j=F_{j+2}\)，Zeckendorf 最低 \(j\) 位由 \(n\alpha\bmod1\) 所在的真实柱精确决定，\(\alpha=\varphi^{-1}\)，共有 \(q_j\) 个区间。这里已从 Ostrowski 指标中去掉首个强制零位。若低字值为 \(V\)，最高低位为 \(\iota\)，两个柱端的整数轨道索引是 \(V-q_j\) 和 \(V-q_{j-1}-\iota q_j\)。两者皆负，因为 \(\iota=0\) 时 \(V<q_{j-1}\)。因此非负整数轨道无端点例外。第二，若 \(F_{j,U}(x)\) 是两腿最低 \(j\) 位的相位权，第二腿的圆周参数为 \(U-x\)，那么对所有 \(U\) 和所有实相位 \(\theta=(\theta_1,\theta_2)\)，有

\[
\|F_{j,U}\|_{U^2(\mathbb T)}^4\ll q_j^{-b\lambda},\qquad
\lambda=\max_{a=1,2}\|\theta_a\|^2,
\]

其中 \(b>0\) 固定。两项输入分别见 `thm:structural-reflected-cubes` 证明的真实柱公式和 `eq:zeckendorf-all-order-gowers`。[v0.51 技术稿](/E:/code/chen/新论文成稿/12_Ostrowski进位谱隙与共振/研究记录/chen_exact_rosser_proof_v0.51.tex)

### 指数混合

写 \(T=N+1\)。固定两腿在第 \(i\) 位及更高的字，给出一个整数区间 \(J\subset[0,N]\)。单腿未截断的高字盒长度为 \(q_i\) 或 \(q_{i-1}\)，由紧邻高位是否为 1 决定。两腿取交后的区间数至多为两个分割的切点数之和，即 \(O(T/q_i)\)。给定高字后，\(n\) 在该区间均匀。

令 \(j<i\)，联合最低 \(j\) 位的划分是两个真柱分割的交，含 \(O(q_j)\) 个弧段。设 \(L=|J|\)。当 \(L\ge q_j\) 时，取收敛分母 \(q\asymp\sqrt{q_jL}\)，将 \(J\) 分成长度 \(q\) 的块和一个剩段。每个完整块的旋转点距平移后的 \(q\) 等分网格在 \(1/q\) 内，故每弧计数与长度乘 \(q\) 相差 \(O(1)\)。因此低字条件律与圆周均匀变量所诱导的低字律的全变差距离为

\[
O(q_j/q+q/L)=O(\sqrt{q_j/L}).
\]

当 \(L<q_j\) 时可用平凡界。按高字盒的真实概率平均，用 Cauchy–Schwarz 得到 \(\sum_J \sqrt{q_j|J|}/T\ll\sqrt{q_j/q_i}\)。再用无条件低字律作比较，联合低高字的绝对正则系数为 \(O(\sqrt{q_j/q_i})\)，随间隔 \(i-j\) 指数下降，常数统一于 \(N\)。因此任意位置集合的中心化数字对之和，沿单位方向的方差至多为位置数的固定倍数。特别地，\(\Sigma_N\ll KI\)。

### 全长特征函数的相位一致界

令 \(G(n)=e(\theta_1z(n)+\theta_2z(N-n))\)，\(e(t)=e^{2\pi it}\)。取 \(R=\lfloor T^r\rfloor\)（例如 \(r=1/10\)），并取 \(Q=q_j\asymp R T^\zeta\)。对 \(1\le h\le R\)，平移跨过任一腿高盒边界的相对费用为 \(O(R/Q+R/T)\)。其余点的差相满足

\[
G(n+h)\overline{G(n)}
=F_{j,N\alpha}(n\alpha+h\alpha)\overline{F_{j,N\alpha}(n\alpha)}.
\]

右侧作为圆周函数只有 \(O(Q)\) 个跳点。由收敛分母分块，每弧的整段计数误差为 \(O(\log T)\)，故整段平均可替换为 \(C_F(h\alpha)=\int F(x+h\alpha)\overline{F(x)}\,dx\)，费用为 \(O(Q\log T/T)\)。在 \([0,N]\) 零延拓后，一次 van der Corput 给出

\[
\left|\frac1T\sum_{n=0}^N G(n)\right|^2\ll
R^{-1}+R/Q+R/T+Q\log T/T+\frac1R\sum_{h\le R}|C_F(h\alpha)|.
\]

点 \(h\alpha\) 彼此间隔至少 \(c/R\)，而 \(C_F\) 的 Lipschitz 常数为 \(O(Q)\)。在各点取半径 \(c_0 Q^{-1}T^{-\omega}\) 的互不相交弧，先在每弧积分再求和，得到

\[
\frac1R\sum_{h\le R}|C_F(h\alpha)|^2
\ll (Q/R)T^\omega \int|C_F|^2+T^{-2\omega}
\ll T^{\zeta+\omega} Q^{-b\lambda}+T^{-2\omega}.
\]

取 \(\zeta=\omega=\kappa\lambda\) 且 \(0<\kappa<\min(br/4,(1-r)/4)\)。求固定次方根后，所有项均可吸收入统一界

\[
\big|\mathbb E e(\theta\cdot S_N)\big|\le C\exp(-cK\max_a\|\theta_a\|^2).
\]

这里没有乘在右侧的对数幂，因为样本只含一个固定公差的旋转列。唯一的 \(\log T\) 来自跳点差分，带有固定的幂次节省。

### 实际协方差标准化

取单位向量 \(u\)，将上式用于 \(\theta=B u/\sqrt K\)，其中 \(B\) 为充分大的固定常数。对 \(K\) 足够大，右侧小于 \(1/2\)。中心化不改模值，使用 \(1-\cos x\le x^2/2\) 得 \(\operatorname{Var}(u\cdot S_N)\gg K\)。这就给出一致的 \(cKI\preceq\Sigma_N\preceq CKI\)。

将中心化数字对按位分成长度 \(\lfloor K^{1/3}\rfloor\) 的大块，中间隔开 \(C_1\log K\) 位。间隔及剩段所含位置是 \(o(K)\)，其标准化和在 \(L^2\) 中趋零。指数混合使大块联合律与独立大块的积律全变差趋零，取固定的足够大 \(C_1\) 即可。任意两大块之间的协方差总和为 \(O(K e^{-c C_1\log K})\)，因为对每一位置可按距离求和。独立大块标准化后的总协方差因而趋于 \(I_2\)，各块的确定范数上界为 \(O(K^{-1/6})\)。Lindeberg 定理给出联合 CLT，常数统一于目标字。

最后令 \(v=\Sigma_N^{1/2}\theta\) 对二维 Fourier 反演换元。积分域随 \(K\) 包含任意固定球，中心化特征函数在域内由 \(C e^{-c'|v|^2}\) 支配。结合刚证的 CLT，由支配收敛得到上节同一个 LLT，且对全部整数目标成立。每个格点的反演相位模长为一，故 LLT 误差一致于格点。

## 复算

以下命令用 Python 标准库执行。程序核对了全部 55 个合法八位目标及两个周期各 1 至 5 次重复的整数直枚举。然后在整数 Laurent 多项式和 \(\mathbb Q(\sqrt5)\) 中分别核验两个行列式及协方差。有限枚举用于检验状态转移和端点，周期族的极限由上述 Perron 导数推出。

```powershell
python '研究接手/二读/zeckendorf_periodic_covariance_certificate.py'
```

```text
Exact pair histograms checked for all 55 legal 8-position targets.
10: 5 live states, difference variance/digit = -1 + (3/5) sqrt(5)
10: covariance/digit = 1/2 + (-13/50) sqrt(5)
100: 8 live states, difference variance/digit = 2 + (-5/6) sqrt(5)
100: covariance/digit = -1 + (137/300) sqrt(5)
```
