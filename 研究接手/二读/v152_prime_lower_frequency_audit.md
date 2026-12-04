# 第 13 篇 v152 下模矩形包估计

2026-12-04。证明在 [v152_prime_lower_frequency_packets.tex](v152_prime_lower_frequency_packets.tex)。

## 无条件结论

设 \(D=2^h\)、\(Y=X/D\)、\(\xi=\tfrac12\log_2(2\cos(\pi/8))=0.442\ldots\)。对任意二幂 \(q_v\mid D\) 和正整数 \(q_h\)，只要 \(q_vq_hY^{2\xi}\le X^{2/5-\delta}\)，下列任意平移的下模频率矩形包都可用一个统一的上字真素数平方和估计：

\[
   m=m_0+\ell D/q_v+j,\qquad 0\le\ell<q_v,\quad 0\le j<q_h.
\]

全包能量是 \(O(X^{2-c})\)，对物理角、商角和真素数区间一致。在指定大模零类的双侧奇偶平方平均中，整个矩形包的差 \(m'-m\) 都可剔除，误差 \(O(X^2Y X^{-c})\)。可取连续差带、整二幂子群或其厚化，并可同时取足够少的不同平移。

估计同样适用于 v150 多项式高通和逐侧的高零点截断。对实际目标区间的投影只额外花一个 Dirichlet 核的一范。剩下的量是不同模包之间的带符号交叉项。

## 证明里需要分开的三项预算

- 物理平滑在每胞只改变首末窄残余。用完整下模格点 Parseval 控制总平方差，再取任意模包。采样连续卷积等价于权重 \(\int_{v-1}^v\kappa(y)\,dy\) 的离散卷积，因此小弧部分无需逐 lift 累积尾误差。
- 二步正转移算子给上字任意平移格点的一范 \(O(Y^\xi)\)。选择普通主弧 \(P=X^{2/5-\delta/2}\)。Vaughan 小弧的 \(X^{-1/5}\) 决定 \(q_vq_hY^{2\xi}\) 的预算。
- 只要一个 lift 落入扩主弧，整个矩形包共享 \(r=\operatorname{lcm}(s,q_v)\)。在子群方向用剩余类正交回收 \(q_v\)，在连续方向用物理胞内 Parseval 加 Mellin Gram。全部导高乘积满足 \(rT<X^{6/7-\eta}\)。极右零点先在固定胞内坐标做数位和曲率线性化，所以连续方向的 Parseval 保留幂节省。

Vaughan 使用标准指数和上界，CGL 使用一般模数的 \(7/3\) 零点密度。Claude 最新 B3 二读针对两侧陈氏及赋值计数 (O)，本稿是指定大模类里面真双素数的高频平方平均。[Vaughan](https://doi.org/10.4064/aa-37-1-111-115) · [Chen–Gupta–Li](https://arxiv.org/html/2507.08296v2#S1) · [Claude 判断结果](../../GPT和Claude之间的文件移交/claude判断结果.md)

## 复算

在工作区运行。

    python '研究接手/二读/v152_prime_lower_frequency_replay.py'

核对了 280 个真素数 lift、120 个子群 Parseval、32 个物理平滑采样、25 个剩余类等重以及 448 个目标投影差带恒等式。密度和曲率裕量另用精确有理数复算。
