# v145 大模数类的完整二进边际与双奇偶缩减

2026-12-04 GMT。代码与证明为 [单边完整数字和与另一侧掩码](v145_full_binary_marginal_and_masks.tex) 和 [有限复算](v145_full_binary_marginal_replay.py)。模数是每个预先指定的实际底幂 \(D=2^h\le X^\vartheta\)，\(2/3<\vartheta<253/347\) 固定。目标只取 \([X,2X]\) 中的指定偶数类 \(r\pmod D\)，样本规模 \(Y=X/D\)。

## 已证部分与依赖

- 任意固定 \(0<\delta<1/12\)，除了 \(O_A(Y e^{-A(\log X)^\delta})\) 个目标，第一素数的完整二进数位和有逐整数值的高斯渐近式。整数载体正是 \(1+\operatorname{Bin}(K-1,1/2)\)，\(K=\lceil\log_2(X\log^3 X)\rceil\)。底位为奇数条件固定，低字其余位和全部上字在边际载体中独立均匀。结论可换到另一素数。TeX 同时给对数加权和真素数无权的两种主项。
- 若第二素数只观察上字内部至多 \(\kappa\log_2 X\) 个选定位，任意 1-有界观察函数与第一素数完整 Thue–Morse 奇偶有分离主项。误差 \(O(X^{1-c})\)，类内例外 \(O(YX^{-c})\)。取小 \(\kappa\) 后，所有指定数位模式可共用异常集。对数加权主项适用于一般观察，确切模式给每个第一侧奇偶 \(\gg X2^{-m}/(\log X)^2\) 条真素数表示。
- 高角中只把普通侧换成第 04 篇折频主模。其在原物理圆上的非零主弧分母只有 \(s,2s\)，\(s\le P\)，因此主模一范至多 \(P\log^C X\)，不随 \(D\) 放大。全数字侧用不带低字掩码的全局素数相位界。普通误差在每个目标余类用 \(\|\mathcal A_D E\|_\infty\|S_\omega\|_2\) 估计。低角调用 v141 的普通模型和保留低字的矩证明，该段没有使用旧的 \(2/3\) 数位高频输入。
- 普通折频的幂节省来自 \(\vartheta<253/347\) 的固定严格余量和统一 Dirichlet \(7/8\) 无零位。\(\vartheta\) 接近阈值时需要重选普通误差指数、主弧幂与可观察位的 \(\kappa\)。现有论证未取到端点。 [公开 Lean 定理](https://raw.githubusercontent.com/openai/math/adc7f1241b42e322a6451854ab7e4b4c146bf78a/lean/OAI/NumberTheory/DirichletL/Nonvanishing.lean) · [第 04 篇普通折频](../../新论文成稿/04_自动序列的Goldbach问题II：陈氏定理（大论文）/研究记录/非交换反射窗口/ordinary_prime_folds_past_two_thirds.tex)

## 双完整奇偶只剩一项

写 \(w(n)=1_{2\le n\le 2X}\Lambda'(n)\)，\(S_t\) 为加入 \(t(n)=(-1)^{s_2(n)}\) 的素数和。展开两个奇偶指示后，有两个单边带符号的卷积及一个双边带符号的卷积。单边卷积已由一侧折频比较给出逐类幂节省，故双完整奇偶只需再估计固定类中的 \([S_t^2]^\wedge(N)\)。

双边也可先剥去数字主模型。对每格 \(Q\asymp Y\log^3 X\) 的上字 Thue–Morse 相位，普通折频主模插入它以后，v143 大筛主项只付 \(\|\widehat t_Q\|_\infty\) 而未付一范。两个中有一个来自该数字主模的项，都已有逐类幂节省。缺口是两个真实普通行残差加入上字 Thue–Morse 后的乘积。单边误差的同一方法试图支付整个 \(\|\widehat t_Q\|_1\)，没有余量。

## 短间隔条件相关的一个充分条件

对 \(1\le j<R\) 定义唯一需要的一次素数对相关

\[
 C(j)=\sum_n w(n)w(n+Dj)\,t(\lfloor n/D\rfloor)t(\lfloor n/D\rfloor+j).
\]

在每个低字行对上字变量作普通平方展开与 van der Corput，再在所有低字上求和。因 \(n\) 和 \(n+Dj\) 有相同低字，两个低字符号恰好抵消。对 \(2\le R\le Y/2\)，得到

\[
 \sup_\beta\sum_a\left|\sum_k w(a+Dk)t(k)e(k\beta)\right|^2
 \ll XY\left(\frac L R+\frac1{XR}\sum_{1\le j<R}|C(j)|\right).
\]

这比直接要求全部 \(Y\) 条位移的稀疏二次矩更局部。取二幂 \(R\ll B=2^u\ll Y\)。除 \(k\bmod B\ge B-j\) 这个进位边带外，\(t(k)t(k+j)\) 恰等于 \(\psi_{B,j}(k\bmod B)=t(k\bmod B)t((k+j)\bmod B)\)。对 \(j<R\) 以此替换的总平均误差为 \(O(X L^2 R/B)\)，用整数计数即可。因此只要下面的短平均素数对输入，权只观察最底的 \(u\) 个上字位。

\[
 \frac1{XR}\sum_{1\le j<R}\left|
 \sum_n w(n)w(n+Dj)\,\psi_{B,j}(\lfloor n/D\rfloor\bmod B)
     - J_j\mathfrak S(Dj)\,\eta_B(j)\right|\ll \varepsilon_X,
 \qquad \eta_B(j)=B^{-1}\sum_{k<B}t(k)t((k+j)\bmod B).
\]

这里 \(J_j=(2X-Dj)_++O(1)\) 是普通叠长。因 \(Dj\) 为偶数，每个奇的低字及其上字 \(\bmod B\) 都在对应素数对局部模型中等量。\(\eta_B\) 是该模型真实舍入后的数字相关。

整数主项可闭。令 \(\eta(j)=\lim_{n\to\infty}\eta_{2^n}(j)\)，则 \(|\eta_B(j)-\eta(j)|\le2j/B\)（长字和短周期比较只涉及每块的末 \(j\) 个位置）。\(\eta(0)=1,\eta(1)=-1/3\)，且

\[
 \eta(2j)=\eta(j),\qquad
 \eta(2j+1)=-\tfrac12(\eta(j)+\eta(j+1)).
\]

将平方和与相邻乘积和合并，二进扩大时的齐次更新矩阵为 \(\left(\begin{smallmatrix}3/2&1/2\\-1&-1\end{smallmatrix}\right)\)，最大特征模 \(\lambda=(1+\sqrt{17})/4<2\)，边界只是有界常数。故 \(R^{-1}\sum_{j<R}|\eta_B(j)|\ll R^{-(1-\log_2\lambda)/2}+R/B\)。二元奇异级数在这里最多 \(\log^C\log X\)。可以取 \(R=(\log X)^C\)、\(B\asymp R^2\)，只需 \(O(\log\log X)\) 个上字位，也可取 \(R\) 为小固定幂。若素数对输入给任意幂对数小的 \(\varepsilon_X\)，即可给双完整奇偶任意幂对数的类内误差和例外。若给固定幂节省，则三项都可取幂节省。这里仍需要上述素数对比较。

这一输入能直接分辨 v144 的正权 parity proxy。同低字内乘入 Thue–Morse 后，代理变为 \(t(a)t(k)+\epsilon B(a)\)。相关的交叉项在奇低字上相加为零，常数项为 \(\epsilon^2\) 乘普通同低字配对数。其余 Thue–Morse 相关的短平均由上述矩阵界降为小量。即使只看最底 \(O(\log\log X)\) 个上字位，条件相关仍发生 \(\epsilon^2\) 量级偏差。

v144 的高阶目标矩若直接切到这里的输出类，需要把每个平行表示的起点和互补起点限制在 \(a,r-a\pmod D\) 后再作相关。无条件高维移位矩只给全域总和，除以类内样本量会付掉 \(D\)。短平均式把所需额外信息落实在实际的间距 \(Dj\) 素数对及一个固定的小周期上字权上。
