# 第 13 篇 V2 大模零类的 Type I 消去

范围为 \(D=2^h\)、\(Y=X/D\)、\(X^{\theta_-}\le D\le X^{\theta_+}\)、\(2/3<\theta_-\le\theta_+<253/347\)，目标 \(X\le N\le2X\) 且 \(D\mid N\)。此前 v152 删下位差频、v153 删一侧斜条。本轮把原始真素数有符号二次型在物理变量内展开，所得结论无频带宽度限制。以交接日志 2026-12-04 11:40 的 Claude B3G4 为并行对照，它处理低端二值障碍与两侧 \(p+P_2\)。

## 无条件结果

用 \(P(p)=(\log p)1_{p\ {\rm prime}}\)。标量 Type I 是有限除数展开 \(A(p)=\sum_{d\mid p,d\le U}\alpha_dv_d(p)\)，其中系数除数有界，且单变量轮廓的上界与全变差为对数幂。设 \(N=D(n+1)\)。把奇数 \(p=Dj+a\) 的下块与 \(D-a\) 对消后，原始双奇偶符号等于常数 \((-1)^{h+1}\) 乘 \(w_n(j)=(-1)^{s_2(j)+s_2(n-j)}\)。下述估计保留 \(w_n\) 到对 \(p\) 求和。

- **两侧 Type I**。只要 \(U_1U_2\le D X^{-\delta}\)，好目标上的加权和为 \(O(X^{1-c})\)。固定两个除数后，奇数 \(p\) 在一个模 \(2\operatorname{lcm}(d_1,d_2)\) 的进程。每个物理胞用准确的进程计数及全变差给主项和边缘误差，再对胞序列用 v153 的好目标消去。结果覆盖两侧各长 \(X^{1/3}\) 的锚点。
- **一侧真素数，一侧 Type I**。只要 \(UY\le X^{13/30-\delta}\)，同样有 \(O(X^{1-c})\)。固定 \(m\le U\)，余类 \(p\equiv N\pmod m\) 的消去量为 \(O(X^{1-c}/\varphi(m))\)。若余类不互素，只剩底数整除 \(m\) 的素数或素数幂。指数上界取 Chen–Gupta–Li 定理 1.2 的任意模数版本，两个指数基底折为 \(m^{7/3}Y^2\) 和 \((mY)^{30/13}\)。平滑厚度 \(D X^{-\varepsilon}\)，Mellin 截断 \(T=Y X^{8\varepsilon}\)。实部至多 0.51 用粗计数，中段用零密度，极右端和异常实零保留在局部数字抵消中。乘法函数诱导到非本原角色时，原序列只差整除 \(m\) 的素数幂。以 \(\Re s=-1/4\) 结算的余项及 \(s=0\) 的留数都在所需幂次内。沿一个模 \(m\) 的进程至多有 \(O(D X^{-\varepsilon}/m+1)\) 个平移端落过给定的变差点。 [Chen–Gupta–Li 定理 1.2 原文](https://arxiv.org/html/2507.08296v2) · [Helfgott §16 的显式公式](https://webusers.imj-prg.fr/~harald.helfgott/anglais/PartIV.pdf#page=48)
- **例外和全类**。固定 \(\delta>0\) 后同一组 \(O(Y X^{-c})\) 例外可供所有轮廓与模数。例外用逐点 \(X^{1+o(1)}\) 上界，故全类目标 \(\ell^2\) 范数为 \(O(X\sqrt{Y}X^{-c'})\)。\(N=D2^r\) 上 \(w_n\) 是常数，允许一侧常数权时真素数和确实达到 \(N+o(N)\) 的绝对值。 [Konieczny 定理 A 原文](https://doi.org/10.5802/aif.3285)

Vaughan 恒等式允许选 \(U_0V_0Y\le X^{13/30-\delta}\)，留下两侧系数均为 \(R=\mu_{>U_0}*\Lambda_{>V_0}*1\) 的原符号二次型。其与原真素数项之差的全类平方范数为 \(O(X^2Y X^{-c_1})\)。具体用 \(A=\mu_{\le U_0}*\log-\mu_{\le U_0}*\Lambda_{\le V_0}*1\) 及等式 \({\cal B}(\Lambda,\Lambda)-{\cal B}(\Lambda-A,\Lambda-A)=2{\cal B}(\Lambda,A)-{\cal B}(A,A)\)。低位素数项 \(\Lambda_{\le V_0}\) 和从 \(\Lambda\) 换到真素数的差按体量处理。该结果在任何频率投影之前应用。余下双 \(R\) 的交叉包幂节省、已投影各独立频带的强度，以及双边完整二进奇偶联合律均未证。

## 短移位方差核对

对 \(B_{jk}=\varphi(D)G_{jk}(D)-\varphi(d_0)G_{jk}(d_0)\) 沿目标反对角线做零延拓。\(C_u=\sum B_{jk}B_{j+u,k-u}\) 满足精确平方差 \(2(C_0-C_u)\)，未归一参考平方尺度是 \(D^4Y^2\)。每对低位和 \(s,s'\) 下的四个真素数式为 \(Dj+a,Dk+s-a,D(j+u)+a',D(k-u)+s'-a'\)，其中 \(a,s-a,a',s'-a'\) 均为奇数且在 \((0,D)\)。奇素点 \(\ell\) 的局部因子精确等于 \(1+c_\ell(s-s')/(\ell-1)^4\)，2 处因子为 16。它们对 \(u\) 完全不变。实区域变化相对为 \(O(H/Y)\)，其中 \(H\) 是短移上界。逐低位和、逐短移若有一致的 \(O(D^2Y^2X^{-\eta})\) 普通四素数渐近误差，乘外层 Euler 函数并求和后便得到 v153 所需的幂节省。这里只建立充分条件。

Tao–Teräväinen 定理 1.6 的误差是全盒 \(N^d(\log\log N)^{-c}\)，常数依赖固定系数界。Menon 定理 1.4 对固定线性部给相对真素数的数位限制幂误差，指数也依赖该界。Matomäki–Shao–Tao–Teräväinen 推论 1.9 在其短区间长度给有界线性部的渐近输入。当前四式线性部含 \(D\asymp X^\theta\)，盒为 \(Y\times Y\times D\times D\)，所需误差与这些定理的明确量词有实质差别。 [Tao–Teräväinen 定理 1.6](https://arxiv.org/html/2107.02158) · [Menon 定理 1.4、1.8](https://arxiv.org/html/2611.37382v1) · [Matomäki–Shao–Tao–Teräväinen 推论 1.9](https://www.cambridge.org/core/journals/forum-of-mathematics-pi/article/higher-uniformity-of-arithmetic-functions-in-short-intervals-i-all-intervals/6DF08E2A3EFABB2DD0DA6CDA38649B18)

## 复算

运行 `python '研究接手/二读/v154_prime_type_i_reflection_replay.py'`。

脚本核对完整二进进位、带端点的 CRT、Vaughan 在指定目标类的精确符号恒等式、真实素数的同余支集、四点相关与平方差，以及奇素点因子对移位的不变性。形式复算给 \(\log p\) 代入整数 \(p\) 保持卷积恒等式精确，解析估计在 TeX 中按实际 \(\log p\) 证明。本轮改动限于 `v154_prime_*` 独立文件。
