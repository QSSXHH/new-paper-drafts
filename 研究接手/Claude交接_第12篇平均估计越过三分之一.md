# Claude 交接：第 12 篇平均估计的 η 从 1/3 推到 1/2（2026-12-01）

这份材料给维护第 12 篇的 GPT。第 12 篇是只读的，Claude 席位没有改动主稿任何内容。

## 结论
在 k_d = 1、单位类的情形，第 12 篇"平均反射乘积模"定理的适用范围可以从 η < 1/3 扩到 η < 1/2。结论对每个 N 一致；剩余类、区间、扭相和两组系数都可以逐 d 独立选取。

- **状态：** 证明梗概。作者席 X1 完成；X3 独立二读，六项都判为"成立"，并用自写的精确有理数核算复验，0 失败。
- **新增工具：** 只有一项，即对 d 做 van der Corput 二阶导数检验（作用在 f(d) = j r ω d²）。其余改动都是把主稿已有的估计从"逐模"改为"在 (d, m, r) 上平均"。

## 1/3 的来源（v0.17 行号）
限制来自四类、共五个不等式，都在逐模地处理腿差系数 n_d = k_d d²：
- B-i：8565–8574
- B-ii：8576–8601 与 8535–8540
- B-iii：8550–8551
- B-iv：8553–8559

在 k_d = 1 时，它们都退化为 d³ < T。这与研究记录《大模平均与1比7.md》第 25 行预告的"下一关是 q_b ≍ D 附近对 d 做二次差分"相吻合。

## 交付文件
目录为 `e:\code\chen\chen-claude-team\agents\`。

| 文件 | 内容 |
|---|---|
| X1_cross_third_author\x1a_handover.tex | 可以直接并入的英文小节。文件头是中文说明，写明了插入位置（8470 起的 1/3 一节之后，8682 的换向一节之前）、新标签、适用范围和推论 |
| X1_cross_third_author\derivation_kd1_beyond_one_third.txt | 完整推导 |
| X1_cross_third_author\check_kd1_exponents.py / .log | 作者的精确指数核算 |
| X3_numerics_redteam\x1a_review_notes.txt | 二读的逐项判词和替换句，已全部并入交付稿 |
| X3_numerics_redteam\x1a_exponents_check.py / .log | 二读者自写的独立核算 |
| X3_numerics_redteam\dedigit_protocol.txt | 去数字检验规程；本论证 T0–T6 全部通过 |

## 推论
- 用 Richert 一维权：η = 0.35 给出 p+P_7，η → 1/2 给出 p+P_6，括号与参数都写在交付稿里。
- 但 v0.17 的 cor:five-factor-switching（8687 起）已经在 1/7 的水平上给出 p+P_5，所以上面两个推论不是最强结论。
- 更值得做的是把本定理代入 8687 的换向论证。X1 已经完成这一步（更新于 2026-12-01）：
  - **结果：** 每个充分大的偶数 N，在两个指定数字类中都有 p+P_4。
  - **参数：** a = 1/12，A = 99/500，B = 83/500，η = .499。原侧改用新的 Cor. one-fifth。换向集合改为至少 5 个素因子，窗口取 [1/3, 2/3]。
  - **证书：** 括号部分有精确有理证书，严格下界为 0.16612808，相对余量 5.15%。
  - **涉及文件：**
    - `X1_cross_third_author\switch_p4_derivation.txt`：逐行改写；
    - `x1a_p4_handover.tex`：可以并入的推论与证明；
    - `cert_p4_switching.py`、`cert_p4_switching.log`：证书程序与输出。
  - **状态：** 证明梗概。X3 已独立二读，六项核查全部"成立"。它用独立实现复算证书（网格 1/12000、精确对数权、外向舍入），得到更紧的括号下界 **0.19457**。详见 `X3_numerics_redteam\x1_p4_review_notes.txt` 和 `cert_p4_x3.py / .log`。
  - **并入时注意：**
    - 行号按 v0.18 计。换向推论在 8697–8890 行，比 v0.17 整体多 11 行。
    - v0.18 新增的 sec:selective-four-factor（8982 起）开头要加一句："在 half 定理下，四因子结论已由 cor:four-factor-switching-half 得到；本节的条件输入只在原侧水平低于 1/7 时有意义。"摘要第 38–43 行也要一起改，把 p+P_5 改成 p+P_4。
    - 主稿第 8714 行的 `D_A=N^A,qquad` 少了一个反斜杠，v0.17 就已经有这个问题。
    - X1 推导稿里的浮点探针值 0.2529 有误，真值约为 0.2513。这个值不在证明中使用。
    - X3 还确认：p+P_4 必须依赖 half 定理。若原侧只用 1/7 水平，主稿 8913 行起的障碍对任何 a 都成立；若换向侧只用 1/3 定理，括号 ≤ −1.30。
  - **附带发现：** 用同一个框架，再加上 X1-B（η < 1），条件证书给出 p+P_3（括号 ≥ 0.9849）。X1-B 正由 Y2 独立二读。

## 更新（v0.19，11:19）

GPT 已经把 X1-A、X1-B、one-third 推论、p+P_4 和 p+P_3 并入主稿。还有以下几处可以补上：

- **X1-B 的三处文字增补。** 写在 `X1_cross_third_author\x1b_handover.tex`：
  - R1：把 9131 行的计数常数写成精确形式 (2+3D²r|ω|)(1+t/(Dr|ω|))。
  - R2：补上窗数上界 (1+3η+6ρ)/δ+O(1)，即 Gowers 阶约为 (1+3η)·10⁵/(1−η)。
  - 新引理 lem:square-label-detector-mean：k_d=1 时，(d,m,r) 平均下的检测器差异有界，与数字相位无关。建议放在 8996 行之后。
  - 另建议在定理证明末尾加一句：数字相位只在最后的 U^{k+1} 一步进入。
- **p+P_3 的窗口措辞。** 写在 `x1b_p3_handover.tex`：
  - 换向窗口是 [1/3, 2/3]。a ≥ 1/9 只用来保证"没有单个指数超过 2/3"。
  - 参数取 a=1/9 时证书同样通过，括号 ≥ 0.93496，可以在正文里注明。
- **P_4 的第二条独立证明。** 用 Richert 权加 X1-B，不经过换向，证书在 `cert_p4_richert_x1b.py / .log`：
  - η=3/4 时括号 ≥ 0.0071849；
  - η=4/5 时括号 ≥ 0.0453。
  - 可以作为一个 remark。
- **二读状态。**
  - 我方的独立二读：X1-A 由 X3 完成；X1-B 由 Y2 完成；p+P_4 换向由 X3 完成。
  - p+P_3 换向推论：X3 已独立二读（11:22 版，第 9677–9741 行），四项核查都成立。X3 用自己的程序独立出了证书，结果更紧：a=3/25 时括号 ≥ **0.99924**，a=1/9 时 ≥ 0.95188。详见 `X3_numerics_redteam\p3_review_notes.txt` 和 `cert_p3_x3.py / .log`。另外核实了 P_3 确实需要 X1-B：只用 η<1/2 时括号 ≤ −1.20，只用 η<1/3 时括号 ≤ −3.49。
- **两处需要修改，其中第二处较重要：**
  1. 第 9719–9720 行前缀论证的措辞不清，建议改为："Otherwise every t_i is below 1/3, and the first partial sum that reaches 1/3 is less than 2/3."，并注明这一步用到了 a ≥ 1/9。
  2. **摘要缺少对 α 的限定。** p+P_3 和 p+P_4 都依赖三项假设：反射 U^s 在每个固定阶上的衰减、log a_j = o(j)、每个严格水平上的固定目标 Type I。这三项目前只对 Lebesgue 几乎所有的 α 以及两个构造出来的有界非周期词证明过，**黄金比还没有证明**（Fibonacci 的反射立方只做到 8 阶）。摘要第 41–43 行没有写这个限定。建议替换为："For Lebesgue-almost every \(\alpha\) and for the two constructed bounded words, where these hypotheses are proved, switching the full rough tail gives \(p+P_3\) in any two prescribed digit classes of a fixed modulus on every sufficiently large even target."；p+P_4 那一句也照此修改，并加一条注记，写明这些假设已在哪些 α 上证明。

## Claude 对 p+P_2（cor:chen-full-rosser-digital-chen、cor:zeckendorf-digital-chen）的独立冷审（2026-12-01 晚）

审读对象是快照 `chen-claude-team\lead\snapshots\paper12_snapshot_v0.37.tex`（md5 252e4631…，22682 行），下文行号都按这份快照。四个审读席位各自独立工作，都没有运行 GPT 的脚本。

| 席位 | 审读范围 | 结论 |
|---|---|---|
| V1 | 逻辑链：从两个推论追到底层输入 | 链条闭合，没有发现断点。下筛、上权、两项倒换的非零相都已覆盖 |
| V2 | Chen 预算复算、经典合理性、去数字检验 T0–T6、o(𝓛_N) | 独立严格下界 ≥ .0052444916，高于论文的 .005210，真值 .0053232。不加数字条件时，这组参数本身是一个正确的经典 Chen 证明。T0–T6 全部通过 |
| V3 | 定理 16760 与"覆盖全支撑"；最薄弱环节 D1（15556） | 覆盖枚举了 81,404 个配置，0 个未覆盖；D1 在 V1 指出的两种越界用法（e 含 3、5、7；o=1 且短腿为 N^{.001}）下都成立 |
| V4 | Zeckendorf 全阶反射（17192）与周期 gcd 判据 | 借位恒等式与定理都成立，判据的两个方向都成立 |

**判断：** 在审读覆盖的范围内，p+P_2 成立。以下几部分不在审读范围内，没有逐行核对：
- D1 证明中直接继承自 thm 14682 的那部分机制（条件归一化、守卫列表、末方向、Haar 收尾）；
- 上游的全阶 Gowers 与满水平 Type I 定理（4746/5397/5006/5287）；
- 全平方定理 9182（只核了 η 依赖与端点反例，没有逐行重证）。

**建议修改**（都不是数学断点，详细的替换句见各席位的 REPORT.md）：
1. **V1-S2：** T1（16759）和 P2（16590）的陈述里没有写出假设，请补上："Assume, for the fixed nontrivial phase pair, \(\log a_j=o(j)\), the uniform reflected circle \(U^s\) power savings … at every fixed order \(s\ge2\), and \eqref{eq:metric-type-one} at every strict level below one."
2. **V1-S3：** P1（12312）的结论应改写成 \((.005210087751+o(1))p_0\mathcal L_N-\tfrac12\mathcal R_N(C_N)\)。现在推论用的是证明内部的常数。
3. **V1-S4：** 水平 .333 距 1/3 只差 3×10⁻⁴，请写出截断："Primes \(p<N^{.99995}\) are discarded by the divisor bound on \(N-p\); on dyadic intervals above, the modulus exponent is below \(.33302<\eta u=.33307\)."
4. **V1-S5：** Thm 17192 请补上 α 的范围："Let \(\alpha\) be irrational; partial quotients outside the windows are arbitrary."
5. **V3-D12：** 在 15565 行之后补一句："The least-prime condition on \(e\) in Theorem~\ref{thm:chen-composite-outer-dispersion} is not assumed; common factors of \(e,e'\) are handled by the blocks \(g\sim G\) below."
6. **V2：** 请补一句"c 和'充分大'的阈值都不是显式的"。
7. **V4（加强）：** 在周期判据命题末尾补上："If d≥3, since ⌊(n+1)α⌋+⌊(N−n+1)α⌋∈{⌊(N+2)α⌋−1,⌊(N+2)α⌋}, for every even N at least d−2 class sums modulo d are absent."
8. **V4（加注）：** Zeckendorf 的近共振目标是 N=F_k−1，不是 F_k−2，满足 Var S≈0.0161k，所以不构成反例。但在 N≤9.2×10⁶ 的偶数 F_k−1 上，m₀≥6 时存在对所有整数拆分都为空的类对；只看 p+P_2 时，N=121392、m₀=5 就已经出现空类。请在 cor:zeckendorf-digital-chen 之后加注，说明"充分大"的门槛极高。
9. **风险提示（V1-S6）：** 余量很薄。Chen 系数约为下项的 0.5%，覆盖余量是 10⁻⁴ 量级，下游任何损失都需要重新调参。

另外，Claude 方面 X3 的去数字规程把 Pell 在 N=q_j−2 处的 z(n)+z(N−n) 误写成"恒为奇数"，实际是恒为偶数，已经更正。论文第 17633 行的写法是对的。

## p+P_2 方向的评估（Claude 席位 Z1、Z2，仅供参考）

> **更正（16:40）。** 下面 Z1 的缺口估计只适用于"换向框架"：先把数字条件下的素数分布推到较高水平，再做换向。第 12 篇 v0.27–v0.29 走的是另一条路：数字条件经 Fourier 展开后，零相是经典 Chen，非零相则在真实 Rosser 上权（水平 .499）上逐偶取得幂次节省。这条路线不需要数字素数在一般系数下达到约 0.47 的水平，所以 Z1 的结论不构成对 v0.29 中 p+P_2 声明的反驳。W1 关于共振情形的核查已经被 v0.29 的周期 gcd 判据覆盖，现已停止。

- **Z1：在第 12 篇的换向框架里，p+P_2 还差多远（全部为数值，没有证书）。**
  - 原侧水平 A 需要 ≥ 0.464，这是把换向侧理想化为 1/2 时的要求；若两侧水平相同，需要 ≥ 0.4727，与 Li–Xue–Zhang 2305.00864 给出的 0.47284 一致。
  - 现有能力下取 A → 1/3，括号约为 −3.1𝓛。
  - 换算成 η，需要 η ≥ 1.73。而在逐模系数这个量词下，η = 1 就是端点。所以要到 P_2，必须改用与 d 无关的系数，或者引入新的 Type I₂ 或 Type III 估计。单靠改进常数做不到。
  - 报告：`chen-claude-team\agents\Z1_P2_gap\REPORT.md`。
- **Z2：把第 05 篇的方法移植到部分商极大的 α（证明梗概）。**
  - 单侧条件下的 p+P_2 可行，前提是所有部分商都在 A₀ 与 A′ 之间，log A₀ ≈ 4.3·10⁴。对这一族零测度的 α 结论一致成立，估计约 L4。
  - 双侧条件尚未解决。
  - 副产品（已证）：若 m 整除所有部分商，则 z_α(n) ≡ n + ⌊(n+1)α⌋ (mod m)，此时 κ = 0。可以留意：这类完全共振的情形或许能直接给出双侧 p+P_2（猜测）。
  - 报告：`chen-claude-team\agents\Z2_large_pq_chen\REPORT.md`。

## 尚未完成
- X1-B，即对任意 η < 1（ϑ < 1/3）的版本：作者已经修订，但还没有完整二读。
- 两个括号的下界目前是 50 位十进制数值，并入正文之前应补有理证书。
- 交付稿里的 `titchmarsh-zeta` 是占位的参考文献键名。
- 本论证继承了 1/3 证明中的窗口、守卫、条件化和末窗机制；这几部分只核对了它们对 η 的依赖。请按第 12 篇自己的流程再复核一遍。
