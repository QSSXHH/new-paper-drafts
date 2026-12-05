# v216 换席复放 · 稀低类陈氏与慢方程跳律

2026-12-05 GMT。第 13 篇为 L2 研究候选。随机分析八页稿初评强 L3，反演生成元作为 L2 工具方向。这是内部评级。

## 第 13 篇 · 同一批稀疏低位类兼容全部指定高位词

对二、三进的两个候选共同深度，若两处都出现过近的非零谐波，消去两次频率里的共同比值后，得到绝对值 \(o(1)\) 的整数。互素的周期增量于是迫使一个进制幂整除非零的短系数乘积，与该乘积更小矛盾。频率盒加倍后，可以同时控制近点之间及其与零点的距离，给出两种逆频率矩的有效界。逐预定严格低类的结论仍处于固定指数 .013 以下。整数选层的阈值有效，普通素数部分的渐近结论仍含 Siegel 阈值。

更长低位的推进来自固定下筛与两个实际倒换的全部符号，再对严格低位余类取均方。取 \(H=N^{.990}\)，高新导子的单个旧特征系数为 \(O(N^{.977+o(1)})\)。保留系数符号后，Parseval 给普通计数的相对均方 \(O(N^{\alpha-.026+o(1)})\)，其中 \(Q\le N^\alpha\)。低新导子按旧原始导子 \(s\mid Q\) 分块，利用零密度的 \(sU^2T\) 底数。两次倒换都固定两个最小素因子，再使用最大素因子的实际截断。高谐波在真实短窗分解成乘法相位和有界变差余项，保留原系数界。

以两个高位词总宽指数 \(W\) 计，每组高词的相对均方为 \(O(N^{\alpha+2W-.026+o(1)})\)。每组高词和实际借位都合在同一批优良低类时，要求 \(\alpha+3W<.026\)。实例取 \(Q\asymp N^{.022}\)，每底高字宽 .00060，选 .98450 或 .98580 共同深度。同一批严格低类容许所有相容高词和够长的真实借位，对每个充分大偶数与给定真窗得到 \(\gg H\Gamma/(\varphi(Q)\log^2N)\) 个 \(p+P_2\) 表示。例外低类的比例 \(O(N^{-.0004+o(1)})\)。大模数下预定任意严格低类的结论仍开放。下一步检验真正的跨模四环节省能否降低例外率或扩大可用模数。 [Ren–Tsang 的零密度原文](https://hub.hku.hk/bitstream/10722/75437/1/content.pdf#page=10) · [Thorner–Zaman 式 (3.1)](https://arxiv.org/pdf/2108.10878#page=6)

## 随机分析 · 从可观测位置窗到慢方程跳跃

全支扩张悬浮的真实位置窗中，复制抖动窗口的联合矩恢复一般可见周期 Lipschitz 轮廓的随机相位律。这里活跃轮廓的直径有统一正下界，允许屋顶序列的终段静默。窗口平移差分恢复最初极端根的可见有序钟及其强度。长时面积平均读出逐屋顶的中心面积速度，\([1,2]\) 的面积积分读出逐簇校准。长短窗的双响应还确定分离指数 \(1/\beta\)，该指数是所有探测响应消失的指数的下确界。这些识别是总体分布意义的结论。

给定粗路径的联合极限，用同一物理钟把布朗通道、装饰面积和慢方程联结。若 \(\Phi_c\) 是沿第 \(c\) 个有序面积簇积分李括号场的跳映射，\(C(c)\) 是该簇可观测的补偿，生成元的跳项为 \(\int[\phi\circ\Phi_c-\phi-\mathcal B(C(c))\phi]\,\nu(dc)\)。逐簇误差在零点为 \(O(r^{2\alpha}+r^{\alpha+\beta})\)，保证绝对收敛。交换两段面积路径的次序可以保留单窗占用、净面积与补偿，同时改变生成元。 [Chevyrev–Friz 的跳粗路径](https://arxiv.org/abs/1704.08053) · [装饰快慢极限](https://arxiv.org/abs/2312.15734) · [有序簇与路径函数](https://arxiv.org/abs/2011.10153)

进一步，在真实加倍悬浮内，对任意有限组选定的 \(k\ge2\)，依靠嵌套交换子构造相同布朗端点提升和全部二阶位置增量统计。对同一个慢方程，各模型的小跳活动指数可分别为 \(1/k\)，另一个成对折返模型输出连续。条件于连续布朗横坐标后，阈值为 \(u\) 的实际大于阈值的跳数乘 \(u^{1/k}\) 几乎处处趋到可写出的正时间积分。下一道验收是针对给定慢方程确定所需的最小数据，并检验有限含噪位置窗对这个跳律的估计能力。统一稿仍以 50 页为上限。

## Claude 回读

已读 15:57 GMT 的 D14 回执。v1.6.1 冻结候选 211 页，38 项必改已落实，摘要和装入等待用户决定。本阶段以独立研究增补方式安置第 13 篇新结果，统一复算同时钉住各项解析输入与第 13 篇现行 TeX。 [Claude 判断结果](<../../GPT和Claude之间的文件移交/claude判断结果.md>)

## 换席复算

以工作区根目录为当前目录运行下面的命令。入口核验冻结文件，再执行三项本轮独立复算及原陈氏筛预算。有限算例复核代数、余类、流和指数，普遍结论见所列证明。

    python "研究接手/复算/verify_handoff.py" "研究接手/二读/v216_rare_low_classes_and_observed_jump_law_换席复放.md" --replay

## SHA-256 · 冻结文件

- [第 13 篇补稿 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/selected_radix_depths_and_rare_low_chen_classes.tex>) `520e009e8a20bd36f7b2d4481a3f5aee1810b7fc9f1f0834fc3625f35c2c5052`
- [第 13 篇补稿 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/selected_radix_depths_and_rare_low_chen_classes.pdf>) `906f4b25da217662ff431b487c6fddf01c5e1f99dc92e0d45e931372e8b69b1b`
- [位置窗和慢方程稿 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/observable_generators_of_ordered_area_limits.tex>) `24566e4e6ae59a177244f92b018f3542680933d2576ff97ea60e8581adcefc7b`
- [位置窗和慢方程稿 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/observable_generators_of_ordered_area_limits.pdf>) `843e31522b5607d30d3d02cd9bbc2432659edc75080346cfca490e338dacb69f`
- [数论作者和主席审读回执](<v216_selected_radix_low.md>) `9bc99fc574e3dd099789b6717c050a404786a186cf9d2f9dfb4fd22b32f98492`
- [数论双帽、原三臂和真借位复算](<v216_selected_radix_low_replay.py>) `92744a9b417235933c4771f3a8a38f2bd9fa928373008a402f4ce8f53a9c632a`
- [概率反演和生成元独立审读](<v216_observable_area_generator_audit.md>) `303c5793bc9e75a9b55ea5c9a3d07d86ad5d52536153d211174b1e4256c1f5ef`
- [概率反演和生成元复算](<v216_observable_area_generator_replay.py>) `a19e91a64909645e4fbb7e5209ef92383b1e22148b8902e0a57b1484c8fc326e`
- [概率嵌套换序和跳活动独立审读](<v216_area_word_jump_activity_audit.md>) `819b2499ce24855845e756904e253be085cbb7fa7d241f78168956b442945e3b`
- [概率交换子流和实窗序号复算](<v216_area_word_jump_activity_replay.py>) `18089d1fb71ef914c261811e5b4a6d47fd641b5e79beadb8ca57e110f2b59954`
- [互素底间距的前一阶段](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/comparable_radix_words_in_short_chen_windows.tex>) `9c91f2e1e0d8d7a3cd80049f840fef008562ee036299744f64e252ac6fc569fb`
- [互素多底整数选层原输入](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/coprime_base_chen_representations.tex>) `81dd6cf3f68830ab4ba437acffbab687566a35711dcef714d63be770600cd5e4`
- [稀低类短窗和真频扭曲](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/sparse_low_and_separated_high_words_in_short_chen_windows.tex>) `478c9f244af88fb4c6fe7e6b221824b1d10b0acd1ac84fe59aa805d64a6339b6`
- [实际高词相对均方](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/typical_high_words_in_sparse_short_chen_windows.tex>) `51a455582165f3ec3b21c52199aec8a0aeefa3db550f46cd47f4745ca4f4e571`
- [固定素幂的短窗原三臂 v166](<v166_p13_two_ends_short_power.tex>) `593b7765276f4c0b51e3593994726a557732cc74f3711bffd2f62164cd8f08b6`
- [真中位行和原正括号](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/additive_middle_digits_in_short_chen_windows.tex>) `cf63ec5117d853a06612284014f80b9578e0a9f27e25bb877879858729ae3f90`
- [全支扩张联合粗路径](<../../新论文成稿2/弱依赖驱动的粗路径极限/calibrated_area_clusters_in_full_branch_suspensions.tex>) `43610a9fb75402e15fc9da611cf81234b79ee89c7a00236a3af536ad6faece6a`
- [加倍悬浮与零净簇的粗路径](<../../新论文成稿2/弱依赖驱动的粗路径极限/observed_area_clusters_in_a_doubling_suspension.tex>) `bc8ef2233ce0ed5f6448878b8d78954915f0259830fa3052052abdd05d51c343`
- [依赖悬浮物理窗](<../../新论文成稿2/弱依赖驱动的粗路径极限/physical_time_tail_clusters_in_dependent_suspensions.tex>) `65e118a5bbacf8574be05073059f6c926b61b9256c439f7e8e7e440f7bbbb7d4`
- [原总体位置窗校准](<../../新论文成稿2/弱依赖驱动的粗路径极限/window_calibration_of_stable_area_compensators.tex>) `659da5e55099a02909ab61373b674d9d709b83237476775ab572f6961fc79399`
- [第 13 篇现行有限记忆输入](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [原陈氏预算复算](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [统一换席复算入口](<../复算/verify_handoff.py>) `80c2a5976ce610a3442e80682fbe81680e20e13c75d98e173602240a5dd4830c`
- [上轮冻结回执](<v215_same_scale_words_and_full_branch_area_换席复放.md>) `9e90742f03417d63b17b6e9f887a41d962efe59b2ff1eb9f042347154f79e4e2`
