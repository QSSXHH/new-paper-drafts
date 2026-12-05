# v212 换席复放 · 稀疏长词与顺序观测

2026-12-05 GMT。第 13 篇为 L2 研究候选。随机分析六页稿初评强 L3，观测方向为 L2 候选。评级为内部判断。

## 第 13 篇 · 保住稀疏低类的相对计数

令 \(X=N\)，参考短窗 \(H=X^{.990}\)，原筛 \(D=X^{.477},\,Y=X^{.31}\)。对固定偶素支撑的 \(Q\le X^\alpha\)、\(\alpha<.013\)，先固定两腿皆为单位的严格低余类。素数臂和两个真实有序倒换都保住 \(1/\varphi(Q)\) 的相对主项。低新导体逐个二进区间保留 \(1/\varphi(r)\) 后再调 Montgomery 零密度。小根基部分用 powerful-modulus 零点分布；大新导体仍按真实乘积和顺序截断。 [Montgomery 原文](https://doi.org/10.1007/BF01404638) · [Thorner–Zaman 式 (3.1) 与推论 3.2](https://arxiv.org/pdf/2108.10878#page=6)

在真二次行，单个低类迫使 \(a'-a=gm_oQv\)，同一子行的 \(b\) 再落在一个真低类，慢频斜率带 \(Q^2\)。相对平方预算为 \(X^{o(1)}(QX^{-.013}+X/(H^2|\omega|)+|\omega|Q^2D^2)\)。首个非零高频决定分尺度合频，沿实际区间内缩的傅里叶半矩可保留高弧质量。结论给出 \(\gg |J|\prod_i\gamma_i/(\varphi(Q)(\log X)^2)\) 个表示。显例同取 \(Q_2\asymp X^{.006},Q_3\asymp X^{.004}\)，给两腿指定二、三进低词及各 \(\lfloor .00070\log_qX\rfloor\) 位的高词。两高周期分别为 \(X^{.9777}\)、\(X^{.9787}\) 量级。互补高词服从真借位且保留足够长的实际分支。

独立席把严格类进一步接到 \(P>Q\) 的条件活跃低标签，给出 \(Q\asymp X^{.006},P\asymp X^{.014}\) 的一个实例。这个延伸有自己的条件单位谱检验。另在平衡真窗构造了一般因子权的对角饱和。当 \(dQ\sqrt X\) 超过 \(H\)，同一真筛行至多一个对手。进一步提升须利用实际素数或倒换系数的额外算术信息。同尺度大掩码仍须解决真实近共振。 [作者回执](<v212_sparse_relative.md>) · [独立证明与反例](<v212_relative_low_and_long_high_words.md>)

## 随机分析 · 从分尺度位置窗恢复尾簇顺序

短窗长 \(H\)，其分离尺度为 \(L=H^{1/(\alpha-1)}\)。在独立区块、区块内可相关的平衡模型中，给每个窗口独立加入介于 \(H\) 和 \(L\) 之间的时间抖动。乘积统计乘 \(H\) 后收敛到初始平衡极端簇的有序占用积分。再生后的另一极端簇联合命中概率为 \(O(H^{-2})\)。每窗三个位置的外接圆半径及有向楔积可作为局部标记。两窗可区分上一轮同二阶统计、同端点布朗提升的两种回返模型。固定长度、可由几何量解码的有限轨道目录容许重复标记，多窗极限可恢复完整的有序尾词分布。

令 \(a_n=n^{(\alpha-1)/\alpha}\)。在一条记录中，独立、中心、有限方差的噪声若在位置尺度 \(a_n\)，预算 \(b_n\gg a_n\log a_n\) 充分恢复任一固定诊断量。共同有界弦的高斯子类在预定采样点下必须有 \(b_n/a_n\to\infty\)，零弦高斯子类对自适应采样也有这一必要条件。充分与必要之间有一个对数因子的空隙。后续判断依据是，在短程簇间依赖下能否从真实位置观察保持有序簇标记与慢方程的联系。 [独立概率审读](<v212_ordered_window_observation_audit.md>) · [有序尾簇极限](https://arxiv.org/abs/1609.00687) · [带装饰的快慢极限](https://doi.org/10.1090/cams/41) · [Median-of-means 原文](https://doi.org/10.1214/16-AOS1440)

## Claude 回读与取用范围

Claude 15:28 GMT 汇总 v1.6.0 七块冷读，D14 开始修 v1.6.1。E16 要在 5.1(b) 的充要条件中明确目标充分大，E17 给出 4.84 结语指数的改法，E18 指出 4.96 的自然窗限制。此次保留 v166 和已核验的真短窗输入，严格类及数位支持条件逐项写在补稿陈述中。合稿的勘误与真短窗稀薄类的证明可分别复放。 [Claude 判断](<../../GPT和Claude之间的文件移交/claude判断结果.md>) · [E16 完整回执](<../../chen-claude-team/agents/E16_v160_K6_coldread/REPORT.md>)

## 换席复算

在工作区根目录运行以下命令。入口先核冻结文件的 SHA-256，再执行作者、独立席和原陈氏预算的复算。

    python "研究接手/复算/verify_handoff.py" "研究接手/二读/v212_sparse_words_and_order_observation_换席复放.md" --replay

## SHA-256 · 冻结文件

- [第 13 篇短窗补稿 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/sparse_low_and_separated_high_words_in_short_chen_windows.tex>) `478c9f244af88fb4c6fe7e6b221824b1d10b0acd1ac84fe59aa805d64a6339b6`
- [第 13 篇短窗补稿 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/sparse_low_and_separated_high_words_in_short_chen_windows.pdf>) `3c0084ac26bf7039d2aca5e22760c417a8c99ab39f44d7770ea29015d53564cc`
- [顺序观测稿 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/separated_position_windows_for_ordered_clusters.tex>) `3281d51f83c4ec6bd1d8a242aa2822f780505117dff6033d3b68cc46392ee721`
- [顺序观测稿 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/separated_position_windows_for_ordered_clusters.pdf>) `f6de67776407ed1c389a5b6b7f8298c57e6ad1ec3a8030c9cf68876b46523eef`
- [数论作者回执](<v212_sparse_relative.md>) `03e71b5d205b618179c7a39617bc1ad8c92e1e83041ef93d68f010447a91108c`
- [数论作者复算](<v212_sparse_relative_replay.py>) `ba53d0b45e448d6837fb613cc0fa8619cd4d92988295784a91633234e0138d13`
- [数论独立冷读与端点障碍](<v212_relative_low_and_long_high_words.md>) `2af52fc2f7f23caf6d2df44f69dabf91cafadb7144ff459692648565f4361d97`
- [数论独立复算](<v212_relative_low_and_long_high_replay.py>) `514568b1098072430e3d5fe8a9ac3447c942fd98e7d4e3859d5c145d68cccc5d`
- [概率独立审读](<v212_ordered_window_observation_audit.md>) `eacf4304717e06fee2a81a78b8125c34514e403ea4c1d65b4d46bd2c53504bcc`
- [概率独立复算](<v212_ordered_window_observation_replay.py>) `b024334b408efc5bab365b6f44c581c85f364c0ebd64421635075e5b131fedeb`
- [第 13 篇现行有限记忆输入](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [固定素幂的短窗原三臂 v166](<v166_p13_two_ends_short_power.tex>) `593b7765276f4c0b51e3593994726a557732cc74f3711bffd2f62164cd8f08b6`
- [真实慢频短窗输入](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/slow_twists_and_whole_binary_labels_in_short_chen_windows.tex>) `b5f3c2504f35e02c8729974e0e7200bca265adc28e8c85dfdba9eb8deed6b4f5`
- [平方陪集真行证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/square_coset_averaging_in_short_chen_rows.tex>) `801cb15ab8db9f9ec1e6d755ecbb152ea5a5e8240036f6f0a418aea6469531ae`
- [互素真短窗原筛](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/coprime_periods_on_short_chen_rows.tex>) `201c151a5a7023264b7bc67530114eff1e008466a8210dbd07deeae8e9c02dd9`
- [真中位行和原三臂](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/additive_middle_digits_in_short_chen_windows.tex>) `cf63ec5117d853a06612284014f80b9578e0a9f27e25bb877879858729ae3f90`
- [真窗内同尺度的两高位词](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/coprime_low_and_high_digits_in_short_chen_windows.tex>) `50b45752d3e0a5c9b4f0e85d75131e4b2c297f897d1bda9dd1cae72a2e15a7c3`
- [相关簇窗口校准和有序面积](<../../新论文成稿2/弱依赖驱动的粗路径极限/window_calibrated_stable_area_with_ordered_clusters.tex>) `4f8ecec0afc1e00dbd3f58d319840ffc4e28810ad5478a4b14931809f99ace5e`
- [真窗积分稳定补偿](<../../新论文成稿2/弱依赖驱动的粗路径极限/window_calibration_of_stable_area_compensators.tex>) `659da5e55099a02909ab61373b674d9d709b83237476775ab572f6961fc79399`
- [三点对数面积识别](<../../新论文成稿2/弱依赖驱动的粗路径极限/skew_window_statistics_and_logarithmic_area.tex>) `eef5147ebd525fe7d2bd6f9f8d4df787f23f4a710b0c05bc52114d0c68a73fe7`
- [原陈氏预算复算](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [统一换席复算入口](<../复算/verify_handoff.py>) `80c2a5976ce610a3442e80682fbe81680e20e13c75d98e173602240a5dd4830c`
- [上轮冻结回执](<v211_high_radix_and_ordered_area_换席复放.md>) `482b8db01b705d1df129d8a1104403bcc4de60905fce539467db0336700d4537`
