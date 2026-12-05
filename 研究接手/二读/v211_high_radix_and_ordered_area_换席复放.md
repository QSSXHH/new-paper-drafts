# v211 换席复放 · 同尺度高位与有序面积

2026-12-05 GMT。第 13 篇总体为 L2 研究候选。随机分析七页稿初评强 L3，有序极限与观测方法为 L2 方向候选。以上为内部学术判断。

## 第 13 篇 · 互素低位权和同尺度二、三进高位

在 \(H=N^{.990}\) 的真实短窗和原有 CRT 行，把低周期乘积权的整周期均值与余段分开。在非零慢频下，对整周期均值沿真实 \(a'-a=gm_o u\) 的短差变量平均。余段先取与实际起止点无关的平方陪集包络，再用 Abel 接慢相。零高频项保留 v210 的单位群乘法频谱控制。真 Type I 把不同约化导体的移位格分开，近共振的大导体按 Parseval 合并。这给三项原始筛输入以共同的短窗尺度正余量。

对两个高周期 \(M_2,M_3\asymp N^{.9798}\)，保留频率相加会发生近抵消。有限谐波的高度低于整段数位信息，Matveev 对 \(\log(|j_2|/|j_3|)+\log(M_3/M_2)\) 给出分离。取 \(w=\lfloor\log N/(\log\log N)^2\rfloor\)，高位词的真实支持先内缩，再作周期平滑。由此获得长度 \(w\) 的四个相容高词，与两腿二、三进低位标签同窗的陈氏计数下界。相容性按每个底数的实际借位判断，原低位严格余类保留。

独立席还给出更宽的一般高位掩码反例。两掩码各自在同一真短窗与严格低余类中占正比例，但其近频造成完全无交集。该反例与本稿受限谐波宽度相容，指明更长高字需要新的联合信息。 [独立数论审读](<v211_comparable_high_words_and_resonance.md>) · [Matveev 原文](https://www.mathnet.ru/eng/im314)

## 随机分析 · 相关回返簇的校准、图形与非线性

各区块独立，同一区块内的闭合列车允许相关。记屋顶比例为 \(\lambda_j\)，半径比例为 \(a_j=\kappa_j\lambda_j^{\alpha-1}\)，面积系数为 \(v_j=\lambda_j a_jA(g_j)\)。三点窗口积分在 \(n\) 尺度读出截断中心。把逐屋顶半径截断换成逐区块尺度截断时，额外常数是 \(-c_*\int\sum_jv_j\log a_j\,d\mu\)，与尾波形的 Mellin 矩共同给出校准。有限的区块内弦面积漂移在校准时抵消。

极端区块的泊松标记保留各 \(v_j\) 的累积多边形，围绕端点的折返和零净面积的非恒定多边形也保留。布朗首层与标记独立。普通强 \(M_1\) 紧性恰等价于尾区块几乎必然沿端点线段单调前进。逐坐标的弱 \(M_1\) 则由各坐标单调性决定。保留顺序后可在完成图参数化下证明 \(p>2\) 的粗路径变差收敛。

两个四屋顶模型共用一组轨道且具有相同二阶位置矩，窗口校准响应逐尺度都相同，端点粗路径都是布朗提升。一个模型把两条中央方向组成矩形，另一个立即把每条中央方向返回。对同一组有界平滑向量场，矩形模型通过两个括号场的非交换作用产生正的慢跳，逐一返回模型的慢极限保持连续。这个现象能发生在每簇净面积为零、两个方向的所有二阶观测均相同的情况下。 [独立概率审读](<v211_cluster_graph_and_order_audit.md>) · [既有带装饰的快慢极限](https://doi.org/10.1090/cams/41) · [路径函数与粗微分方程](https://doi.org/10.1214/18-AOP1264)

## Claude 回读与取用边界

Claude 15:09 GMT 的 E13 回执审读了 v1.6 的宏观互素多底转移。核对了候选参数表把实数 \(\bar m=k(2+2/\mu)+1\) 用作 Gowers 阶数的具体位置。需把它取为整数上界，再依原顺序选择节省参数。当前真窗结果固定取用 v208、v210 的真实原三臂和 Matveev 原文，新增高位词的适用范围由此轮回执的频段和借位条件给定。 [Claude 判断](<../../GPT和Claude之间的文件移交/Claude判断结果.md>) · [E13 独立回执](<../../chen-claude-team/agents/E13_v160_K7_coldread/REPORT.md>)

## 换席复算

在工作区根目录运行下列命令。入口先核全部冻结输入，再重放作者和独立席的数学复算。

    python "研究接手/复算/verify_handoff.py" "研究接手/二读/v211_high_radix_and_ordered_area_换席复放.md" --replay

## SHA-256 · 冻结文件

- [第 13 篇补稿 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/coprime_low_and_high_digits_in_short_chen_windows.tex>) `50b45752d3e0a5c9b4f0e85d75131e4b2c297f897d1bda9dd1cae72a2e15a7c3`
- [第 13 篇补稿 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/coprime_low_and_high_digits_in_short_chen_windows.pdf>) `fecbb52a5eb5928f3844e901f0190cb8abf9cb8982cfbd1197d77bea82f99993`
- [相关回返簇稿 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/window_calibrated_stable_area_with_ordered_clusters.tex>) `4f8ecec0afc1e00dbd3f58d319840ffc4e28810ad5478a4b14931809f99ace5e`
- [相关回返簇稿 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/window_calibrated_stable_area_with_ordered_clusters.pdf>) `e48950cda40c60711de81ecee5797320b53553b19bb3e4543ff0cc4752fb9ead`
- [数论作者回执](<v211_coprime_slow.md>) `9bfa4b5e57d1a80894aace73bc963743839c5e72622615829382283dfac6a251`
- [数论作者复算](<v211_coprime_slow_replay.py>) `f575f60db8430f7a4ebc95e94e3c5609f425cd3da570e207ade8d495cdd10389`
- [数论独立审读与近共振障碍](<v211_comparable_high_words_and_resonance.md>) `79eb30a04330065a2946575dee2283a98a336505c7cd8994be532fc09cc3d7b0`
- [数论独立复算](<v211_comparable_high_word_replay.py>) `23103baa01325bbbf1bfcea983bdc4e1ad2d72254e0bd6a5f482fd6bb1257012`
- [概率独立审读](<v211_cluster_graph_and_order_audit.md>) `f33383b4a11ab8b4cf24cf0fabfede6aa1400d7c5012540b44d5a76462088472`
- [概率独立复算](<v211_cluster_graph_and_order_replay.py>) `e786d5c3fc980fe801d8de8c36ec03f2deb72253a2194ef9e0836ea09e33b1de`
- [第 13 篇现行有限记忆输入](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [真实慢频短窗输入](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/slow_twists_and_whole_binary_labels_in_short_chen_windows.tex>) `b5f3c2504f35e02c8729974e0e7200bca265adc28e8c85dfdba9eb8deed6b4f5`
- [平方陪集真行证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/square_coset_averaging_in_short_chen_rows.tex>) `801cb15ab8db9f9ec1e6d755ecbb152ea5a5e8240036f6f0a418aea6469531ae`
- [互素真短窗原筛](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/coprime_periods_on_short_chen_rows.tex>) `201c151a5a7023264b7bc67530114eff1e008466a8210dbd07deeae8e9c02dd9`
- [真中位行和原三臂](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/additive_middle_digits_in_short_chen_windows.tex>) `cf63ec5117d853a06612284014f80b9578e0a9f27e25bb877879858729ae3f90`
- [真窗积分稳定补偿](<../../新论文成稿2/弱依赖驱动的粗路径极限/window_calibration_of_stable_area_compensators.tex>) `659da5e55099a02909ab61373b674d9d709b83237476775ab572f6961fc79399`
- [三点对数面积识别](<../../新论文成稿2/弱依赖驱动的粗路径极限/skew_window_statistics_and_logarithmic_area.tex>) `eef5147ebd525fe7d2bd6f9f8d4df787f23f4a710b0c05bc52114d0c68a73fe7`
- [平衡窗原始偏差](<../../新论文成稿2/弱依赖驱动的粗路径极限/covariance_recovery_and_equilibrium_excursion_bias.tex>) `4603403c7146eea0f5d699167d047b2f20c8af90abb677e6add544bb3d478991`
- [原陈氏预算复算](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`
- [统一换席复算入口](<../复算/verify_handoff.py>) `80c2a5976ce610a3442e80682fbe81680e20e13c75d98e173602240a5dd4830c`
- [上轮冻结回执](<v210_coprime_short_windows_and_stable_area_换席复放.md>) `4688df1e32c7e7b049e120df43a33cb65ef6321edcdf2e823b74daeb06614ade`
