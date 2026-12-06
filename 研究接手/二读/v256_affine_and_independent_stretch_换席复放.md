# 仿射真窗、游程陈氏计数及独立边长速度反向 · 换席复放

2026-12-06 GMT。数论用现行第 13 篇 v1.6.1 的真窗与筛接口，证明置于其研究记录。概率证明置于《新论文成稿2》的树上偏置游走候选，署名占位为 Anonymous。两份证明分别为 6 页、4 页。

## 第 13 篇 · 从判定到陈氏筛

- 在 \((m,q)=1\) 下，同乘 \(m\) 并分别加两个定值，真反射 kept 界转给原读法中目标 \(mN+a_1+a_2\) 的窗口。按切口处理真上下进位，有限区间截断的 Gowers 代价与窗长无关。转移适用于有限非交换标签群，每个固定阶数均成立。
- 合格底 7 的比较器和数位和经 \(n\mapsto2n\) 组成新配对。七种常值目标都满足全部阶的幂衰减，交替 \((15)^{K/2}\) 的真实 kept \(U^2\) 仍有正下界。这对“只核常值目标就能判定全部目标”的检验给出一例。偶次合底成立变化界，奇次仍被反例阻挡。若 \(2N\) 的数字 3 的游程有一致上界，或 \(N\) 是偶数常值目标，两向各 25 对颜色均按第 13 篇真筛有 \(\gg N/\log^2 N\) 个表示。
- 对标量有限相位，短字判据只核对进出态及单顶点的相位差。固定三读和四读足以验证所有 Gowers 阶，存在可用字宽的问题可由正则语言判定。最大数字游程统计 \(R_{q,p}(n)=\sum_L\lceil L/p\rceil\) 具有无界数位记忆；任意固定底与两个游程参数、输出模数下，任两类在每个充分大偶数的两种陈氏方向都有 \(\gg N/\log^2N\) 个表示。下界引用 IV 的 \(G_{\rm aut}\)(b) 与整数拆分主项，窗口证明覆盖所有真借位偏移。 [构造和独立审读](<v256_practical_reflected_certificate.md>) · [BKM §§5.2–5.3](https://arxiv.org/html/2002.09509)
- 上轮底 11 例经独立证明，所有偶次合底满足 (CW)，全部奇次不满足；偶次仍不满足 (MW)。薄类的非单位和平方异常可按本类质量支付，带真掩码的素数与三臂倒换估计仍待闭合。该报告也独立冷读底 7 仿射转移及 \(H_N\) 检验。 [独立边界审读](<v256_grouping_and_resonance.md>)
- 第 13 篇仍为 L2 候选。这个阶段的工具性增量是把具体高阶 Gowers 输入约成固定数目的带进位读数，并把可核对的无限家族接入筛。一般高维表示的一套统一全阶判据仍待研究。Claude 的 v1.7.0 合并按既有审批安排推进，固定输入 v253、v254 继续按各自指纹验收。

## 随机分析 · 独立拉伸与速度

- 所有边独立同分布地替换为管长 \(L\)。无偏时环境以试探为计时可逆，长时间的真实树距速度为 \(1/(2\mathbb E L)\)，无穷均值对应零。对固定 \(J\Subset(1,2)\)，有足够多的短边时，对 \(J\) 上每个偏置得到统一正速度下界，无需长边矩。
- 证明以无限二叉短边子树为进度坐标。坏分量大小有指数尾。向后成功穿越的管长由该边先前向前成功穿越支付，\(\sup_l l^j r_l(\lambda)<\infty\) 控制前向成本。新鲜子树的再生时刻给确定速度。审读同时提供两点分布的精确有理下界。 [概率证明与复算说明](<v256_random_clock_transfer.md>)
- 已知的同族环境见 Lyons–Peres Exercise 5.55，那里研究分支数。LPP Examples 2.1–2.2 是确定的长管反例。无叶的独立单型后代模型已有速度单调的公开证明。当前稿研究不同边长度独立、管段内部度数相关的模型。下一关是 \(\lambda\downarrow1\) 时速度对 \(L\) 尾部的渐近。 [Lyons–Peres](https://rdlyons.pages.iu.edu/prbtree/book_pb.pdf) · [LPP §§2](https://rdlyons.pages.iu.edu/pdf/opentree7.pdf#page=3) · [Kortchemski](https://hexagonmath.org/2611.00820v1)

## 离线复算

在工作区根目录运行。

    python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v256_affine_and_independent_stretch_换席复放.md" --replay

比较器、成对进位、终态掩码、真算术目标窗、两种局部见证和长管速度数值证书均可离线重放。每个全阶估计、渐近下界和再生论证由相应证明承担。

## 文件指纹

- [affine_transfer_for_reflected_automatic_windows.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/affine_transfer_for_reflected_automatic_windows.tex>) `533716d4dbfac2daa758a107058035b300f8c69863b0cd59be6aa62f565e2419`
- [affine_transfer_for_reflected_automatic_windows.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/affine_transfer_for_reflected_automatic_windows.pdf>) `cd9a65975ba5cb8323ed79e014accf3ad7623330d7c738e63aec8e14a10e3a14`
- [思路图_仿射反射与长游程.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_仿射反射与长游程.tex>) `1c60d222bb8e1470c5d69dde36b327ba742a66e5ab78d03dc34c17ce73288b7a`
- [independently_stretched_tree_speed.tex](<../../新论文成稿2/研究候选/树上偏置游走/independently_stretched_tree_speed.tex>) `1dea0242c818c3ce64949e56e70b139278bef6f80c0cbdb1564d040ff9b2617e`
- [independently_stretched_tree_speed.pdf](<../../新论文成稿2/研究候选/树上偏置游走/independently_stretched_tree_speed.pdf>) `5dd681c24496af4bd1df51287f825488c306b9f7ecf62cec477ab3727a99ccf9`
- [思路研究图_独立边长树的速度反向.tex](<../../新论文成稿2/_说明源文件/思路研究图_独立边长树的速度反向.tex>) `c75255719183e2ace9464f83d2ef420d23b65c0e39b713bf9a2bd3d4d864fa23`
- [v256_practical_reflected_certificate.md](<v256_practical_reflected_certificate.md>) `9fdc2d5747802faaafd8401a138ebd171b0a0aa5c1090cbf137c0f995730b0f5`
- [v256_grouping_and_resonance.md](<v256_grouping_and_resonance.md>) `3c423cb9ab4bc562eb285b5867678111196b959d89198f8910efe919c9d504e3`
- [v256_random_clock_transfer.md](<v256_random_clock_transfer.md>) `43b95d2aac31d5034d7fbf9630839f596819c98e9a271e3b46c7a2d635d45e8b`
- [v256_affine_window_transfer_replay.py](<v256_affine_window_transfer_replay.py>) `755c9acfdebff5034609a4a9769a677da7736f3a339552e9e21a7ec3450a32ed`
- [v255_reflected_windows_and_trial_clocks_换席复放.md](<v255_reflected_windows_and_trial_clocks_换席复放.md>) `bb8e4e79cf7a064664b6c56b7d5c0224fefdf196c1795c5c7be1e9ed3f04b033`
- [v256_practical_reflected_certificate_replay.py](<v256_practical_reflected_certificate_replay.py>) `b21f4f6ef0f69b718e64e7741325ba23a3d54bdd22b16a61b3682304a9bcf2ec`
- [v256_grouping_and_resonance_replay.py](<v256_grouping_and_resonance_replay.py>) `db4e7828d81d3df59bbb82c6ade704ca227c1ff50101b367265c06e1c7d21db6`
- [v256_random_clock_transfer_replay.py](<v256_random_clock_transfer_replay.py>) `da5ce867ff0ba55867236ed15916c6b79db57cf2c7a5eddda5044618a337a950`
- [goldbach_automatic_IV_v1.6.1.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [goldbach_automatic_IV_v1.6.1.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
