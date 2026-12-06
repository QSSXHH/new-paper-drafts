# 有限群真反射、幂稀薄 Type I 与临界速度 · 换席复放

2026-12-06 GMT。数论两份证明为第 13 篇 4 页及 3 页研究记录。随机分析的 5 页证明归树上偏置游走候选，署名占位为 Anonymous。三份研究稿可分别编译。

## 第 13 篇 · 有限群构造与原筛

- 标量短字见证推进到有限群的不可约酉表示。用同一真借位侧把所有普通顶点的标签和末态固定。仅让最高顶点取一个群生成集的标签。在任意非平凡不可约表示中，这一平均严格收缩，且只改变单个张量因子。可用字宽的存在性由正则语言判定，输入不包含 Gowers 阶数。
- 显式三位自由字适用于任意两有限群。底数只通过两组生成元的个数增长，两生成群可统一用底 30。长间隔四词验证真正无界记忆，覆盖不可约表示的 kept 系数。现行 IV 的 \(G_{\rm aut}\)(b) 给出对任意指定群元的逐偶两向 \(p+P_2\) 下界 \(\gg N/\log^2 N\)。幂零群终端交换子层为平凡，显示此构造超出原稿的终端交换子检验。 [独立证明与精确见证](<v257_matrix_needle_audit.md>) · [单轨分解的一手来源](https://doi.org/10.19086/da.75201)
- 第 13 篇仍是 L2 候选。现行分析筛的总体核读和外部审读仍单独记录。Claude 的 v1.7.0 另有其有限记忆交换情形的 §4.30 草稿与双独立席。此处一般非交换的显式正面族可与之并列，适用量词分别保留。

## 第 13 篇 · 十一进薄类与相对分布

- \(X=11^K\)、\(6\mid K\)、\(\alpha=\log_{11}6\)。真目标 \(N=(X-1)/3\)。真实色类先固定首尾字和 \(p\equiv37\bmod66\)，质量仍为 \((1+O(\rho^K))6^{K-2}/54\)。独立的两块加法大筛合成一个真正逐模、逐区间的估计，在模数 \(X^{\alpha/2-\varepsilon}\) 下保任意对数节省。换 \(p=N-m\) 同样适用。
- 维数二下筛得到 \(\gg6^K/\log^2N\) 个平方自由 \(P_{11}+P_{11}\) 表示。原陈氏展开中 \(ad\) 不超过该水平的无权内变量子包可以支付。原有号素数臂和两个真实三素数倒换仍需相对支撑质量的加权频谱估计。
- 独立报告给出三条剩余的精确配对式。真薄掩码及其物理胞中心化在一个导体壳有归一 Fourier \(\ell^1\) 下界 \(X^{0.39319\ldots}\)。这限制只用逐频最坏值乘绝对总质量的做法，保留按频率匹配有号权的空间。 [薄类证明、冷读与壳证书](<v257_thin_chernoff_or_phase_audit.md>) · [维数二下筛原表](https://arxiv.org/pdf/1012.3809#page=2) · [带权缺位素数背景](https://doi.org/10.1112/jlms.12837)

## 随机分析 · 任意边长律的无偏点

- 对任何几乎必然有限的独立同分布边长 \(L\)，可固定 \(B\) 使 \(\Pr(L\le B)\) 足够高。对每个 \(1<\lambda<2^{1/B}\) 正速度存在。在任意固定 \(1<\lambda\le\lambda_*<2^{1/B}\) 上有
  \(v(\lambda)\asymp_{B,\lambda_*}1/\mathbb E[L\wedge(\log\lambda)^{-1}]\)。
  当 \(B=1\) 可覆盖全部 \(1<\lambda<2\)。
- 无偏速度为 \(1/(2\mathbb E L)\)。无限均值时在全部 \(0<\lambda<1\) 精确得到 \(v=(1-\lambda)/(1+\lambda)\)。右侧幂尾可产生任意 \(0<\beta<1\) 的 \(v\asymp(\lambda-1)^\beta\)，尾指数一给对数速度。无限均值时速度在 1 连续，右导数为 \(+\infty\)。比例常数的精确极限是下一项独立任务。
- 工具是一次真实离开好顶点的可逆占时恒等式；祖先到后代的深度折扣控制长管成本。好点迹链的 Cheeger 界和低好祖先数的体积估计把这项控制接到再生。左侧则用物理漂移和原顶点新访密度，不要求良好子树。 [独立冷读和已知先例](<v257_critical_pipe_speed_audit.md>) · [LPP 作者更正版](https://rdlyons.pages.iu.edu/pdf/opentree7.pdf#page=3) · [Aïdékon 的 GW 环境公式](https://arxiv.org/abs/1111.4313)

## 离线复算

在工作区根目录运行。

    python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v257_finite_group_windows_and_critical_speed_换席复放.md" --replay

矩阵复算覆盖底 30 的全部 27,000 个自由目标及 40 个完整进借位窗。薄类复算覆盖有理 Fourier 网格和固定角色、真实正反颜色、移动区间与 CRT 行。有限管复算以有理线性方程核对路径反转恒等式与物理时钟。渐近量词由证明承担。

## 文件指纹

- [uniform_reflected_windows_for_finite_group_labels.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/uniform_reflected_windows_for_finite_group_labels.tex>) `cd57ef203a4c6a6ec33a0e819dce64d3992d30825b8f9de515e83929d5c4b71e`
- [uniform_reflected_windows_for_finite_group_labels.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/uniform_reflected_windows_for_finite_group_labels.pdf>) `2c5fec0a3c3ae24562a6401eb2cbac3a2c3d3c5bcf5bf763ed708158b24f28bb`
- [type_I_distribution_on_power_thin_reflected_support.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/type_I_distribution_on_power_thin_reflected_support.tex>) `bb8b3c3a5b1a8cb489da9210fa0d3b3650dc653b7d6170e4c092a2d8299ebae0`
- [type_I_distribution_on_power_thin_reflected_support.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/type_I_distribution_on_power_thin_reflected_support.pdf>) `d046f8d9f177d2a35d62bffbb0d1fa3fce75a362b837ee49eb5e21e885bd2eed`
- [critical_speed_on_independently_stretched_trees.tex](<../../新论文成稿2/研究候选/树上偏置游走/critical_speed_on_independently_stretched_trees.tex>) `8bc6aa635b42a90c97a01a1683f6eab8beaca77af6ac532a0f3bfd436648cf8b`
- [critical_speed_on_independently_stretched_trees.pdf](<../../新论文成稿2/研究候选/树上偏置游走/critical_speed_on_independently_stretched_trees.pdf>) `badc7a01c27fa6867e28116acd0cf25c473af5742ec88f584d9c3f04edbaa606`
- [思路图_有限群标签的逐偶陈氏定理.tex](<../../GPT和Claude之间的文件移交/思路图/思路图_有限群标签的逐偶陈氏定理.tex>) `c89ddffbf47630c0d45411f978d8a8812fa0b9649f8e3396366348e9503db9f5`
- [思路研究图_独立边长树的临界速度律.tex](<../../新论文成稿2/_说明源文件/思路研究图_独立边长树的临界速度律.tex>) `014aaba5feb964ba5fb6fa1c003328879e81eda98356f114e9a3853f9376b5ab`
- [v257_matrix_needle_audit.md](<v257_matrix_needle_audit.md>) `739f54df22286797fff7d7afd13bba8a70a2674f389529499cef21d7735698a6`
- [v257_matrix_needle_replay.py](<v257_matrix_needle_replay.py>) `ffa8beaf9390539fcf9f9af4a117b02eaae76f0c9d0e618424f9d5b5c8d8b0eb`
- [v257_thin_chernoff_or_phase_audit.md](<v257_thin_chernoff_or_phase_audit.md>) `04fb599cf8d9cc9f3d01620149f8f603454738bb235d3e771be6c11a7c473321`
- [v257_thin_chernoff_or_phase_replay.py](<v257_thin_chernoff_or_phase_replay.py>) `653d0aca238f359e9c6a2a16b7ce79b3dffb61072c6cf0f0a161ed087eb10b9a`
- [v257_critical_pipe_speed_audit.md](<v257_critical_pipe_speed_audit.md>) `e11337df24262b546c2547ebbfad3f2384d7cce623d3fd25be12467760a26101`
- [v257_discounted_occupation_replay.py](<v257_discounted_occupation_replay.py>) `7c30f2fa45219fe111a83effce0a2dae23517f3240738976933cd34d87d0826d`
- [v255_mixed_target_support_replay.py](<v255_mixed_target_support_replay.py>) `85aad2e6d71db929b5246054a3a847353eab027548436dbd0f2947eb2158b9c2`
- [v255_mixed_target_support_audit.md](<v255_mixed_target_support_audit.md>) `bba6140b91aec3ceeeb8446284bf759c20fc8b76b9967a8711ceef63f3884ef7`
- [v256_affine_and_independent_stretch_换席复放.md](<v256_affine_and_independent_stretch_换席复放.md>) `75fc736bb928bfa8fe818c87ab5d8cd9e6bcb75ee0cdb98980b21a3ca52ab475`
- [goldbach_automatic_IV_v1.6.1.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [goldbach_automatic_IV_v1.6.1.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
