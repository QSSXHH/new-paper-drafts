# v235 换席复放 · 速度上界判向与陈氏远差本原化

2026-12-05 GMT。概率线把同速续生恢复的主幂次推到整个 \(1<s<\alpha<2\)，并证明它决定一个实际非交换方程的终值查询复杂度。第 13 篇把物理远差和采样根坐标的本原投影合并至同一有符号量。两条线均保留为 L2 研究候选。

## 随机分析 · 强背景下的幅度和面积符号

取 \(p=\alpha/2\)、\(L=n^{1/\alpha}\)。原有小背景面积读出依赖 \(s>1/p\)，本轮处理 \(s\le 1/p\)。续生运动用有界误差位置测量，脉冲形状为同号旋转与缓变宽度。粗端点、十二割窗和位移残差判据选出候选区，后续只在其内使用确定性细网格。对一个被隔离的真实脉冲，纵向位置平方和为 \(F\)，纵向差商平方和为 \(G\)。亮度阈值删去的能量由小包络区和靠近正弦零点的弧段控制。两项分别近似 \(\tfrac12\int a(t)^2dt\) 和 \(\tfrac12\omega^2\int a(t)^2dt\)，频率由 \(\sqrt{G/F}\) 恢复。单个脉冲的任意时间前缀也被同一能量方法复原。极值使用最正与最负位置读数。幅度以连续权重切除小脉冲，所逼近的真实截断只依赖幅度和几何，保留小脉冲签名的中心化。

判向时在两个相反的亮窗中找背景的长同号腿。由 Palm 界控制每条长腿外侧的摆动，再利用 \(E_1'\) 的小规模 Lipschitz 量渡过粗搜索层。从任意获准的亮窗取到 \(|\Delta X_1|>2h+\log(n+2)\) 就能确定脉冲横向增量的符号，因为两个时钟的总速度幅值不超过 2。亮相位内 \(E_1'=-\sigma\omega E_2\) 加一个更小的包络导数。纯同号腿保证出现越界，其他亮窗的越界也给出同一个正确符号。搜索足够稀疏，成本低于 \(n/L^s\)。严格交替时用两个连续腿组成配对，条件于无序长度后独立交换，可继续使用长尾反集中及截断占用估计。预算 \(M_n/[(n/L^s)(\log(n+2))^{24}]\to\infty\) 在整个指数区间充分。

## 一般连续下界 · 隐藏的指数尾

原连续再生证明用可逆占用控制共同尾段的首次回访。现可对任意 \(H\)（允许原子）用半线 Paley–Wiener 反卷积。若非尾阶段的生存函数为 \(T\)，积分尾为 \(B(t)=\int_t^\infty T\)，则 \(p-\pi=\pi\lambda B*(\delta_0+q)\)，其中 \(q\in L^1\)。指数尾令半平面分母无零，因此得到绝对 Laplace 占用余量并保住共同周期的 \(O(t^{-s})\) 尾。严格交替速度的带符号更新核同样可逆于卷积代数。零长阶段触发的真实自环仍按指数报时记为一次共同进入。 [Gripenberg–Londen–Staffans，半线定理的符号与卷积约定见第二章](https://doi.org/10.1017/CBO9780511662805.003)

对普通 Pareto 或 Lomax 给严格分解 \(R=H+\operatorname{Exp}(\lambda)\)。更广的连续返长只需尾部密度下界与对应尾上界，可以抽取一个正权重的隐藏指数尾分量，同时保持普通返长的边缘律与每胞速度。即便 \(H\) 没有连续密度，双指数变量仍给共同周期抽取光滑的二维端点子密度。用混合端点条件桥与未开的公平标记给出 \(M_n L^s/n\to\infty\) 的必要条件。兼容旋转脉冲以 \(H\) 为参数或严格在该段内闭合。清空块扩展还可允许脉冲用完整 \(R\) 决定，只要它在指数尾前结束。基础版本只公开被开块的停止轨迹，清空块命题另给端点的指数剩余时间。

## 实际应用 · 非交换方程的终值查询阈值

用两种真实尺度组成物理驱动 \(Z_n=H_ne_1+Q_n\)，其中 \(H_n=(B+S)/n^{1/s}\)、\(Q_n=E/\sqrt n\)，时间均以 \(nt\) 重标。混合楔的可加项由 \(\int|Q_2||dH|\) 控制。同胞端点用总速度上界，跨胞的每个主胞至多贡献两个非零端点，配合变差 Hölder。自楔的锚点误差按同样的胞分割逐项支付。因此物理路径的标准升阶与稳定线加实际内禀中心 \(C_n\) 在同记录上接近。Itô–Lyons 连续性把上界传到 \(C_b^4\) 向量场。 [Lyons–Qian](https://academic.oup.com/book/345) · [Friz–Oberhauser 的中心括号项](https://arxiv.org/abs/0808.0337)

标量选择 \(V_1(y)=1\)、\(V_2(y)=\arctan y\)。纯中心比较方程中脉冲沿括号 \(g(y)=(1+y^2)^{-1}\) 保持有符号效应。未开的长脉冲在两种公平符号下产生固定大小的解差。阻断后续收缩的量使用共同驱动的逆流在有界粗路径范数球上的 Lipschitz 界。该有界事件同时要求两种符号的驱动有界，始终保留公平性。真实 ODE 与比较方程的无条件终值误差趋零，即可转移下界。相对已有布朗驱动的最优自适应近似，当前模型的观测是独立重尾时钟叠加后的原位置，恢复的是这个隐匿旋转实现驱动的实际常微分方程。 [Müller–Gronbach 的自适应 SDE 复杂度基准](https://doi.org/10.1214/aoap/1026915620)

**下一项验收。** 把全指数上界、隐藏端点下界和非交换应用组装为一篇 50 页以内的完整稿，再审查依赖返程与非旋转闭曲线的可迁移边界。对数区间和一般闭曲线的符号识别仍开放。

## 第 13 篇 · 真远差与本原投影

使用 v234 的原物理素数行，归一目标 \(E_*=U^2V^3/D\)。把筛行从单位卷积 \(F\) 换成真整除行 \(I_{r,b}\)。其所有 proper \(d\mid r\) 的中心化分量经短素数同余类 Parseval 与非对称 Fourier Gram 后，在向量范数中省 \(E_*^{1/2}X^{-.00783+o(1)}\)。全 \(k\) 原位 Gram \(\sum_{r,k}|G_r(k/r)|^2\ll D^4VX^{o(1)}\) 同时控制根坐标抽样投影。原素数指标在非本原频带上的余量点态 \(O(P^{-1})\)，因而三单位条件用于未截的 Fourier 行能量只付相对 \(X^{-.01566+o(1)}\)。

在整除行上，物理差 \(r\mid y-x\)。根坐标的投影核有有界周期一范数，因此对任意总长 \(K\) 的 \(j\) 段对称差集合付相对 \(O((K/U+jD/U)X^{o(1)})\)。取 \(K=UX^{-.01}\) 保留远差并合用本原投影，误差 \(O(E_*X^{-.00783+o(1)})\)。投影保留原短素数列表和 \(r\mid y-x\)，每个素数的根权重可以移到别的根坐标。远差与右腿筛选都进入以 \(s\) 为坐标的待投影函数。真实右侧两模共享素因子及耦合碰撞也用原短窗的每模一类计数删除。余下二次型仍需带符号消去。Maynard 的几乎均匀分布只控制有指定依赖的单剩余类，这里保留两条相关右腿。 [Maynard 定理 1.2](https://arxiv.org/abs/2006.08250)

## 换席入口

- 上界按真实高亮区、截幅的二阶能量、方向证明、配对型反集中和全格开销逐项对读。只用相对较小的细采幂，固定慢宽度不参与选档。
- 下界按普通续生边缘律、半线逆核、精确自环记账、端点光滑子律和公平符号逐步复核。共同块加清空段的版本需逐项检查跨段观测公开范围。
- ODE 核对任意分割的半楔恒等式和跨胞端点次数，再独立核对公平选标记、非线性终值分离与正反流稳定性。
- 数论按原位 coprime Gram 的不对称行列计数、proper \(d\) 的能量平方、原 \(C_r\) 的本原投影及宽对称带的一范数逐项核验。物理整除的 \(r\mid y-x\) 与单个根权重离根要同时保留在陈述中。

## 文件指纹与复放

- [强背景与严格交替上界 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/rotating_area_in_a_stronger_renewal_background.tex>) `22deb80667957c85d5e80932fa17ce84946e39a0a0e7b3558cf1d3c3b67bdbcb`
- [强背景与严格交替上界 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/rotating_area_in_a_stronger_renewal_background.pdf>) `89ad5b838d9140bd55888ff3ed3c12c47e8b556424e9c0038f220ee9bc56b932`
- [一般隐藏尾下界 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/renewal_area_bounds_with_hidden_exponential_tails.tex>) `e39160290a6b26009d7d00bd3fdd81e8ab37b957edc6e7f6f327e09ba62af14d`
- [一般隐藏尾下界 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/renewal_area_bounds_with_hidden_exponential_tails.pdf>) `9fba9889f8e1b3aae61623252adc3403fbd064b904c5ca94bf5ca3dc08091ec9`
- [实际非交换方程 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/position_query_complexity_for_renewal_driven_odes.tex>) `852e8bbc6cb5ef7d5d96bb828b3e0182a6fa17deff3c80152d794628f7c2a3f0`
- [实际非交换方程 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/position_query_complexity_for_renewal_driven_odes.pdf>) `4bbf754c87caf6fcca4cf303f6166029251ef0696b6784215fac311bb85ea7fb`
- [原 Chen 远差本原化 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/primitive_differences_and_far_chen_rows.tex>) `a1c9d2e12221bf4a288aa138f0a5dc107cd7f2864dcc82c375704e88b0a1a3e2`
- [原 Chen 远差本原化 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/primitive_differences_and_far_chen_rows.pdf>) `e6e79ab7e0819ab953123bdd15c0c120c31e152dba38a7205913d1f0cad1116f`
- [强背景与判向独立二读](<v235_nested_overshoot_sign_audit.md>) `bef7c355a9fc100cbc00d70b3643ae1dbdd1005f78799cc04128ca14b90d956a`
- [能量、亮窗与交替换序复算](<v235_overshoot_and_vertical_energy_replay.py>) `506191ef02d2a4a2e41c38650223983c9133aea824b82d58f04fd6b9d87caa0e`
- [一般连续下界独立二读](<v235_hidden_terminal_renewal_audit.md>) `fb058c7ddc380a401de063a5059aec6bedff54b6a3f50f9f3dbfa8d753b00ab0`
- [隐藏尾与精确自环复算](<v235_hidden_terminal_renewal_replay.py>) `3895fb41a6f2d6bceb2e7bc73c33416bde58f7991013486e2f360153b1700ca2`
- [物理升阶与终值独立二读](<v235_renewal_ode_lift_audit.md>) `7cc9c6c01a56429f7d9cf95c886568ed17ae2242c33e726119ad0bc0cf3f3571`
- [物理半楔与分割端点复算](<v235_renewal_ode_lift_replay.py>) `1d26a3f1a470d35b00d89f9a73e6179d9db3f2cab4f099c73f00ba8c1d541ac0`
- [原远差 Gram 和周期投影独立二读](<v235_primitive_far_rows.md>) `3a0617afb2d38289e1aa388d288112b3c0ffbeb276da56597f22439f49ef8030`
- [筛行原根和实际远差复算](<v235_primitive_far_rows_replay.py>) `d6eaf584d24eeab672214559464ff522883174c2b3acc6b179a1e89704f3adab`
- [上一轮查询幂次与陈氏平方和](<v234_renewal_query_exponent_and_prime_row_energy_换席复放.md>) `0c98b623789425bd0df7fb6afb7ca0e94dda8540025dda09c09ca720e72fdceb`
- [前轮换席回执](<v233_mixed_speed_and_two_unit_channels_换席复放.md>) `8e2e54e9ce9376cec376ea3c7861497cf66c6b62b08048f8b9b3aa38319aaeb6`
- [同速续生的上一轮上界 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/equal_speed_renewal_area_sampling.tex>) `a8c431b77be62d5c8f86597b67719c3c211d3f2ecaa3b492827f856f11a9f09e`
- [同速续生的上一轮上界 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/equal_speed_renewal_area_sampling.pdf>) `f943bc11ce177ec3b5c91bf77121c38554ed64c4dbc07f7fba6e64bfdff18fea`
- [整数共返平滑 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/common_cycle_smoothing_for_adaptive_area.tex>) `6ec1b385b3b7e2a545ecee61830b88b583b5384cc583500b6c91bc99b9dfa584`
- [整数共返平滑 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/common_cycle_smoothing_for_adaptive_area.pdf>) `7100620ee70c0372fc7dd401bdbdc57113d385327a71b141794634209a249609`
- [严格交替隐匿的下界 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/alternating_renewal_bridges_for_position_queries.tex>) `36781650c6471a146c650b8e71696670d6d245a35801fb862e5916cf26b0ca85`
- [严格交替隐匿的下界 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/alternating_renewal_bridges_for_position_queries.pdf>) `594ffe8920827f0bb0616f8ca9a1dd7e94e2eb02dacea3ab2404f6d777d10456`
- [连续共同原子 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/adaptive_area_lower_bound_continuous_renewals.tex>) `f12efbc39b7861ea7df785f2d36a9a6ef890304fd441f4b4eda34b18eb71f0d7`
- [连续共同原子 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/adaptive_area_lower_bound_continuous_renewals.pdf>) `44edc18b6b03fbb9b959c1fbb28aaacf61d67152eca3be890cba49eac1197d06`
- [陈氏原物理素数行 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/physical_prime_row_energy_in_chen_dispersion.tex>) `80b15b16e59c1f6de8e7a61bd4f7d2973728afa9823baa80bcf8674328572985`
- [陈氏原物理素数行 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/physical_prime_row_energy_in_chen_dispersion.pdf>) `f7cc1cdc02107750b025dd82e45a07caddfea1565c11b9817a69cd8af35cb7b4`
- [陈氏傅里叶矩 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/dispersion_second_moment_for_the_unit_chen_band.tex>) `e73692646af9e57dd1717825bd80c5a8a365ff10cb49b9abb37d671f19fb4d4e`
- [陈氏傅里叶矩 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/dispersion_second_moment_for_the_unit_chen_band.pdf>) `e457ef8f5996b008877bf62267a94e02738d1f0f4110cbeb0adb97d3da3f7bc6`
- [同速 Poisson 宽度阈值 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/adaptive_area_sampling_with_heavier_tailed_background.tex>) `be5d89158b19dd50f72972f230c283b72d66478370e1fc0aebec2eac9735f9dd`
- [原双单位 Fourier 核 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/unit_channels_in_full_chen_dispersion.tex>) `55edc34d71b02d17431439f80326acc5f751cacfd97e6b5c189f88eb69ce055e`
- [第 13 篇 v1.6.1 完整 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.tex>) `9b7caba621e18b89e1ed9ef0249fe72ac323ef313cda088a9e1fd46200dc5729`
- [第 13 篇 v1.6.1 完整 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.6.1.pdf>) `686277a3e978a8c06b8afd16c038ec951c3f20c762e20ce444c84fdbc8a24b37`
- [通用复核工具](<../复算/verify_handoff.py>) `80c2a5976ce610a3442e80682fbe81680e20e13c75d98e173602240a5dd4830c`
- [依赖复算 v234_equal_speed_fluctuation](<v234_equal_speed_fluctuation_replay.py>) `8cb0a100d87bf0c247e028cba1e20bed23c82e4995d1d5274f5c6e88482cdd9d`
- [依赖复算 v234_alternating_common_cycle](<v234_alternating_common_cycle_replay.py>) `5be3a7c2dd0f596b556eac56d83bac5d193b4260ddebc696ee89e89f47cec652`
- [依赖复算 v234_physical_prime_row](<v234_physical_prime_row_replay.py>) `f2404e7149e097bce317c429618921ee940c6deccfb0a4911f266af6374170f1`
- [依赖复算 v234_dispersion_second_moment](<v234_dispersion_second_moment_replay.py>) `2266301e6f53693c9a777d24d26b2002c7022389f42876c44f58f552d74d3124`
- [依赖复算 v234_continuous_common_atom](<v234_continuous_common_atom_replay.py>) `20782c2b8ae3e0409f07a7e3040aaff903e2aad02431b9c61219b183b19f1e2d`
- [依赖复算 v233_poisson_hidden_area](<v233_poisson_hidden_area_replay.py>) `20ba98d2a25cf52ad8eb0080858fa383b61deb8833d69e25b608999d1cd1b657`
- [依赖复算 v233_unit_channels](<v233_unit_channels_replay.py>) `27cfd674f541b12d0fc873894cee23f6a90911967a84d70bc000464a6981da55`
- [依赖复算 v232_cross_ratio_rank](<v232_cross_ratio_rank_replay.py>) `417c8d78b0bc905ebbc3ae2fbf806c08229dd9cf80526dc11b7244f67907b2da`
- [依赖复算 v231_factored_energy](<v231_factored_energy_replay.py>) `dd13dbd60d56615179a7a93bca12f77986c0a7a9bed86db89243962f4bb092de`
- [依赖复算 v204_additive_middle_digits](<v204_additive_middle_digits_replay.py>) `97833fa14b7586b838787afa1b5da08bc39fe7c9cc122fee34607baeb2f88512`
- [依赖复算 v200_short_chen_bracket](<v200_short_chen_bracket_certificate.py>) `8362d964a7b034bbda1cfcb174fa944af40c62bdfe0aefa225871ce2cb576d3c`

从工作区根目录运行 `python -X utf8 -B "研究接手/复算/verify_handoff.py" "研究接手/二读/v235_velocity_bound_and_primitive_far_rows_换席复放.md" --replay`。
