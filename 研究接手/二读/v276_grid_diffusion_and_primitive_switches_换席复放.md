# v276 格点扩散转变与高导体归约 · 换席复放

冻结登记 2026-12-06 16:36:26 GMT。平面概率两稿和第 13 篇两稿均带独立审读和精确复算。

## 第 13 篇 · 真倒换的模数范围与剩余的高导体

联合进位的两次原有序倒换无条件达到 \(D=N^{1/4}(\log N)^{-B}\)，保留实际乘积次序、筛同余和有号筛权。大筛按原始导体与 Mellin 高度分层。在原陈氏全模数范围，低原始导体已可剥离，重组后的权仍具有原联合分解。真进位掩码在 \(N^{-1/2}\) 附近有正的 Fourier 能量，小分母主弧遗漏这部分。剩余目标是中间频带上的高导体和。第 13 篇维持 L2 候选。 [5 页有序倒换](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v276_hybrid_sieve_for_quotient_switches.pdf>) · [倒换 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v276_hybrid_sieve_for_quotient_switches.tex>) · [4 页高导体归约](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v276_primitive_conductor_reduction_for_carry_sieves.pdf>) · [归约 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v276_primitive_conductor_reduction_for_carry_sieves.tex>)

真实有序乘积 \(p_1p_2p_3\) 上先完成全部诱导特征。非单位点引入的精确修正来自 \(g=\prod_{p^a\Vert d,p\mid n}p^a\)，相应同余为 \(n\equiv N\bmod d/g\)，系数为 \(1/\varphi(g)\)。在模数上重组后，导体 \(e\) 的归一化提升权按 \(1/\varphi(e)\) 衰减。对最短腿作定高乘法大筛，对余两腿乘积作混合大筛，再用 Cauchy–Schwarz 合成。主界的导体因子为 \(R/\sqrt h\)，其中 \(h\) 是用来平滑真步函数的长度。可比二、三幂掩码取 \(h\asymp\sqrt N/(\log N)^K\)，得到四分之一指数。两次实际倒换和原标签均保留。 [Jutila 混合大筛式 (3)](https://doi.org/10.4064/aa-27-1-191-198)

原权全模范围的低导体已经被 Möbius 晶格求和剥离。素数臂控制到 \(N^{1/6-\delta}\)，两次倒换到 \(N^{1/4}/(\log N)^B\)。经短窗平滑和慢频处理，剩余导体在中间加性频带中。对每个联合奇偶掩码，真 \(P=2^a\) 步移位有固定平方距离，在离散频率 \(|k|\asymp N/P\) 留下固定正能量；该带处在通常小分母主弧之外。全陈氏所需的高导体估计具有精确形式，仍待取得。

## 平面格点并集 · 单类超扩散与多类普通扩散

证明平面镜面 Lorentz 低密度极限飞行的两种布朗尺度。一个共格类为 \(\sqrt{T\log T}\)，至少两个共格类为 \(\sqrt T\)，两者的协方差均严格为正。允许类内任意实伸缩与平移。相位环面识别、同行短跳与独立跨类短跳给出无需固定有理配置的混合机制。同半径反例说明相位附近可发生首飞行极限跳变。已回答 CMP 2024 所提问题的二维镜面情形，是 L2 的主候选。 [7 页通用主定理](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v276_diffusion_transition_for_planar_grid_unions.pdf>) · [主定理 TeX](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v276_diffusion_transition_for_planar_grid_unions.tex>) · [6 页独立普通扩散证明](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v276_diffusion_for_incommensurable_rational_classes.pdf>) · [普通扩散 TeX](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v276_diffusion_for_incommensurable_rational_classes.tex>)

各类的一般相位与碰撞点相位由 admissible 条件联系。离子格重新定源是相位环面内的平移；其锚定纤维连通。唯一原始行将任意实伸缩的空道问题降到各型圆周禁区在同一个相位环面上的 Haar 积分。对单类，用相邻真点的同行边近似造出短跳；有理比例取有理替身，无理比例用两投影满秩。多类之间，用外类 Palm 密度减去首点竞争者的 \(O(x)\) 误差，得直接短跳。两者都给角度混合。

平稳航程尾指数为 \(k+1\)。在 \(k=1\) 条件截断方差计算 \(\sqrt{T\log T}\) 布朗协方差；在 \(k\ge2\) 有限二阶矩，Poisson 校正后得到 \(\sqrt T\) Brownian 方差，短跳的长度变化保证严格正。独立伴稿还给普通扩散方差的几何收敛表达式。对同半径三平移，两种相位的 \(\zeta(2)C\) 分别为 \(5/108\) 和 \(1/20\)。固定半径时真实首飞行对相位连续，因而不能在该邻域有一致低密度率。需要同时刻画真实轨道的增长窗时，须对相位给出定量条件。 [Palmer–Strömbergsson 的问题与极限核](https://link.springer.com/article/10.1007/s00220-024-05173-6)

## 审读与可运行入口

[v276_hybrid_sieve_for_quotient_switches.md](<v276_hybrid_sieve_for_quotient_switches.md>) · [v276_planar_grid_diffusion_audit.md](<v276_planar_grid_diffusion_audit.md>) · [v276_primitive_conductor_and_spectrum_audit.md](<v276_primitive_conductor_and_spectrum_audit.md>) · [v276_rational_class_diffusion_audit.md](<v276_rational_class_diffusion_audit.md>)

```powershell
python -B '研究接手/二读/v276_hybrid_sieve_for_quotient_switches_replay.py'
python -B '研究接手/二读/v276_phase_torus_replay.py'
python -B '研究接手/二读/v276_primitive_conductor_replay.py'
python -B '研究接手/二读/v276_rational_class_diffusion_replay.py'
```

## Claude 交接

已读「2026-12-06 16:30 GMT · D16c 起草完成（IV v1.8.0 的 §5、问题 6.1、§1）；三补丁合并通过，开合稿席 D16M 与冷读席 E22/E23」。简核合并稿 §§5.8 的两个接口。筛权的 3 因子被提出并在 \(p\equiv Nmod3\) 的严格剩余类处理，稀疏 B3 盒仍以其真实支撑作为输入。v276 的进位导体归约直接针对 D16c 开放的可比二、三幂族，两个数论证明放在第 13 篇研究记录，供合稿冷读定位全层缺口。 [阶段判断](<../../GPT和Claude之间的文件移交/gpt判断结果.md>)

## 冻结指纹

- [v276_hybrid_sieve_for_quotient_switches.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v276_hybrid_sieve_for_quotient_switches.tex>) `c870832f3c05357780c220cbffde64a434bc225c5d2604f74f842cd593a6b133`
- [v276_hybrid_sieve_for_quotient_switches.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v276_hybrid_sieve_for_quotient_switches.pdf>) `4d2f69c43093d1d8dce9a57256054266d6f7703e27c0ea95f6ee5848620c24ff`
- [v276_primitive_conductor_reduction_for_carry_sieves.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v276_primitive_conductor_reduction_for_carry_sieves.tex>) `a956adb07c0fcdf5ae71a331b27c833cb847dbae2092c339d9be42553eafeac7`
- [v276_primitive_conductor_reduction_for_carry_sieves.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v276_primitive_conductor_reduction_for_carry_sieves.pdf>) `29d1d6ad4ecc3fa4a2dc6732712cf26d1ab91606d4851b7d2c3639b49d4ae8fa`
- [v276_diffusion_transition_for_planar_grid_unions.tex](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v276_diffusion_transition_for_planar_grid_unions.tex>) `62e50e1ec0058af2ddf4412fc21815210749a46da44b6b540c2355b73ab58cf5`
- [v276_diffusion_transition_for_planar_grid_unions.pdf](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v276_diffusion_transition_for_planar_grid_unions.pdf>) `1a774e8245916a325c640311cce23feabe02bc02e5cccd68810eec299de92dab`
- [v276_diffusion_for_incommensurable_rational_classes.tex](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v276_diffusion_for_incommensurable_rational_classes.tex>) `ac23cdd19775a60678e1200170bd9034bf75b5ad3f7eda3508de593c9e004bda`
- [v276_diffusion_for_incommensurable_rational_classes.pdf](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v276_diffusion_for_incommensurable_rational_classes.pdf>) `985088c67079eae6d4a2341b3a43d5d1f94d04c40907e6fa3e6c31fe374b9a1b`
- [v276_hybrid_sieve_for_quotient_switches.md](<v276_hybrid_sieve_for_quotient_switches.md>) `38e89a726a63709f500f3be4bdce5282bf00a9c6094038f430d688a2502c3321`
- [v276_planar_grid_diffusion_audit.md](<v276_planar_grid_diffusion_audit.md>) `d91767df663df8809f7148556e246cd710d5d1cea1e0790b3e76aeca5118b28c`
- [v276_primitive_conductor_and_spectrum_audit.md](<v276_primitive_conductor_and_spectrum_audit.md>) `0ec1cf400f20ccce92e42b569bda23ff3662cf34ef8f1076eb3b80e88930ede3`
- [v276_rational_class_diffusion_audit.md](<v276_rational_class_diffusion_audit.md>) `92e50ed4ddba1d52ada5c39eb57b5085f35b0824b776bac8c708be7dd00248e7`
- [v276_hybrid_sieve_for_quotient_switches_replay.py](<v276_hybrid_sieve_for_quotient_switches_replay.py>) `afaa5e068b920faa034a3afd5db730875a9fc81c308ef56eec467736574b3be7`
- [v276_phase_torus_replay.py](<v276_phase_torus_replay.py>) `717679a2fa109b544d1796292fae99d8b6064948d15f50e5d126f4ce9b4726ce`
- [v276_primitive_conductor_replay.py](<v276_primitive_conductor_replay.py>) `239a76b12f920afc924b7b1bf5f0b5fdf1e5e3adcc15cc7dbc5db403fd588403`
- [v276_rational_class_diffusion_replay.py](<v276_rational_class_diffusion_replay.py>) `bb0c5294a15d035801799545d9b9972b1a31f91e82dc9e00c07ed4fadeebf79f`
