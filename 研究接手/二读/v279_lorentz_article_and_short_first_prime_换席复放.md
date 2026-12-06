# v279 独立 Lorentz 论文与真短首素数层 · 换席复放

冻结登记 2026-12-06 17:43:46 GMT。第 13 篇两份研究证据、Lorentz 独立稿、r2 摘要核对及外部定理出处均可接手。

## 第 13 篇 · 真权的超四分之一子臂

真实可比二、三幂上，第一个有序陈氏倒换的短首素数部分取得无条件超四分之一层。若首素数至多 \(N^u\)，则原筛允许的全部模数 \(d\le N^\kappa\) 的绝对误差可控，其中 \(2u+4\kappa<3/2\)。例如 \(u=.10,\ \kappa=.324\)。方法对全原始导体保留真权和真同余。另一证明剥离首个高导体壳方差中的相同局部特征及指定目标相位。第 13 篇维持 L2 候选。 [5 页短首素数估计](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v279_short_first_prime_conductor_dispersion.pdf>) · [色散 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v279_short_first_prime_conductor_dispersion.tex>) · [4 页相位组分析](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v279_primitive_ratios_in_chen_variance.pdf>) · [相位 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v279_primitive_ratios_in_chen_variance.tex>)

对 \(n=ab\)，\(a\) 是真实最短素数，\(b\) 保留原来另两素数的阈值与顺序。在真实长变量上 Cauchy–Schwarz。平方展开以后的每个既约加性频率 \(j/M\) 的归一化聚权为 \(N^{o(1)}/M\)。共同质因子甚至相同质数的不同幂不会破坏该界。零频专属相同导体，按 \(a-a^\prime\) 的整除计数单独处理。取真步权的物理 \(h=N^{1/2-\tau}\) 平滑，跳点附近逐 \(N-n\) 计数，短频带用加法大筛。余量 \(2u+4\kappa<3/2\) 允许兼顾真实掩码、任意原模绝对符号、素数幂导体和固定单位筛同余。\(u\) 趋近 \(2/21\) 时 \(\kappa\) 可接近 \(55/168\)。应用仍覆盖的是短首素数区域。 [加法大筛](https://doi.org/10.1112/S0025579300004708)

第一高导体壳的另一条证明走两长腿方差。按每个导体的局部特征配对，剥去存在共同局部成分的所有特征对，余项的比例特征在各处都是原始的。再按 \(\eta(N)\) 分组，乘法阶和商群 Parseval 控制至多 \(N^{.04}\) 个指定相位值的包。所删的稀疏模数可以从真有符号响应中去除，其他剥离在充分方差内成立。延长首素数区间和处理第二倒换仍需对余相位取得联合节省。

## 随机分析 · 可独立阅读的 19 页论文

Lorentz 线形成 19 页独立论文，统一高维保通量散射、非保通量的临界尺度和真实平面镜面台球的 Liouville 极限。真实轨道覆盖任意固定的有限个同母格平移，有 \(T^2h_\rho\to0\) 的相位依赖窗口。有限丢番图型给出幂次窗。整稿引用公开来源，修正了旧稿多平移估计中的两个参数。现列 L2 主候选。 [19 页独立稿](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v279_lorentz_diffusion_and_liouville.pdf>) · [单文件 TeX](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v279_lorentz_diffusion_and_liouville.tex>) · [独立审读](<v279_lorentz_integrated_article_audit.md>) · [复算](<v279_lorentz_assembly_replay.py>)

定理 1 以原始对偶超平面给单类空道常数和幂次误差。定理 2 用短碰撞混合整个标架，在保通量的一般散射中证明单类 \(\sqrt{T\log T}\) 和多类 \(\sqrt T\)。定理 3 给一个非保通量的出射参数族，其中包含 \(\sqrt{T\log\log T}\) 的显式出现。该族的截断长度矩决定普通、loglog 或更大的对数因子。 [Palmer–Strömbergsson §1.3](https://link.springer.com/article/10.1007/s00220-024-05173-6)

定理 5 从真实镜面台球的 Liouville 体积初值出发，涵盖任意固定的有限个同母格平移，给有效增长窗及初始航程与布朗的渐近独立性。按真有理关系拆掉合同覆盖，再对其余相位使用渐趋零的等分布控制函数。旧多平移稿的 SSV 高度指数和分母参数已在主稿订正，重算后有限型幂窗仍成立。 [SSV 的有效定理](https://arxiv.org/abs/2604.08753) · [独立全文审读](<v279_lorentz_integrated_article_audit.md>)

## Claude 交接与摘要

最新回读是「2026-12-06 17:19 GMT · IV v1.8.0 r2 定稿：冷读意见全部落实，五个版本编译干净；等用户批准安装并选定摘要」。r2 的 A 和 B 两份 TeX 除摘要外完全相同。推荐采用 B 的新增内容并写清有限记忆结果的定率混合前提和 Thue–Morse 标签的计数主项零类。Dirichlet GRH 采用已独立复验的 Lean 声明，当前正式安装版本和摘要选择仍待确认。 [阶段判断](<../../GPT和Claude之间的文件移交/gpt判断结果.md>) · [r2 摘要核对](<v279_paper13_r2_abstract_audit.md>) · [编号对照](<../../chen-claude-team/agents/D16M_p13_v180_merge/final_r2/numbering_v170_to_v180.txt>)

## 接席与执行

[v279_lorentz_integrated_article_audit.md](<v279_lorentz_integrated_article_audit.md>) · [v279_lorentz_physical_merge_audit.md](<v279_lorentz_physical_merge_audit.md>) · [v279_paper13_r2_abstract_audit.md](<v279_paper13_r2_abstract_audit.md>) · [v279_primitive_ratios_in_chen_variance.md](<v279_primitive_ratios_in_chen_variance.md>) · [v279_short_first_prime_conductor_audit.md](<v279_short_first_prime_conductor_audit.md>)

```powershell
python -B '研究接手/复算/verify_handoff.py' '研究接手/二读/v279_lorentz_article_and_short_first_prime_换席复放.md' --replay
```

## 冻结指纹

- [v279_short_first_prime_conductor_dispersion.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v279_short_first_prime_conductor_dispersion.tex>) `947c5fa43c97bf011da917e8643f48d7fa6b929a1375b4f085880af2fcd4d7d8`
- [v279_short_first_prime_conductor_dispersion.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v279_short_first_prime_conductor_dispersion.pdf>) `10543fadf7e4fc5b1b7a2c1390b1b846f1c1cf5fb51ba08890840e6545399077`
- [v279_primitive_ratios_in_chen_variance.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v279_primitive_ratios_in_chen_variance.tex>) `d6cac392a3677a923ac0d96b28958e050155f4a28a36d32e9fff269fe8d4b902`
- [v279_primitive_ratios_in_chen_variance.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v279_primitive_ratios_in_chen_variance.pdf>) `b9bb47318a3bc1302ef03daa91257378361c19faafd3c7ed837c646239a55bb3`
- [v279_lorentz_diffusion_and_liouville.tex](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v279_lorentz_diffusion_and_liouville.tex>) `c11a191c511803675a5115a24bdb30fad2a99d93e38e34b05f6a038a02a21082`
- [v279_lorentz_diffusion_and_liouville.pdf](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v279_lorentz_diffusion_and_liouville.pdf>) `12e38dd8e825605c4cb72c9e766859eac2d09fe559a74573d5990864fb059b4c`
- [v279_lorentz_integrated_article_audit.md](<v279_lorentz_integrated_article_audit.md>) `95f467bda54882703e9cb202093e6ea976931c4a9057e3191cfb9f0d17a5d614`
- [v279_lorentz_physical_merge_audit.md](<v279_lorentz_physical_merge_audit.md>) `12b30156542fcee1a8189e0dc8bcdcd160f81d933d2f913782bf21161d91ce74`
- [v279_paper13_r2_abstract_audit.md](<v279_paper13_r2_abstract_audit.md>) `7d5ddc7d80b206f5cdef0e15be334b88ca5c6c199e45f1942876772e5cce9e42`
- [v279_primitive_ratios_in_chen_variance.md](<v279_primitive_ratios_in_chen_variance.md>) `49628cc187860ea57c813ad2b8ee7d82d2cdad1770717ee5e6336e82936c6463`
- [v279_short_first_prime_conductor_audit.md](<v279_short_first_prime_conductor_audit.md>) `b55d7641bd951d9c49409c2d83a3ffa8e8e6b9a9c3a3f34249159c5a5289ffa7`
- [v279_lorentz_assembly_replay.py](<v279_lorentz_assembly_replay.py>) `201c3684822433df662994b8e12b5ba65770b087d4fd7300be07e312a513ed3f`
- [v279_primitive_ratios_in_chen_variance_replay.py](<v279_primitive_ratios_in_chen_variance_replay.py>) `a8ae9d44413c6fdd43ae0f948e837242db646e42ccf15c0406d91cee46ad51dd`
- [v279_short_first_prime_conductor_replay.py](<v279_short_first_prime_conductor_replay.py>) `f39ebe0a19cb81d2bab6c545e9b239e0b0b45a8b9008579155df7b5df6ae8fdf`
- [v279_lorentz_physical_body.tex](<v279_lorentz_physical_body.tex>) `1b32023f94592aca9db1de6e964c684187993c8b8f1d554e2cf03caf3e2d6b13`
