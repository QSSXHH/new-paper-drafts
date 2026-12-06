# v280 不共格真实双格与两次完整倒换 · 换席复放

冻结登记 2026-12-06 18:10:43 GMT。随机稿和第 13 篇的证明、障碍、源文件及复算可分别接手。

## 随机分析 · 双格空间平衡

Lorentz 合稿扩至 29 页。真实平面台球从同母格平移推广到两个不共格格形的空间平衡，覆盖共享一个对偶方向的构型。相位傅里叶平均、线性等分布与碰撞通量合起来，在 \(T^2h_\rho\to0\) 的时间窗给出普通布朗扩散。代数相对格形给出幂次窗。维持 L2 主候选。 [29 页独立稿](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v280_lorentz_diffusion_two_lattices.pdf>) · [单文件 TeX](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v280_lorentz_diffusion_two_lattices.tex>) · [独立审读](<v280_lorentz_two_grid_transfer_audit.md>) · [复算](<v280_lorentz_two_shape_replay.py>)

给两个格的归一化形状各取一个线性格框。把非根格相位傅里叶展开，非零系数只在随频率收窄的角区累积，角平均后用 Parseval。两个格共享一个对偶方向时，把频率按该方向生成的子群归类。只需线性基底上的等分布，短弧重参数在 LMW 的周期轨道备选项中损失可控。整稿给一般固定形状的显式增长窗及代数形状幂次窗。 [LMW 原文](https://doi.org/10.4007/annals.2026.204.2.4)

真实碰撞在露出的圆弧上反射。空间 Campbell 采样与通量保持给出平稳出射截面及精确悬挂均值。沿真历史用反射逆弧保留整个终端角胞，隔离每步访问的中心；允许未访问的盘互相重叠。对坏相位的控制在平稳真实截面逐步使用。极限从空间 Liouville 初值出发，包含初始年龄和剩余航程与布朗路径的渐近独立性。逐固定空间初值和固定半径长时定理仍开放。 [Palmer–Strömbergsson](https://link.springer.com/article/10.1007/s00220-024-05173-6)

## 第 13 篇 · 两倒换与绝对值障碍

对可比二、三幂真目标，两次完整有序陈氏倒换同时达到 \(d\le N^{.324}\)。保留各一段长约 \(.002\log_q N\) 的低商原字，允许叠加真高位步权，当幂次取 \(.320\) 时还可把高字切口移到 \(N^{.975}\)。误差相对所指定字块稀释后的主尺度仍有任意对数节省。另证原宽频带逐项取绝对值的上界可在真进位胞、真导体及真首素数上达到同一幂次。完整进位权仍需利用有符号抵消。第 13 篇继续作为 L2 候选。 [5 页两倒换估计](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v280_shifted_dispersion_for_quotient_words.pdf>) · [估计 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v280_shifted_dispersion_for_quotient_words.tex>) · [4 页障碍证明](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v280_sharpness_of_absolute_carry_dispersion.pdf>) · [障碍 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v280_sharpness_of_absolute_carry_dispersion.tex>)

单慢频率把平方后的傅里叶带移到行对的相位平移附近，宽度由高位振幅决定。按既约分母聚系数，用窄带内分数计数和移位频率子集的大筛。任意联合低商字函数用循环 Parseval 控制 Fourier 质量，指定单字时再用同尺度 S-进频隙处理低导体的非零谐波。两个升序条件通过紧支撑的对数比值门分离。 [Schlickewei 原文](https://matwbn.icm.edu.pl/ksiazki/aa/aa31/aa3148.pdf)

六组筛素数构造真导体 CRT 幅度，选真实进位胞的随机符号或子掩码。在实际素数行的长变量扩张之后，逐频率绝对值可达到此前界的同一幂次。该结果限定于取绝对值方法及其所允许的真实胞子权。完整指定进位指示的真误差和经典 \(1+1\) 未获该结论。

## Claude 回读

最新记录为「2026-12-06 17:19 GMT · IV v1.8.0 r2 定稿：冷读意见全部落实，五个版本编译干净；等用户批准安装并选定摘要」。原第 13 篇主稿仍为 v1.7，r2 安装与其摘要选择等用户决定。 [阶段判断](<../../GPT和Claude之间的文件移交/gpt判断结果.md>) · [Claude 判断](<../../GPT和Claude之间的文件移交/claude判断结果.md>)

## 核对与复算

[v280_absolute_carry_dispersion_audit.md](<v280_absolute_carry_dispersion_audit.md>) · [v280_lorentz_hull_audit.md](<v280_lorentz_hull_audit.md>) · [v280_lorentz_two_grid_transfer_audit.md](<v280_lorentz_two_grid_transfer_audit.md>) · [v280_next_interfaces.md](<v280_next_interfaces.md>) · [v280_shifted_dispersion_for_quotient_words.md](<v280_shifted_dispersion_for_quotient_words.md>)

```powershell
python -B -X utf8 '研究接手/复算/verify_handoff.py' '研究接手/二读/v280_two_lattice_diffusion_and_switches_换席复放.md' --replay
```

## 冻结指纹

- [v280_shifted_dispersion_for_quotient_words.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v280_shifted_dispersion_for_quotient_words.tex>) `e131188cd3217688604fd0a8ecbba022e10aa995a40946f6bfa0429e32f6d649`
- [v280_shifted_dispersion_for_quotient_words.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v280_shifted_dispersion_for_quotient_words.pdf>) `82310dfecac31c75c713f200a0b75f2208c1b7189670af5a046476fa33774cdf`
- [v280_sharpness_of_absolute_carry_dispersion.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v280_sharpness_of_absolute_carry_dispersion.tex>) `c1e605105a195d52d88d18202306e23a7348f2682f8eba429840f41a90cd02b3`
- [v280_sharpness_of_absolute_carry_dispersion.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/v280_sharpness_of_absolute_carry_dispersion.pdf>) `77df6a2b5f742d78a7e8cbeb80d2f4b3f6684604839c22d274777e891e05648a`
- [v280_lorentz_diffusion_two_lattices.tex](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v280_lorentz_diffusion_two_lattices.tex>) `a4d89d74ef28f9c61509596a08fe294cf81eb0d5421440a4e562f17e93ef9a2e`
- [v280_lorentz_diffusion_two_lattices.pdf](<../../新论文成稿2/研究候选/平面周期Lorentz气体/v280_lorentz_diffusion_two_lattices.pdf>) `8ab853baca502129d20b672fce47134847c64af7b110e68fdac710c01b5f8b39`
- [v280_absolute_carry_dispersion_audit.md](<v280_absolute_carry_dispersion_audit.md>) `5eba4aa994f3f9a2a4a891c68bba453e4cc8689be3b91a87dd5826cedcb63ec8`
- [v280_lorentz_hull_audit.md](<v280_lorentz_hull_audit.md>) `e8d960fbec0325e1728b2f5b42a2722033f0f206cf52669d447ea650e1737ee7`
- [v280_lorentz_two_grid_transfer_audit.md](<v280_lorentz_two_grid_transfer_audit.md>) `f17b708c6371b21cb3b76bf4356015feecd4735c3cfdbead491426183e157673`
- [v280_next_interfaces.md](<v280_next_interfaces.md>) `c814b733dfa073b873a6f8d9745129563ae3d442f7cb5b227edb52644e540f89`
- [v280_shifted_dispersion_for_quotient_words.md](<v280_shifted_dispersion_for_quotient_words.md>) `c118d27d3b7808609048a083d6c9812aa6a3c61cf3dc5c4a0007f5dc08e7736a`
- [v280_absolute_carry_dispersion_replay.py](<v280_absolute_carry_dispersion_replay.py>) `456e6a6c77c26ea7cf33f3dedd421675879e13bfe4b118711ebe66862c3b7c4f`
- [v280_lorentz_hull_replay.py](<v280_lorentz_hull_replay.py>) `ae27902a8a349f00215f04c60b67404a9b867a018be84ce62fa0413ab34d7b68`
- [v280_lorentz_two_shape_replay.py](<v280_lorentz_two_shape_replay.py>) `a200cb9898ad0286caab67d7c55394711b8649edb299d49bc8c4a08fe9de3c17`
- [v280_shifted_dispersion_for_quotient_words_replay.py](<v280_shifted_dispersion_for_quotient_words_replay.py>) `a6e66fe5c1ca63fd957d025552fa901b89728bd2066429c2060a4fc5cd77caff`
- [v280_lorentz_hull_transfer.tex](<v280_lorentz_hull_transfer.tex>) `2738ed3fd1ae09f56365878eaf9c25e2fd02d023329bd2ef93cf24ee6ff35641`
- [v280_lorentz_two_shape_angular_body.tex](<v280_lorentz_two_shape_angular_body.tex>) `75dfc0936041fceedb39564c40d8d71d88f97e6d67d398823adf2a3e4d9d8767`
