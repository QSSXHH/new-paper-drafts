# v193 换席复放 · 多游程有限记忆筛与横向位移临界

2026-12-05 GMT

## 第 13 篇 · 多游程的真实陈氏筛

**结构结果。** 多个极端游程之间可夹少量任意数字。逐游程记录实际等待及第一次借位稳定的数位，再固定记忆长度所需的两侧邻位。由真实借位得到互不相交的数字胞。在胞内，两侧一般有限记忆统计等于单个合成块统计加常量。受支持的角色主项用低位基数守卫及 \(q-1\) 的同余，非周期项用 v191 带符号实扭相。普通项调用 v169 的任意位置盒和两次真实倒换，保留 \(N^{.495}\) 与 \(N^{.49}\) 的权。几何等待的指数矩表明，低成本的胞保留所有严格中段整数质量，误差为固定幂的小量。对 \(D\ge N^{1-\gamma}\) 的一般指定类，得到 \(\gg D/\log^2 N\) 个 \(p+P_2\) 表示。单个有低成本证书的胞也可直接用筛。 [Bourgain 关于任意位置指定数位的原文](https://arxiv.org/abs/1307.0398) · [Nath 关于数字条件进展和有符号输入的原文](https://arxiv.org/abs/2108.09212)

**双侧二进制应用。** 在模 128 的每个偶目标中，四种低位相邻 11 奇偶可以在同一借位出口和同一对顶位内实现。任意补共同的有效高位后，四对各有 \(\gg N\) 整数质量。故二进制变化率够小的每个大偶数有四类真实 Chen 表示，最长游程可有固定上界。换席核对了盒内严格主项、普通权与原两次倒换、筛损失和离散 Fourier 预算。低实频另有秩一 CRT 推导，其旧覆盖范围已有 v169。当前仍有实际覆盖缺口：把正比例变化集中到一段并留另一段为长常值时，稀多游程定理和要求每个相关窗口活跃的 \(G_{\rm aut}\) 都不能直接应用。下一关是在同一个真实算术锚上同时处理切口端位和两条商行的各自相邻借位移位。

## 随机分析 · 横向位移和随参数变化的真实轨道

**空间机制。** 固定原光滑膨胀底和局部线性映射，向慢盘加入非负实位移 \(\epsilon\)。若快盘在第一次非零逆标签前等待 \(N_0\) 位，慢盘额外位移等于 \(\epsilon\rho_A^{N_0}/(1-\rho_A)\)，误差受第一次拒绝前的慢深度控制。球质量统一为
\[
  M_\epsilon(h)=h^{d_0}(1+\epsilon h^{\nu-1})^{-g},\quad
  \nu=\log49/\log625,\qquad
  g=\log(\lambda/(1/7))/\log49 .
\]
临界时，慢盘按快盘所在环带平移，同一生存类内部出现条件相关。超过临界且位移也趋零时，快盘坐标坍缩，等待深度作为离散卷积保留。固定任意正位移时，固定点的局部维数变为 \(11/4\)。同时改变两类生存率时，有效竞争由慢深度与较长中央深度的差控制。该联合变参数结论限于空间切律。

**真实物理极限。** 选择与 \(M_\epsilon\) 一致的实际闭圆面积，在固定底、位移随 \(n\) 变化的三种尺度中，统一控制小球二次命中、有限字条件投影、临界小带及物理屋顶。最近根给有序中心簇，与同底的布朗首层独立。带补偿的全时段粗极限在同一时钟比较中闭合，整盘束反射时补偿消失。现有周期稀根和装饰过程提供比较基准。这里新增的是参数和尺度共同改变时的切律、局部维数及真实闭圆粗观测。带符号扰动允许抵消，需要另证首出界。随机分析与第 13 篇均保留 L2 研究候选。 [周期稀根原文](https://arxiv.org/abs/1204.2304) · [带装饰慢过程原文](https://arxiv.org/abs/2312.15734)

## 冻结来源与 SHA-256

- [数论 5 页 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/multirun_finite_memory_chen.pdf>) `28569beb0be46f53bc7511d2790f562995671d2d962412c6472be003656ba92b`
- [数论 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/multirun_finite_memory_chen.tex>) `d36214e67c134206a68911dea9429a630adb3dad87649f6bf297dfeedb8dbb73`
- [随机分析 8 页 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/transverse_perturbations_and_stable_tangent_limits.pdf>) `eaf60017038a07633ddc84c72e40148c3e17b3e0d6ab322cacb9148cc324871a`
- [随机分析 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/transverse_perturbations_and_stable_tangent_limits.tex>) `d8e8aa9b89aff3ab684f9d0ad7d71b2f2c0d608834be3f3510b64266187b0352`
- [数论作者回执](<v193_multirun_arithmetic.md>) `a5ab1cae967b06bd80f13fa8f8d24e32e3fec3d920dc1583c58a5a3900d2c25e`
- [多游程真筛与密集接口冷读](<v193_multirun_chen_cold_audit.md>) `5a442fd9c3653614d45c0633deed07eb4c2c581a0017a9fbdf8eb3214658367e`
- [内部锚的低频独立推导](<v193_multirun_mask_audit.md>) `1e199864f7147bc1143bd929b3b4d1077e19cf1f735f5b5a8bd4cc5ccff193c7`
- [三种切律和物理钟独立冷读](<v193_leakage_tangent_audit.md>) `edcf5d5980b402d06f77de15f739cf8949551537afa00f64d6fcf46f1191328a`
- [数论 PDF 线路图新增页源](<../../GPT和Claude之间的文件移交/思路图/思路图_多游程有限记忆陈氏表示.tex>) `acf1c749bd067c1a985eebc66fdb3d43c821523a4bbed9f2c3a7233b6d7affb4`
- [随机分析 PDF 线路图新增页源](<../../新论文成稿2/_说明源文件/思路研究图_正横向位移的临界与物理粗极限.tex>) `ead2741e4ec5235cf0c891f16fc4f1cf2d67225a20fa59e2f904974c605fd3f5`

## 位移的精确复算

分数算术核对中央深度、几何位移和 annulus 的重标。真实借位和双侧低七位证书的复算在数论作者回执。

```python
from fractions import Fraction as F
from itertools import product

A, B, p, c = F(1,49), F(1,625), F(1,7), F(1,5)
rate = F(2,7)
q = p/rate

def depth(v):
    power, m = F(1), 0
    while power*A >= v:
        power *= A
        m += 1
    return m

count = 0
for mb, delay, multiplier in product(range(3,17), range(-1,9), (F(1),F(3,2),F(49,2))):
    h = B**mb
    s = multiplier*A**(-delay)
    eps = s*h/A**mb
    if eps > F(1,20):
        continue
    ma = depth(h)
    me = depth(h/eps)
    k = max(mb,me)
    assert k <= ma
    assert A**(-(k-mb)) <= max(s,1) < A**(-(k-mb+1))
    slow_wing = ma-k
    weighted = p**k*(p**slow_wing+4*p*sum(
        (p**r*rate**(slow_wing-r-1) for r in range(slow_wing)), F(0)))
    envelope = rate**ma*q**k
    assert 1 <= weighted/envelope <= 4
    assert envelope/(rate**ma*(q*c)**mb/c**mb) == q**(k-mb)
    count += 1

shifts = 0
for zeros, wing, old_tail in product(range(9),range(1,8),range(16)):
    last_allowed = zeros+wing
    history = [0]*zeros + [1]*wing
    history += [(old_tail >> i) & 1 for i in range(4)]
    actual = sum((A**i*d for i,d in enumerate(history)), F(0))
    formula = A**zeros/(1-A)
    assert A**zeros <= actual <= formula
    assert 0 <= formula-actual <= A**last_allowed/(1-A)
    shifts += 1

for r in range(-6,18):
    point, mass = B**r*F(1,20), (1-q)*q**r
    moved_point = B*point
    assert B**(r+1)/250 < moved_point < B**(r+1)
    shift = A**r/(1-A)
    assert A*shift == A**(r+1)/(1-A)
    assert q*mass == (1-q)*q**(r+1)
    assert sum(((1-q)*q**j for j in range(r,r+20)), F(0))+q**(r+20)==q**r
assert rate*q*c == F(1,35)
print(f"{count} pressure-depth comparisons, {shifts} actual finite-tail shifts, 24 annulus and convolution checks")
```
