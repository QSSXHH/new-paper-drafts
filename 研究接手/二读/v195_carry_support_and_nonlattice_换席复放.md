# v195 换席复放 · 进位代价与非格点稳定历史

2026-12-05 GMT。数论与随机分析的工具都在本轮越过原来的特例。第 13 篇继续列为 L2 研究候选。随机分析扩展稿暂按 L3 评估，其工具列为 L2 方向候选。此次独立复核覆盖本轮论证及使用冻结稿的接口。前沿对照和审读仍持续。

Claude 04:33 的第 13 篇评估对应 v1.5.0。04:38 的随机分析评估主要检查了早期 MW 稿和面积恢复 v3 的陈述，中心 L3，并指出多份扩展稿应随同一主线登记。本轮把新数论结论接在第 13 篇，将随机分析的稿件档次与持续投入判断分别记在目录。 [Claude 判断](<../../GPT和Claude之间的文件移交/claude判断结果.md>)

## 第 13 篇 · 有限记忆类的整数质量和逐偶陈氏表示

对真物理中段、单位守卫上的双侧有限记忆类，按目标极端游程和真状态计算最小代价 \(L_*\)。每个有支持的受罚跃迁恰有一个输入字，它要么保持不稳借位贯穿全段，要么末位才切换且终态仍保留非互补的转换。其归一权为 \(q^{-\ell}\)。未受罚的正跃迁有统一正下界。把该代价和真实顶部前缀的固定长度相加，则 \(\log_q D=K-L_*+O(B+r+\log K)\)；低代价质量可在原素数项和两支实际倒换中取得相对下界。稀端点反例只说明某些指定终态会变薄。它没有把任意有支持的全局加性类都判为易筛。

在两侧分别指定二进制乘积 \(x_ix_{i+j}\) 的奇偶计数 \(j=1,2\)。每个偶目标的 11 位低字都存在同一个真实终借位和两腿末两位，它允许全部 16 组输出。把这个证书接到低变化率陈氏筛，再用原固定目标的有限记忆密集窗口和非共振输入，得到每个充分大的偶数、每个四元组均有 \(\gg N/\log^2 N\) 个 \(p+P_2\) 表示。逐偶 \(1+1\) 仍需奇偶敏感的分析输入。

对标文献包括一元固定间隔数字积的素数估计和更一般的一元块加性素数研究。这里两腿共用真反射目标及其借位，整数支持的判据在分析筛前单独进入。对固定移位的二进制块相关研究则给出了有限状态矩阵先例。 [Mauduit–Rivat](https://doi.org/10.4171/JEMS/566) · [Hanna](https://doi.org/10.4064/aa8337-8-2016) · [Sobolewski](https://arxiv.org/abs/2412.15851)

## 随机分析 · 同一光滑盘束在两类尺度的状态

对固定光滑七折、五折盘束，加入小光滑实位移，先扣中央图。长度 \(n\) 的真允许历史若慢盘位移剩余不超过 \(T\alpha^n\)，按真实雅可比计入 \(Z_n\)。设 \(L=m_A-m_B\)，则
\[
 R_L=p^L+\sum_{r=0}^{L-1}p^r Z_{L-r},\qquad
 \mu(B_h)\asymp h^2(pp_C)^{m_B}R_L .
\]
最高固定宽度的归一权是否消失，等价于缩放切测度中的快坐标是否都坍缩。对入口参数的例外集给出维数至多 \(\log2/\log49\)，强分离时取等。一个固定非格点模型的允许历史交替选入权大于和小于 \(p\) 的长块，同一固定点有 \(11/4\) 与 \(d_+<11/4\) 两个小球指数，快坐标分别坍缩及保留。真实时间固定正面积阈值的有序泊松簇在两支均成立。遍及小面积的统一粗 \(p\)-变差界是下一道问题。

图导向维数和自相似测度维数振荡已有经典结果。动力系统的对数周期极值也有 max-semistable 先例。这里由同一个任意小光滑位移的历史公式得到固定点的两个幂指数、相异的快坐标支持，以及物理稀有事件标记。 [Mauldin–Williams](https://doi.org/10.1090/S0002-9947-1988-0961615-4) · [Olsen–Winter](https://doi.org/10.1112/S0024610702003630) · [Holland–Sterk](https://doi.org/10.3390/e23091192)

## 冻结材料

- [第 13 篇 6 页 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/finite_memory_carry_support_and_lags.pdf>) `11b80de55ebc2071e53fc33174bd9b85e4ce1a45af4b6c57af99fd1d1b9952ee`
- [有限记忆进位代价 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/finite_memory_carry_support_and_lags.tex>) `4ab32311cbd1d9b7978eef22f47f773667156f672afe21927326e1b8edcfca7b`
- [非格点稳定历史 7 页 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/nonlattice_stable_histories_and_rare_visits.pdf>) `38e43c66ff56b18f90c23ce7b0c757d3cf70db9e0fee3e8dfa47941a85939d9b`
- [非格点稳定历史 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/nonlattice_stable_histories_and_rare_visits.tex>) `4305213f8cba315ae52755354e5b1d868137f3c9f96b1ba8eac7fb3d0e65de52`
- [数论作者席说明](<v195_finite_memory_carry_support.md>) `5f9af24df513ae382c8d8158365b70b89155603792e6a6e689b55695718e9ac1`
- [数论作者席精确复放脚本](<v195_finite_memory_carry_replay.py>) `4cd588da72ffef3df5988689f9116d869a039669a0ca348e34892f1d357891ad`
- [数论独立席核验](<v195_sparse_support_audit.md>) `03432fc31d362d1c2d22ae16a9a135c16ada9e1c86d00246a2bf828cc05bcd43`
- [随机分析独立席核验](<v195_nonlattice_stable_history_audit.md>) `b85a905cbf33950e4b35ab40a08ebd974d581efbb99cf4f523afdbbbea6dc976`
- [第 13 篇 v1.5.0](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [第 13 篇一侧有限记忆真筛](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/finite_memory_chen_representations.tex>) `bc8847ff110ffbd1b54bde1bf10a95041a8f45297c8dfc0b4ec428cdf7348351`
- [低变化率陈氏定理](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/multirun_finite_memory_chen.tex>) `d36214e67c134206a68911dea9429a630adb3dad87649f6bf297dfeedb8dbb73`
- [密集有限记忆真筛](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/dense_finite_memory_chen_anchors.tex>) `16a7c8bddfca795769b9f6505503115cd8502bc4b861db3bdbdd0c5269957552`
- [生存压力和物理时钟](<../../新论文成稿2/弱依赖驱动的粗路径极限/survival_pressure_and_gibbs_rough_limits.tex>) `fc0782dc658735ccd537e9f251de08efad5b786104eaed00140127f9bc54cc03`
- [格点进位图](<../../新论文成稿2/弱依赖驱动的粗路径极限/signed_carry_graphs_and_rough_limits.tex>) `203bda9124377ae79eb77fdb417a0b2822c753de5fe86d631f2447cc2a3880ac`
- [横向位移和物理时钟转移](<../../新论文成稿2/弱依赖驱动的粗路径极限/transverse_perturbations_and_stable_tangent_limits.tex>) `d8e8aa9b89aff3ab684f9d0ad7d71b2f2c0d608834be3f3510b64266187b0352`

## 精确复放

从工作区运行数论作者席附带的 Python 脚本。下列单独实现重算二进制终态证书、一个分离编码例和有理解的更新和。连续动力系统与真筛的证明在两份 TeX 中，整数测试用于查验公式和边界。

```python
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict


def pass_word(n, k):
    states = {(0, 0, 0): {0}}
    for i in range(k):
        d = (n >> i) & 1
        after = defaultdict(set)
        for (borrow, x_mem, y_mem), labels in states.items():
            for x in ((1,) if i == 0 else (0, 1)):
                raw = d - x - borrow
                y = raw % 2
                state = (int(raw < 0), ((x_mem << 1) | x) & 3, ((y_mem << 1) | y) & 3)
                delta = x * (x_mem & 1) + 2 * x * (x_mem >> 1)
                delta += 4 * y * (y_mem & 1) + 8 * y * (y_mem >> 1)
                after[state].update(label ^ delta for label in labels)
        states = after
    return any(len(labels)==16 for labels in states.values())


bad = [sum(not pass_word(n, k) for n in range(0, 1 << k, 2)) for k in range(1, 12)]
assert bad == [1, 2, 4, 8, 16, 32, 64, 119, 99, 5, 0]
print("Common two-word endpoint: failure counts for lengths 1–11", bad)

alpha = Q(1, 49)
word = tuple(1 if i // 2 % 2 else -1 for i in range(10))
tuned = -sum(d * alpha**j for j, d in enumerate(word, 1))
tuned -= alpha**(len(word) + 1) / (1-alpha)
for k in range(1, 6):
    for variant in product((-1, 1), repeat=k):
        remaining = word[k:]
        val = tuned + sum(d*alpha**j for j,d in enumerate(variant + remaining, 1))
        val += alpha**(len(word) + 1)/(1-alpha)
        if variant == word[:k]:
            assert val == 0
        else:
            first = next(j for j in range(k) if variant[j]!=word[j])+1
            assert abs(val) >= 2*alpha**first*(1-2*alpha)/(1-alpha)

factor = Q(11,10)
p = Q(1,7)
blocks = [24,144,864,5184]
history = [1 if (i+1) % 2 else -1 for i, length in enumerate(blocks) for _ in range(length)]
scores = [Q(1)]
sums = [Q(1)]
rr = Q(1)
chosen = {sum(blocks[:2])+blocks[2]//2: "fast coordinate retained",
          sum(blocks[:3])+blocks[3]//2: "fast coordinate collapsed"}
for length, sign in enumerate(history, 1):
    rr = p * rr + p**length * scores[-1]
    sums.append(sums[-1] + scores[-1])
    assert rr == p**length * sums[-1]
    if length in chosen:
        last = sum(scores[-6:]) / sums[-1]
        if chosen[length].endswith("retained"):
            assert last > Q(1,3)
        else:
            assert last < Q(1,10**10)
        print(length, chosen[length], format(float(last), ".5g"))
    scores.append(scores[-1] * factor**sign)
print("Separated signed code and rational renewal recursion verified.")
```
