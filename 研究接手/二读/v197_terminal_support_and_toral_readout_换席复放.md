# v197 换席复放 · 有限记忆终态与环面慢方程读出

2026-12-05 GMT。第 13 篇 L2 研究候选。环面慢方程的短扩展随原随机分析线登记，初评强 L3，工具为 L2 方向候选。两位独立审读分别核算本轮证明的核心接口。外部专家审读尚未完成。

## 第 13 篇 · 不依赖逐种数字统计的支持判据

单轨闭路标签子群给出低字允许陪集。对多变化目标，固定真终态并用区间 Fourier 界配合双轨 \(U^2\) 消去非结构角色，在同一终态支持全部允许陪集。对常值尾，稳定互补图用成对闭路子群计算所有出口，晚切换与不切换的强制端态单列，保留原终态和周期。吸收性将统一共同终态支持化成有限判断。若失败，可构造实际有限目标低字加最终常值的坏尾。稀变化时的真 sieve 下界依赖低代价的实际质量，稠密范围在固定局部允许守卫下保留两个原倒换。

交替四位 \(0101,1010\) 的计数奇偶是三次统计。互补游程接缝上的混合差分调整两腿的联合奇偶，隔离闭路独立调整第一腿，因此每个充分大的偶数在四种两腿奇偶下各有 \(\gg N/\log^2 N\) 个 \(p+P_2\) 表示。延后读位的反例显示，在 \(N=2^K\) 的真中央区间，两腿可各有常密度，某些联合类却没有整数解。把区间各端多纳入 \(2^m\) 个整数后，这些类的质量是 \(\asymp2^m\)。这解释了相对陈氏筛为何要看联合质量。逐偶双真素数仍缺奇偶敏感的分析量。

相关原文已有自动序列的 Gowers 分解、移位下块计数分布和一元数字块素数定理。当前增量是判定两个真互补整数在共同末态下的联合标签，以及真实整数支持进入素数项与两次倒换的量词。 [Byszewski–Konieczny–Müllner](https://doi.org/10.19086/da.75201) · [Sobolewski](https://arxiv.org/abs/2412.15851) · [Hanna](https://doi.org/10.4064/aa8337-8-2016)

## 随机分析 · 固定慢方程的严格正预测误差

任何 \(\operatorname{tr}M\ge3\) 的 \(SL_2(\mathbb Z)\) 环面自同构采用其特征坐标与指定奇异面积悬挂时，\(\det(m,Mm)\) 对非零格点为非零整数，给真实短回返对与线性根锥估计。用同一比例规约得到布朗和独立的稳定中心过程。两条具有相同净跳的相位支路，其簇内二阶积分 \(\int P_1\,dP_2\) 有严格分离。迹 3 的间隔由有理区间复算，较大迹由中央段和几何尾直接估计。

固定有界向量场 \(V_1=\partial_z,\ V_2=\tanh z\,\partial_x,\ V_3=\tanh z\tanh x\,\partial_y\)。选定跳跃之前的 \(z,x\) 已由普通驱动确定。给定整条布朗增强和净面积过程后，两条隐相位仍有正条件权重。令 \(\beta=\tanh'(z_-)\)，\(\omega\) 为支路权重下界，\(\delta\) 为归一化簇内二阶积分间隔，则选定跳幅的条件方差下界为 \(\omega^2(\delta\beta^2\tanh'(x_-)E_1^2/2)^2\)。故同一完整普通驱动不能精确预测该慢跳。结论覆盖固定的线性环面矩阵与指定悬挂。

文献已有装饰极限和非 Marcus 慢方程。本轮的增量是用同一组三个固定有界场把净端点歧义变成条件预测误差，并覆盖一类经典线性双曲系统。 [Chevyrev–Friz](https://doi.org/10.1214/18-AOP1264) · [Chevyrev–Korepanov–Melbourne](https://arxiv.org/abs/2312.15734) · [Freitas–Freitas–Melbourne–Todd](https://doi.org/10.1214/24-EJP1231)

## 冻结材料

- [第 13 篇 6 页 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/binary_finite_memory_terminal_support.pdf>) `9de857914a7150afb90880c8f55784cb830dc2ea7136deb9a63d756d3e6713e4`
- [二进有限记忆终态 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/binary_finite_memory_terminal_support.tex>) `cc143782ad842bfe556466f795b2ade85b023c89d512d979a68fcb68750dad87`
- [环面慢方程 5 页 PDF](<../../新论文成稿2/弱依赖驱动的粗路径极限/slow_response_from_hidden_toral_profiles.pdf>) `6c8f21d98aa9cff6383da71c76a56b529cc84b26e1b9f415adb922b869148c6c`
- [环面簇内读出 TeX](<../../新论文成稿2/弱依赖驱动的粗路径极限/slow_response_from_hidden_toral_profiles.tex>) `3ff4cec9004b6648ab2229ab1cfb5f746c68b2f885b3788156378f21361df97b`
- [数论作者席回执](<v197_binary_terminal_support.md>) `1745c0e2d5ac3b46452dbc2ce1a5aa4bad95a5aa55fd8cf443c89e5a2d9cca36`
- [数论作者席复算](<v197_terminal_support_replay.py>) `0fc79732454e1295266cc2ee659e0ab5eb20d3542f751e8eb4bf323725f546a4`
- [数论独立席核验](<v197_finite_memory_support_audit.md>) `9ad6606efbf0af1c8129c697d5fed04688e0a86ce0a84d84ea4e820cb24b776b`
- [概率独立席核验](<v197_cat_slow_readout_audit.md>) `970ceddf211eb45eb0df80adf5dbf4c01d4506e55248280d49cf7f3d363b2655`
- [独立区间复算](<v197_toral_branch_interval_replay.py>) `7125027f6e8a97bfa514daf5582693fd3e6936ee6e2859553585d2bea013d8f0`
- [第 13 篇 v1.5.0](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.5.0.tex>) `110d506f692ce44a735ba462ea753c67d87f8d9cefd72a5fe7373e8bb742e3ab`
- [稀变化真筛](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/multirun_finite_memory_chen.tex>) `d36214e67c134206a68911dea9429a630adb3dad87649f6bf297dfeedb8dbb73`
- [密集有限记忆真筛](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/dense_finite_memory_chen_anchors.tex>) `16a7c8bddfca795769b9f6505503115cd8502bc4b861db3bdbdd0c5269957552`
- [低代价相对质量](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/finite_memory_carry_support_and_lags.tex>) `4ab32311cbd1d9b7978eef22f47f773667156f672afe21927326e1b8edcfca7b`
- [有限间隔通用支持](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/all_binary_lag_parities_chen.tex>) `e2e8e814a2ab62da9738314ce4bfcd2b154974dc62d7837f65c04dde571d29c9`
- [径向剖面粗极限与经典猫映射](<../../新论文成稿2/弱依赖驱动的粗路径极限/rough_profile_transfer_and_cat_map.tex>) `685f1c21d8f33514821fdc1dfca31bab390a75177900cea1db8cc8d495894a8c`
- [早期净端点读出理论](<../../新论文成稿2/弱依赖驱动的粗路径极限/研究记录/area_endpoint_observability.tex>) `5b10369a73d817ef950021f9f5076e5f364cc38b0ae7899393250754e1018611`
- [真实物理时钟与小面积估计](<../../新论文成稿2/弱依赖驱动的粗路径极限/survival_pressure_and_gibbs_rough_limits.tex>) `fc0782dc658735ccd537e9f251de08efad5b786104eaed00140127f9bc54cc03`

## 精确复放

从工作区运行数论作者席脚本与概率独立席的区间脚本。下列两段是主席的独立检查，分别用真实借位推进交替四位与延迟读位表，用有理区间复算迹 3 的簇内积分间隔。

```python
from collections import defaultdict

R=3
keep=(1<<R)-1

def alt(word):
    v=[(word>>i)&1 for i in range(4)]
    return (v[0]^v[1]) & (v[1]^v[2]) & (v[2]^v[3])

def delayed(word):
    newest_three=word&7
    return int(newest_three not in (0,7))

shift_masks=[[sum(1<<(i^d) for i in range(4) if v>>i&1)
              for v in range(16)] for d in range(4)]

def step(state, d, depth, table):
    new=defaultdict(int)
    for (borrow,x,y),mask in state.items():
        for a in ((1,) if depth==0 else (0,1)):
            b0=d-borrow-a
            b=b0%2
            wx=(x<<1)|a
            wy=(y<<1)|b
            change=table(wx)|2*table(wy) if depth>=R else 0
            key=(int(b0<0),wx&keep,wy&keep)
            new[key]|=shift_masks[change][mask]
    return new

start={(0,0,0):1}
bad=[step(start,0,0,alt)]
counts=[]
for depth in range(1,31):
    counts.append(len(bad))
    if not bad:
        break
    unseen=[]
    for state in bad:
        for d in (0,1):
            new=step(state,d,depth,alt)
            if 15 not in new.values():
                unseen.append(new)
    bad=unseen
assert not bad
print("Alternating cubic table: bad prefix counts",counts)

state=start
for depth in range(36):
    state=step(state,0,depth,delayed)
    assert all(mask in (1,8,9) for mask in state.values())
print("Delayed complement-invariant table: true all-zero tail remains locked")

# Individual cubic order and effective terminal obstruction use different tables.
def diff(f,base,*digits):
    out=0
    for u in range(1<<len(digits)):
        x=base
        for i,d in enumerate(digits):
            if (u>>i)&1:
                x^=1<<d
        out^=f(x)
    return out
assert any(diff(alt,b,0,1,3) for b in range(16))
assert all(not diff(delayed,b,3) for b in range(16))
print("Cubic mixed difference and delayed inactive end verified")
```

```python
from fractions import Fraction as F
from math import isqrt

S = 10**24
class Interval:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = F(lo if hi is None else hi)
        assert self.lo <= self.hi

    @staticmethod
    def wrap(x):
        return x if isinstance(x, Interval) else Interval(x)

    def __add__(self, x):
        x = self.wrap(x)
        return Interval(self.lo + x.lo, self.hi + x.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, x):
        return self + (-self.wrap(x))

    def __rsub__(self, x):
        return self.wrap(x) + (-self)

    def __mul__(self, x):
        x = self.wrap(x)
        vals = [p*q for p in (self.lo,self.hi) for q in (x.lo,x.hi)]
        return Interval(min(vals),max(vals))

    __rmul__ = __mul__

    def inverse(self):
        assert 0 < self.lo
        return Interval(1/self.hi,1/self.lo)

    def __truediv__(self, x):
        return self * self.wrap(x).inverse()

    def sqrt(self):
        assert self.lo >= 0
        low = isqrt((self.lo.numerator*S*S)//self.lo.denominator)
        high = isqrt((self.hi.numerator*S*S)//self.hi.denominator)+1
        return Interval(F(low,S),F(high,S))

    def __pow__(self, m):
        assert self.lo>0
        if m < 0:
            return self.inverse()**(-m)
        return Interval(self.lo**m,self.hi**m)

lam = Interval(F(2618033988749894,10**15),F(2618033988749896,10**15))
assert lam.lo**2-3*lam.lo+1<0<lam.hi**2-3*lam.hi+1
M = 8
tail = 3*F(4,25)**(M+1)/(1-F(4,25))
phases = [(Interval(1),(F(276,1000),F(277,1000))),
          (lam,(F(217,1000),F(219,1000)))]
for q,(lo,hi) in phases:
    sx=sy=moment=Interval(0)
    for j in range(-M,M+1):
        a=lam**j
        b=q/a
        r2=a*a+b*b
        # Replace correlated products by interval endpoints outward.
        fac=Interval(F(1,2))/(r2*r2.sqrt())
        x,y=a*fac,b*fac
        moment+=(sx+x/2)*y
        sx+=x
        sy+=y
    assert sx.hi+sy.hi+2*tail<1
    moment=Interval(moment.lo,moment.hi+2*tail)
    sx=Interval(sx.lo,sx.hi+tail)
    val=moment/(sx*sx)
    assert lo<val.lo<=val.hi<hi
    print("cat phase", float(q.lo), "certified interval",
          format(float(val.lo),".9f"),format(float(val.hi),".9f"))
```
