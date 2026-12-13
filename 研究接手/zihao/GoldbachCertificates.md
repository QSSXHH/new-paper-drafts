# 哥德巴赫筛法中的组合消去与 Lean 证书

配套阅读 [整数估计工具](GoldbachTools.md) 和 [中央窗的筛权与见证](GoldbachCentral.md)。本页给出可单独使用的有限恒等式。**三类剩余形状要同时消失，主项系数固定为 1 时，三个辅助权只能取 $2,12/5,6/5$**。这个结论可以在处理素数分布误差之前验证。

| 要核对的问题 | 可直接采用的结论 | 必须保留的条件 |
|---|---|---|
| 小素因子能否整体消去 | 第 1 节给逐个整数的卷积等式 | 先合完整卷积，六阶展开中非空位置为 1 至 5 个 |
| 人工权如何确定 | 第 2 节用配对递推得到三行系数和唯一解 | 真素互异，外标记无序，同一批整数上逐项合并 |
| 禁止一类见证后还剩哪些形状 | 第 3 节给补集交换与迭代下界 | 必须检查所有合格子集，保留开区间的端点 |
| 怎样独立复验数值和代数 | 第 4 节含完整的 Lean 文件 | 只依赖 Lean 与 Mathlib，无外部数据 |

这些结果不提供逐偶的真素数对正下界。它们把有限组合问题从后续的筛余项、同余分布与有效起点问题中分离出来。

## 1　完整卷积中的小素因子

### 1.1　对任意指定素数集都成立的恒等式

设 $S$ 是任意固定的素数集，$R(n)$ 是正整数 n 的素因子全在 S 中的指示，$M(n)=\mu(n)R(n)$，$\mu$ 为 Möbius 函数。特别地 $R(1)=M(1)=1$。以下 $f*g$ 是 Dirichlet 卷积，$f^{*j}$ 为 j 次卷积幂，$\delta_1(n)=1_{n=1}$，$\mathcal D f(n)=\log(n) f(n)$。

因为 $R(ab)=R(a)R(b)$ 对所有正整数成立，
$$
 (R*M)(n)=R(n)\sum_{d\mid n}\mu(d)=\delta_1(n).
$$
对每个 $ab=n$ 分开 $\log a+\log b$，得到卷积的乘积法则 $\mathcal D(f*g)=(\mathcal D f)*g+f*(\mathcal D g)$。于是对每个 $j\ge1$
$$
 R^{*j}*M^{*j}=\delta_1,\qquad
 (\mathcal D R^{*j})*M^{*j}=j(\mathcal D R)*M .
$$
第二式中的 $\mathcal D$ 作用在整个 $R^{*j}$ 上。取 $S=\{p:z_0<p\le z_1\}$ 时，R 保留这些素数的全部幂。

### 1.2　六阶展开与第六个位置

设第 j 项有 j 个有序自由位置及 j 个 Möbius 位置，$1\le j\le6$。把每个自由位置中的 S 部分连同幂次剥离，余下的整数叫作核心。固定 k 个不等于 1 的有序核心，记其乘积的对数为 x。它们在 j 个位置中的放法有 $\binom jk$ 种。令 $d$ 为全部剥离部分和 Möbius 位置的总积，假定固定 d 后，所有这些位置都允许完整的 S 卷积分解。令
$$
 a_{jk}=(-1)^{j-1}\binom6j\binom jk .
$$
对称平均自由位置上的对数后，$1\le k\le5$ 时有
$$
 \boxed{\;
 \sum_{j=1}^6\frac{a_{jk}}j
 \left\{x(R^{*j}*M^{*j})(d)+((\mathcal D R^{*j})*M^{*j})(d)\right\}
 =\frac{(-1)^{k-1}}k x\,\delta_1(d).
 \;}
$$
**短证。** 用 $\binom6j\binom jk=\binom6k\binom{6-k}{j-k}$，得到
$$
 \sum_j a_{jk}=0,\qquad
 \sum_j a_{jk}/j=(-1)^{k-1}\binom6k\int_0^1 t^{k-1}(1-t)^{6-k}dt
                 =(-1)^{k-1}/k.
$$
第一项消去小素部分的对数，第二项保留核心对数。代入上一节即得。若核心乘积大于 1，在 $d=1$ 上除回原整数的对数，每个有序 k 元组的系数就是 $(-1)^{k-1}/k$。

**两个失效点。** 当 $k=6$ 时 $\sum_j a_{j6}=-1$。取 d 为 S 中的一只素数，左边等于 $-\log d$。若每个非空核心的对数长度都大于 .18，总长至多 1，六个非空核心便不可能出现。另一处风险是固定 d 后再按某个小因子所在的位置删项。举例来说，$d=p\in S$ 时 $R*M$ 在 d 上由 $1-1$ 消去，删掉任一分解就留下非零项。

## 2　三类形状的系数与唯一性

固定一个尺度 $X>1$，素数 p 的长度为 $\log p/\log X$，乘积长度为各长度之和。考虑一批互异真素数，长度总和在 $(.98,1]$，且每颗都属以下两段之一
$$
 B=(.193,.20001),\qquad A=(.375,.49].
$$
记 i 为 B 颗数，j 为 A 颗数。从本节起 j 与上一节的展开序号无关。必要条件是
$$
 98000<20001i+49000j,\qquad19300i+37500j<100000.
$$
逐个代入 $j=0,1,2$ 即得 $(i,j)=(5,0),(3,1),(1,2)$，而三只 A 已超长。有 A 时每颗 A 至多长 .432 或 .421。因此，若每个核心须在 $(.18,.45]$，可用的核心恰为一只 B、一只 A 或一对 B。任意两只 B 都可配对。

### 2.1　从无序配对得到有序核心

从 r 只带标签的 B 中选 h 个互不相交的无序对。记方案数为 $p(r,h)$，则
$$
 p(r,h)=\frac{r!}{(r-2h)!\,2^h h!},\qquad
 p(r+2,h+1)=p(r+1,h+1)+(r+1)p(r,h).
$$
第一式先排标签，再消掉未用标签的顺序、每对内的顺序及各对之间的顺序。第二式按第一颗是否配对分类，初值 $p(r,0)=1$，$2h>r$ 时为零。以下代码用递推计算，再用阶乘公式独立核验。

余下 r 只 B 与 j 只 A 非空时，若选了 h 对，就有 $k=r+j-h$ 个核心。它们的 $k!$ 个次序各贡献 $(-1)^{k-1}/k$，故总系数为
$$
 C(r,j)=\sum_{0\le 2h\le r}p(r,h)(-1)^{r+j-h-1}(r+j-h-1)!.
$$
从全部 i 个 B 中先取 a 只外标记，不参与核心配对。相应系数为
$$
 D_a(i,j)=\binom ia C(i-a,j)
$$
并在 $a>i$ 或 $i+j\le a$ 时置零。特别地 $a=2$ 的因子是 $\binom i2$，有序计法要除以二。

### 2.2　权重由三条方程确定

记 P 为无外标记的展开系数，$K_2,K_3$ 分别为先取一、两只 B 作外标记再展开剩余位置的系数。即 $P=D_0,K_2=D_1,K_3=D_2$。$K_4$ 直接指示三只 B 和一只 A 的真素形状，不再展开。下表是**展开后的有号系数**，负数不表示负的素数个数。

| $(i,j)$ | $P$ | $K_2$ | $K_3$ | $K_4$ |
|---|---:|---:|---:|---:|
| $(1,2)$ | 2 | −1 | 0 | 0 |
| $(3,1)$ | 0 | 3 | −3 | 1 |
| $(5,0)$ | −6 | 15 | −10 | 0 |

例如五只 B 的第一列为 $24-10\cdot6+15\cdot2=-6$。令 $P+\alpha K_2+\beta K_3+\gamma K_4$ 每行都为零。第一行定 $\alpha=2$，第三行给 $-6+15\alpha-10\beta=0$，第二行给 $3\alpha-3\beta+\gamma=0$。从而
$$
 \boxed{(\alpha,\beta,\gamma)=(2,12/5,6/5).}
$$
唯一性限于这三种辅助项、固定 P 系数和逐形状全消的要求。允许额外形状或只要求某种平均抵消时，方程已改变。将该组合用于筛法，还须证明实际展开满足上述分组条件，分别处理重复素因子、其余形状和筛余项。合并前按符号删去一部分会破坏表中的消去。

## 3　禁止见证后的补集交换

这个引理独立于前两节。把长度至少为 b 的因子称为大因子，分成不交的两组 L 和 R。$w(A)$ 表示子集 A 的长度和。假设**所有大因子子集**的长度和都避开开区间 $(a,h)$，并写
$$
 g=h-a>0,\quad w(L)=a-d,\quad w(R)=h+\eta .
$$
给定 $A\subseteq L,\ B\subseteq R$，记 $z=w(B)-w(A)$。对 $A\cup(R\setminus B)$ 应用禁区限制得 $z\notin(\eta,g+\eta)$，对 $(L\setminus A)\cup B$ 再用一次得 $z\notin(d,g+d)$。若 $|d-\eta|<g$，两区间相交，合并为
$$
 z\notin(p,q),\qquad p=\min(d,\eta),\quad q=g+\max(d,\eta).
$$
若不满足相交条件，仅用第一条也可，取 $p=\eta,\ q=g+\eta$。

**迭代规则。** 从 $U=\varnothing$ 开始，凡 $x\in L\setminus U$ 满足 $w_x<q-p+w(U)$ 就可加入 U，其中 $w_x=w(\{x\})$。若 $y\in R$ 且 $w_y>p$，则
$$
             w_y\ge q+w(U).
$$
证明时维持较强的归纳命题。对所有 $A\subseteq L\setminus U,\ B\subseteq R$，都有 $z\le p$ 或 $z\ge q+w(U)$。加入 x 时，同时考虑 A 与 $A\cup\{x\}$。若前者的差在高侧，减 $w_x$ 后仍大于 p，故由旧命题仍在高侧。原差至少为 $q+w(U)+w_x$，归纳完成。最后取 $A=\varnothing,B=\{y\}$。

例如 $a=.464,h=.5,\ 0\le\eta<2^{-12},\ b=.004$ 时，只用第一条禁区就能将 L 中全部长 $<.036$ 的因子加入。其总长为 u 时，每个 R 因子至少长 $.036+\eta+u$，因而
$$
 |R|(.036+\eta+u)\le .5+\eta,\qquad |R|\le13.
$$
若恰有 13 个，则 $u\le(.032-12\eta)/13<.004$，所以 $u=0$。

**端点例子。** 取 $L=(.036,.4279), R=(.0361,.464)$。全部子集避开 $(.464,.5)$，但若把 .036 也加入 U 就会得到错误下界。原因是 .464 加 .036 恰好跨到 .5。若因子来自平方自由整数 $m>1$ 且长度以 m 为底，非整数有理长度不可能对应约数。确实，若 $u^v=m^w$ 且 $v,w$ 互素，取一颗 $p\mid m$ 的赋值可知 $v\mid w$。连续形状模型仍须单独保留端点。

## 4　可复制的 Lean 证书

下面一段是完整文件。保存为 `GoldbachCertificates.lean`，在已配置 Mathlib 的 Lean 项目中运行

```sh
lake env lean GoldbachCertificates.lean
```

实测环境为 Lean 4.36.0 和 Mathlib 提交 `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`。使用该依赖环境直接将下列源码送入 Lean，退出码为 0。七条 `#print axioms` 的输出均只含 `propext`、`Classical.choice`、`Quot.sound` 的子集。代码不读取素数表，不调用外部求解器。

- `HB6`、`sixth` 验证两种六阶系数和边界，60 为 1 至 6 的公倍数。
- `matching`、`table`、`shapes`、`cancel` 核对配对公式、展开表、形状穷尽及清分母后的抵消。`unique` 在实数上核对唯一解。
- 本段代码从已定义的组合和出发。第 1 节的卷积法则及第 3 节的禁区引理可用文中的短证独立复核。完整卷积恒等式与禁区归纳另有单独的 Lean 核验，未编入此片段。实际筛估计、重复素因子的总费用和哥德巴赫猜想均未由此验证。

```lean
import Mathlib.Basic.Real.Basic
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Tactic.Linarith

set_option autoImplicit false
namespace GoldbachCertificates

def signs (j : ℕ) : ℤ := (-1 : ℤ)^(j-1)
def pick (j k : ℕ) : ℤ := signs j * (Nat.choose 6 j : ℤ) * (Nat.choose j k : ℤ)
def hb (k : ℕ) : ℤ := ([1,2,3,4,5,6].map (fun j => pick j k * (60 / (j : ℤ)))).sum
def tiny (k : ℕ) : ℤ := ([1,2,3,4,5,6].map (fun j => pick j k)).sum

theorem HB6 (k : ℕ) (hl : 1 ≤ k) (hh : k ≤ 5) :
    hb k * k = 60 * signs k ∧ tiny k = 0 := by
  have : k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 4 ∨ k = 5 := by omega
  rcases this with rfl | rfl | rfl | rfl | rfl <;> decide

theorem sixth : tiny 6 = -1 := by decide

def pairs : ℕ → ℕ → ℕ
  | _, 0 => 1
  | 0, _+1 => 0
  | 1, _+1 => 0
  | r+2, h+1 => pairs (r+1) (h+1) + (r+1) * pairs r h

theorem matching (r h : ℕ) (hr : r ≤ 5) (hh : 2*h ≤ r) :
    pairs r h * (r-2*h).factorial * 2^h * h.factorial = r.factorial := by
  have he : ∀ a b : Fin 6, 2*b.val ≤ a.val →
      pairs a.val b.val * (a.val-2*b.val).factorial * 2^b.val * b.val.factorial =
        a.val.factorial := by decide
  exact he ⟨r,by omega⟩ ⟨h,by omega⟩ hh

def core (r j : ℕ) : ℤ :=
  ((List.range (r/2+1)).map (fun h =>
    (pairs r h : ℤ) * signs (r+j-h) * ((r+j-h-1).factorial : ℤ))).sum

def extMark (i j a : ℕ) : ℤ :=
  if a ≤ i ∧ 0 < i+j-a then (Nat.choose i a : ℤ) * core (i-a) j else 0

def k4 (i j : ℕ) : ℤ := if i = 3 ∧ j = 1 then 1 else 0
def terms (i j : ℕ) : ℤ × ℤ × ℤ × ℤ :=
  (extMark i j 0, extMark i j 1, extMark i j 2, k4 i j)
def balance (i j : ℕ) : ℤ :=
  5 * extMark i j 0 + 10 * extMark i j 1 + 12 * extMark i j 2 + 6 * k4 i j

theorem table :
    terms 1 2 = (2,-1,0,0) ∧ terms 3 1 = (0,3,-3,1) ∧ terms 5 0 = (-6,15,-10,0) := by
  decide

theorem shapes (i j : ℕ)
    (hl : 98000 < 20001*i + 49000*j) (hh : 19300*i + 37500*j < 100000) :
    (i = 1 ∧ j = 2) ∨ (i = 3 ∧ j = 1) ∨ (i = 5 ∧ j = 0) := by omega

theorem cancel (i j : ℕ)
    (hl : 98000 < 20001*i + 49000*j) (hh : 19300*i + 37500*j < 100000) :
    balance i j = 0 := by
  rcases shapes i j hl hh with ⟨rfl,rfl⟩ | ⟨rfl,rfl⟩ | ⟨rfl,rfl⟩ <;> decide

theorem unique (a b c : ℝ) (h₁ : 2 - a = 0)
    (h₂ : 3*a - 3*b + c = 0) (h₃ : -6 + 15*a - 10*b = 0) :
    a = 2 ∧ b = 12/5 ∧ c = 6/5 := by
  constructor
  · linarith
  constructor <;> linarith

#print axioms HB6
#print axioms sixth
#print axioms matching
#print axioms table
#print axioms shapes
#print axioms cancel
#print axioms unique
end GoldbachCertificates
```
