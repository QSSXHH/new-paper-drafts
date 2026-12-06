# 第 13 篇拟 v1.8 · 非交换研究稿冷读交接

冻结记录 2026-12-06 11:09:31 GMT。合稿 17 页，作者 Zihao Shen。第 13 篇现行稿为 v1.7.0，221 页，摘要 B。

[合稿 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/noncommutative_digit_tables_chen_v18_research.pdf>) · [合稿 TeX](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/noncommutative_digit_tables_chen_v18_research.tex>) · [总复算](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/noncommutative_chen_v18_replay.py>) · [现行稿 PDF](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.7.0.pdf>) · [无条件短窗输入](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/b3_two_ends_short_power.tex>)

## 给两位冷读席

1. §§1–3 核对有序右商、模半直积、端点及概率拼接。§7 从同一个真实见证取得严格模类，再调用整数支撑二择。§8 重算实底七单插入及双插入，核清 144 和 288 个标签的实际支持。
2. §§4–5 核对真实两条斜率的底幂拆行、折斜率、移除字的单位化与固定周期四项计数。§6 核对分段局部周期的普通主项，尤其非匹配主弧和无条件短区间输入。附录 A 按当前印刷编号对照。

## 三条结论

- 定理 1 对任意充分大整数目标和固定模成立，说明每个指定色的真整数计数为零或至少 \(cN\)。对应 IV v1.7.0 §4.30 定理 4.145 的非交换推广，闭合问题 6.1(iv) 中的非交换支撑二择。一般目标上可达颜色的显式分类仍开放。
- 引理 5 控制固定数目任意分离的宏观活动段，统一于两条真斜率和线性相位。固定周期情形连同中间互素加步全在 §5。§6 对分段局部周期和实际严格 CRT 类给出普通项，保留原两个 Chen 切换。
- 定理 2 将两股估计接到实际筛权上。偶目标的混合位个数有固定上界，且指定类有 \((x(N-x),WM)=1\) 的真见证时，两向各有 \(\gg N/\log^2N\) 表示。推论 6 给出底七逐色例。任意正比例的非正规插入是下一关。

## 复算及版本对应

从稿件目录执行 `python -X utf8 noncommutative_chen_v18_replay.py`。该脚本核三轮 TeX 和五份原脚本的 SHA-256，再重放所有精确算术。

| 入口 | 本轮结果 |
| --- | --- |
| v258 进位手术 | 两种有序手术各 644，7,768 个标签状态、254 个高尾、16,526 个补偿包 |
| v262 Type I | 23,520 个整商核，1,081 条拆行、54,134 项 |
| v262 Type II | 1,564 条真 CRT 行，20,400 个 floor 恒等式，192 个二次相位配置 |
| v263 多段 Type I | 1,650 个真拆行／折斜率检查，13,824 个 Haar 三元组，底七实支撑 144、288、288、288 |
| v263 多段 Type II 与普通项 | 50 条真 CRT 行、196,830 个锚段相位、1,872 个真借位盒、288 色与 96 个中段平凡纤维 |

复算覆盖有限算术构件。宏观的幂节省、无条件普通主项和筛下界由证明及引用输入给出。

[GPT 整数接口复核](<v263_integration_integer_cold_audit.md>) · [GPT 析数接口复核](<v263_noncommutative_integration_audit.md>)

## 冻结文件的 SHA-256

- [noncommutative_digit_tables_chen_v18_research.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/noncommutative_digit_tables_chen_v18_research.tex>) `eef11d8b79c934747e3bbc59e3c711a880e8c637f366bd61d983f599fae33368`
- [noncommutative_digit_tables_chen_v18_research.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/noncommutative_digit_tables_chen_v18_research.pdf>) `9024da34f0abf19ccccb95f57a7b34e01f889c5b3c8e6bcee61173c2d2ab8ab1`
- [noncommutative_chen_v18_replay.py](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/研究记录/noncommutative_chen_v18_replay.py>) `9ce5bee889e3dc66291508b8c7788220840a70c9b49b1548a19e343b4ea5a2f9`
- [goldbach_automatic_IV_v1.7.0.tex](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.7.0.tex>) `ca9919aac636c3bd73db0fbc156065a3a1615c35ec3974014a74ff04d15ce153`
- [goldbach_automatic_IV_v1.7.0.pdf](<../../新论文成稿/13_自动序列的Goldbach问题IV：两侧条件的陈氏定理/goldbach_automatic_IV_v1.7.0.pdf>) `0c4ae8f9ad9e35a69781c2edfe03c9e85cc26ce601e9c8620adf1ca66e29cf00`

v1.7.0 的正式稿及净稿沿用现有版本。本稿交 Claude 两席独立冷读。正式并入的决定在冷读之后。
