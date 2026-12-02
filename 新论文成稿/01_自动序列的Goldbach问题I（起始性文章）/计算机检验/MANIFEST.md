# Ancillary files: Goldbach problem for automatic sequences I (initiating paper)

Appendix B ("Numerical evidence for Conjecture A") and the numerical remarks of Section 2 (Remark 2.2, and Remark 2.8 with its check of Lemma 2.7) are computed by the files below. The example values of Section 4.3 are not covered (see "Not included" at the end). The paper states that this evidence is not used in the proofs; Section 5.8 states that no step of the proof of Theorem B uses a computer.

Environment: Python 3 (the re-runs listed at the end used CPython 3.14), standard library only unless stated; run each script with `python -I <script>` from this folder. "proof" = the computation is part of a proof in the paper; "evidence" = numerical evidence or a consistency check, not used in any proof; "module" = helper imported by another script.

## `numA.py`

- Nature: **evidence**
- Supports: Appendix B: the counts r_{c,c'}(N) and the local counts I_2, I_W (integer arithmetic, Kronecker substitution + number-theoretic transform)
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I numA.py (see header for arguments)` (hours for 1e8)
- Size: 21123 bytes
- md5: `794a823d1b333ac65f824a3867e18ef2`

## `conv.py`

- Nature: **module**
- Supports: helper of numA.py (exact convolutions)
- Cited in the paper: not by file name (see "Supports").
- Size: 3219 bytes
- md5: `7a5ba26317811c49dd38944b5f8693cc`

## `digits.py`

- Nature: **module**
- Supports: helper of numA.py (digital functions t, rs, s_q, Zeckendorf, missing digit)
- Cited in the paper: not by file name (see "Supports").
- Size: 3264 bytes
- md5: `4510d62d9e7fce1cc8eca28867703463`

## `zero_stats.py`

- Nature: **evidence**
- Supports: Appendix B: statistics of the zeros of the local count (tables of zeros)
- Cited in the paper: not by file name (see "Supports").
- Size: 4849 bytes
- md5: `ca643769f722e9fc81f498a8144d18d3`

## `analyze_md.py`

- Nature: **evidence**
- Supports: Appendix B and Remark 2.8: analysis of the missing-digit pairs
- Cited in the paper: not by file name (see "Supports").
- Size: 6557 bytes
- md5: `0986b26bf58ac0d3e103f290246c5598`

## `analyze_zz.py`

- Nature: **evidence**
- Supports: Appendix B: analysis of the Zeckendorf pair
- Cited in the paper: not by file name (see "Supports").
- Size: 1366 bytes
- md5: `7a4fb5b38f8bdaabf7aba2bf6e641b9e`

## `check_md1_family.py`

- Nature: **evidence**
- Supports: Remark 2.8: numerical check of Lemma 2.7 (proved in Appendix B.1)
- Cited in the paper: not by file name (see "Supports").
- Size: 2063 bytes
- md5: `486eb68b8b91979d98174d38396dd3b0`

## `make_tex.py`

- Nature: **module**
- Supports: generates the tables of Appendix B from the JSON outputs
- Cited in the paper: not by file name (see "Supports").
- Size: 29508 bytes
- md5: `0f1b075bbeba9f436739cc83d6e55e10`

## `numA_1e07.log`

- Nature: **evidence**
- Supports: log of the run to 1e7 (Appendix B tables)
- Cited in the paper: not by file name (see "Supports").
- Size: 36792 bytes
- md5: `297fc1cfcdc8e78c9756f1bcb270351f`

## `numA_1e08_md.log`

- Nature: **evidence**
- Supports: log of the missing-digit run to 1e8
- Cited in the paper: not by file name (see "Supports").
- Size: 4492 bytes
- md5: `b1c7a5d665b617d2faef4f0ceefd7406`

## `numA_1e08_mdrv.log`

- Nature: **evidence**
- Supports: log of the missing-digit (reversed) run to 1e8
- Cited in the paper: not by file name (see "Supports").
- Size: 5319 bytes
- md5: `bdfff0daa857f812c1370bd186e6a2d1`

## `numA_1e08_tm.log`

- Nature: **evidence**
- Supports: log of the Thue-Morse run to 1e8
- Cited in the paper: not by file name (see "Supports").
- Size: 14783 bytes
- md5: `962443c47af133aaa694ae1c401e909e`

## `zero_stats_1e7.log`

- Nature: **evidence**
- Supports: log of zero_stats.py
- Cited in the paper: not by file name (see "Supports").
- Size: 2608 bytes
- md5: `c7ebdfd978379943817aa83a5d3ceb68`

## `zero_stats_1e7_MD1.log`

- Nature: **evidence**
- Supports: log of zero_stats.py (missing digit, family MD1)
- Cited in the paper: not by file name (see "Supports").
- Size: 312 bytes
- md5: `d4fd804f3e06f3070e872b77a650aac0`

## `numA_1e07.json`

- Nature: **evidence**
- Supports: raw output of numA.py to 1e7
- Cited in the paper: not by file name (see "Supports").
- Size: 742776 bytes
- md5: `6a981cec4dc4948cd2b99e76dfc7712b`

## `numA_1e08_md.json`

- Nature: **evidence**
- Supports: raw output (missing digit, 1e8)
- Cited in the paper: not by file name (see "Supports").
- Size: 107931 bytes
- md5: `61a2602e7592a6531efe78f102ff3441`

## `numA_1e08_mdrv.json`

- Nature: **evidence**
- Supports: raw output (missing digit reversed, 1e8)
- Cited in the paper: not by file name (see "Supports").
- Size: 110574 bytes
- md5: `17b915b0dd79b67ebea589cb1ba251e7`

## `numA_1e08_tm.json`

- Nature: **evidence**
- Supports: raw output (Thue-Morse, 1e8)
- Cited in the paper: not by file name (see "Supports").
- Size: 126374 bytes
- md5: `585a91c584c4d92317e1053eddc43fdc`

## `md_summary_1e07_MD1.json`

- Nature: **evidence**
- Supports: summary used in Remark 2.8
- Cited in the paper: not by file name (see "Supports").
- Size: 2243 bytes
- md5: `75614337a407d1e4a97ebcd452510539`

## `md_summary_1e07_MD2.json`

- Nature: **evidence**
- Supports: summary used in Remark 2.8
- Cited in the paper: not by file name (see "Supports").
- Size: 1927 bytes
- md5: `9455f5dc1feeec030d33e21019170451`

## `md_summary_1e08_MD1.json`

- Nature: **evidence**
- Supports: summary used in Remark 2.8
- Cited in the paper: not by file name (see "Supports").
- Size: 2744 bytes
- md5: `7fdb332c81795212042571a7524012bc`

## `md_summary_1e08_MD2.json`

- Nature: **evidence**
- Supports: summary used in Remark 2.8
- Cited in the paper: not by file name (see "Supports").
- Size: 2396 bytes
- md5: `80a1b0cbe1092005b62fe3f1ed8c5000`

## `md1_family_1e07.json`

- Nature: **evidence**
- Supports: output of check_md1_family.py
- Cited in the paper: not by file name (see "Supports").
- Size: 186 bytes
- md5: `7f4baeb1f681b8ed8320c5201330961e`

## `md1_family_1e08.json`

- Nature: **evidence**
- Supports: output of check_md1_family.py
- Cited in the paper: not by file name (see "Supports").
- Size: 189 bytes
- md5: `63ede62611d3874dac9572489f5c7778`

## `zero_stats_1e07.json`

- Nature: **evidence**
- Supports: output of zero_stats.py
- Cited in the paper: not by file name (see "Supports").
- Size: 6122 bytes
- md5: `5fbfff9c40845e87bafd0e5709ff9db3`

## `zero_stats_1e07_MD1.json`

- Nature: **evidence**
- Supports: output of zero_stats.py
- Cited in the paper: not by file name (see "Supports").
- Size: 592 bytes
- md5: `dfc5f5e05b06cccbf75afd38fd38633e`

## `zeros_1e07_MD1_11.txt`

- Nature: **evidence**
- Supports: list of zeros of the local count (MD1, values (1,1))
- Cited in the paper: not by file name (see "Supports").
- Size: 163192 bytes
- md5: `9f7ca1999a9ab840ea398f2c8fcb34df`

## `zeros_1e07_MD2_11.txt`

- Nature: **evidence**
- Supports: list of zeros (MD2, values (1,1))
- Cited in the paper: not by file name (see "Supports").
- Size: 380 bytes
- md5: `111589e0be9e044e0571a25e78f3d627`

## `zeros_1e07_S3S3_00.txt`

- Nature: **evidence**
- Supports: list of zeros (s_3/s_3 mod 2, values (0,0))
- Cited in the paper: not by file name (see "Supports").
- Size: 2262408 bytes
- md5: `569481642cb318fd6376c003f45c4926`

## `cj_newman_check.py`

- Nature: **evidence**
- Supports: Remark 2.2: the fourteen even N in [6.5e5, 1.6e6], shares of the sign pairs with (n(N-n),6)=1 vs odd n (Newman bias)
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I cj_newman_check.py`
- Size: 1280 bytes
- md5: `69e2cd686575eee4d818b1be8465d5a2`

## `cj_newman_check.log`

- Nature: **evidence**
- Supports: log of cj_newman_check.py (Remark 2.2)
- Cited in the paper: not by file name (see "Supports").
- Size: 1372 bytes
- md5: `098f4f50101add65dcd2e9695b368244`

## Re-run on 2026-11-30

Scripts that use only the standard library and have a log of the same name were re-run with `python -I` (CPython 3.14) in a copy of this folder; the output was compared with the log, ignoring timing fields.

- `cj_newman_check.py: re-run on 2026-11-30: matches cj_newman_check.log [5s]`
- `numA.py: needs arguments, not run`
- `zero_stats.py: needs arguments, not run`

All other scripts were not re-run.

## Not included

The example values of Section 4.3 (Theorem A examples: the S3 example, the moduli M = 6, 30, 210, the leading digit in base 3) were computed by exact counting in earlier work on Theorem A; their scripts were not located for this package.
