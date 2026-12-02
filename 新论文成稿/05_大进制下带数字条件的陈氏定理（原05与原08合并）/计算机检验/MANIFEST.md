# Ancillary files: Chen's theorem with digital conditions in large bases

This package belongs to the merged paper (new no. 05; it replaces the former papers 05 and 08). Page numbers refer to the submission version, chen_digital_conditions_large_bases_v1.0.1_submit.pdf (76 pages). The paper lists these files in Appendix C ("Ancillary files"), and the names printed there are the names below.

"proof" files carry an explicit constant of a theorem: the thresholds b0 (Appendix A, Tables 3 and 4; Table 2 for forbidden blocks) and Chen's bracket (Table 1, the factor 0.33 in Theorems 1.1, 1.7, 1.4 and 1.10). "evidence" files are the numerical checks of Appendix C; no proof depends on them. "module" = helper imported by other scripts.

Changes against the two former packages: the author prefix v8_ is removed (b0.py, b0.log); cg_numerics.py/.log are renamed bracket_numerics.py/.log and cg_v2_checks.log is renamed twosided_checks.log (internal draft names); the scripts of the two-sided numerics are put back in the folder scripts/ of their original layout, and the module scripts/ntt.py and the data files zeroD_*.txt, which those scripts import or read but which were missing from the package of 08, are added. The script that computes Chen's bracket, which the manifest of 08 listed as "not located", is bracket_numerics.py. In v1.0.1 the five files numerics_*.txt lose the suffixes _t39, _t40, _t41 (internal task numbers), and the five scripts in scripts/ that write them are changed only in the name of the output file; no other file changed.

Environment: Python 3, standard library unless stated (numpy for the scripts marked so, mpmath for b0_iv.py); run each script with `python -I <script>` from this folder (the scripts in scripts/ write their output to this folder).

## `b0.py`

- Nature: **proof**
- Supports: Appendix A, Table 3: the thresholds b0 for one summand (log10 b0 = 1.852e4 for Theorem 1.1)
- Cited in the paper:
  - p.69: "...with Cb = 1 + 3/ log b [16, Lemmas 9.1, 9.3]. Then b = log(log b+3)+O(1/b) . Solving b = /2 (script b0.py, log b0.log) gives Table 3. Here log b Cb = C1(b) of Section 2, and b - b = log b / log b = O(1/(b..."
  - p.72: "...y files, listed with their md5 sums in MANIFEST.md. The thresholds b0 of Appendix A are computed by b0.py and b0 two.py, and checked in interval arithmetic by b0 iv.py; Table 2 by fb numerics.py; Table 1 a..."
- Run: `python -I b0.py > b0.log`
- Former package: 05: v8_b0.py (author prefix removed)
- Size: 1091 bytes
- md5: `4139b5e592f90ff29d6d6d4900db4c4f`

## `b0.log`

- Nature: **proof**
- Supports: output of b0.py
- Cited in the paper:
  - p.69: "...+ 3/ log b [16, Lemmas 9.1, 9.3]. Then b = log(log b+3)+O(1/b) . Solving b = /2 (script b0.py, log b0.log) gives Table 3. Here log b Cb = C1(b) of Section 2, and b - b = log b / log b = O(1/(b log b)), so..."
- Former package: 05: v8_b0.log
- Size: 610 bytes
- md5: `f52c8cb2ab70f8e10156b2e77f949472`

## `b0_iv.py`

- Nature: **proof**
- Supports: independent check of b0 in interval arithmetic (Appendix A)
- Cited in the paper:
  - p.72: "...esholds b0 of Appendix A are computed by b0.py and b0 two.py, and checked in interval arithmetic by b0 iv.py; Table 2 by fb numerics.py; Table 1 and the numerical remark after Lemma 6.6 by bracket numerics.py..."
- Run: `python -I b0_iv.py (needs mpmath)`
- Former package: 05: b0_iv.py
- Size: 961 bytes
- md5: `4d4056bb3d37cfdf48687469503310ea`

## `b0_two.py`

- Nature: **proof**
- Supports: Appendix A, Table 4: b0 for alpha'_b, alpha*_b, 2alpha'_b, alpha^md_b (Theorems 1.4, 1.10); reproduces Table 3
- Cited in the paper:
  - p.69: "...> b0. The values were computed by bisection in 60-digit decimal arithmetic, with y = log b (script b0 two.py, log b0 two.log); the rows for b reproduce Table 3. 69..."
  - p.72: "...isted with their md5 sums in MANIFEST.md. The thresholds b0 of Appendix A are computed by b0.py and b0 two.py, and checked in interval arithmetic by b0 iv.py; Table 2 by fb numerics.py; Table 1 and the numeric..."
- Run: `python -I b0_two.py > b0_two.log`
- Former package: 08: b0_two.py
- Size: 1728 bytes
- md5: `7e8bee9e6a6e0fa01a565f55d04b3b3f`

## `b0_two.log`

- Nature: **proof**
- Supports: output of b0_two.py
- Cited in the paper:
  - p.69: "...es were computed by bisection in 60-digit decimal arithmetic, with y = log b (script b0 two.py, log b0 two.log); the rows for b reproduce Table 3. 69..."
- Former package: 08: b0_two.log
- Size: 1742 bytes
- md5: `3f142f0f2fb037b204a997dbfca71886`

## `fb_numerics.py`

- Nature: **proof**
- Supports: Section 5, Table 2: log10 b0(W) for forbidden blocks; the random-digit-set bounds of Remark 5.10
- Cited in the paper:
  - p.72: "...x A are computed by b0.py and b0 two.py, and checked in interval arithmetic by b0 iv.py; Table 2 by fb numerics.py; Table 1 and the numerical remark after Lemma 6.6 by bracket numerics.py. The checks of this ap- pe..."
- Run: `python -I fb_numerics.py`
- Former package: 05: fb_numerics.py
- Size: 9501 bytes
- md5: `6f9e73328683590059c8665694ab89d3`

## `fb_numerics.log`

- Nature: **proof**
- Supports: output of fb_numerics.py
- Cited in the paper: not by file name (see "Supports").
- Former package: 05: fb_numerics.log
- Size: 4237 bytes
- md5: `1d51537820438dad6b3891a5525fda92`

## `bracket_numerics.py`

- Nature: **proof**
- Supports: Section 3.6, Table 1 (Chen's bracket, the constant 0.33 of Theorems 1.1, 1.7, 1.4, 1.10); Appendix B; the numerical remark after Lemma 6.6; the one-digit constant of Lemma 2.1
- Cited in the paper:
  - p.71: "...)N/ log2 N in the simplest form of Chen's inequality [9, Ch. 11]. The computation is in the script bracket numerics.py (log bracket numerics.log). 71..."
  - p.72: "...thmetic by b0 iv.py; Table 2 by fb numerics.py; Table 1 and the numerical remark after Lemma 6.6 by bracket numerics.py. The checks of this ap- pendix use the scripts in the folder scripts (automaton.py, ntt.py, counts...."
- Run: `python -I bracket_numerics.py (writes bracket_numerics.log)`
- Former package: 05: cg_numerics.py (renamed; the script names its log after itself)
- Size: 4458 bytes
- md5: `010c41bffb5af55637bdf3cbce7424a8`

## `bracket_numerics.log`

- Nature: **proof**
- Supports: output of bracket_numerics.py
- Cited in the paper:
  - p.71: "...st form of Chen's inequality [9, Ch. 11]. The computation is in the script bracket numerics.py (log bracket numerics.log). 71..."
- Former package: 05: cg_numerics.log
- Size: 3460 bytes
- md5: `678d8dd7f9e949b1e23dd363bf06623f`

## `scripts/automaton.py`

- Nature: **module**
- Supports: the borrow automaton of Section 9; imported by the scripts in scripts/
- Cited in the paper:
  - p.72: "...ma 6.6 by bracket numerics.py. The checks of this ap- pendix use the scripts in the folder scripts (automaton.py, ntt.py, counts.py, analysis2.py, dichotomy check.py, primes vs model.py, missingdigit check.py, lt..."
- Former package: 08: automaton.py (moved back to scripts/, its place in the original layout)
- Size: 4818 bytes
- md5: `85a17b468eccde45ecaf8b74bcfb588c`

## `scripts/ntt.py`

- Nature: **module**
- Supports: exact convolution by the number-theoretic transform modulo 998244353; imported by counts.py, analysis2.py, missingdigit_check.py
- Cited in the paper:
  - p.72: "...ket numerics.py. The checks of this ap- pendix use the scripts in the folder scripts (automaton.py, ntt.py, counts.py, analysis2.py, dichotomy check.py, primes vs model.py, missingdigit check.py, ltop check..."
- Run: `python -I scripts/ntt.py (self-test)`
- Former package: not in the package of 08; added from the original layout
- Size: 2527 bytes
- md5: `1698e130c0a75e5b492cc6fc01dcf5a3`

## `scripts/counts.py`

- Nature: **evidence**
- Supports: Appendix C: the counts D(N;a,a') and the prime counts; writes numerics_counts.txt and zeroD_*.txt
- Cited in the paper:
  - p.72: "...rics.py. The checks of this ap- pendix use the scripts in the folder scripts (automaton.py, ntt.py, counts.py, analysis2.py, dichotomy check.py, primes vs model.py, missingdigit check.py, ltop check.py), which..."
- Run: `python -I scripts/counts.py (numpy; minutes)`
- Former package: 08: scripts/counts.py (v1.0.1: only the name of its output file changed)
- Size: 6099 bytes
- md5: `1ea2c370d76d956e475437e6a0f51319`

## `scripts/analysis2.py`

- Nature: **evidence**
- Supports: Appendix C: analysis of the zero counts; reads zeroD_b7_m5.txt; writes numerics_analysis.txt
- Cited in the paper:
  - p.72: "...e checks of this ap- pendix use the scripts in the folder scripts (automaton.py, ntt.py, counts.py, analysis2.py, dichotomy check.py, primes vs model.py, missingdigit check.py, ltop check.py), which write their o..."
- Run: `python -I scripts/analysis2.py (numpy)`
- Former package: 08: scripts/analysis2.py (v1.0.1: only the name of its output file changed)
- Size: 6228 bytes
- md5: `e843bf2236feaa744a00918c202d7685`

## `scripts/dichotomy_check.py`

- Nature: **evidence**
- Supports: Appendix C: the reachable set, the zeros and the dichotomy (Theorems 9.3, 9.4, 9.7); writes numerics_dichotomy.txt
- Cited in the paper:
  - p.72: "...is ap- pendix use the scripts in the folder scripts (automaton.py, ntt.py, counts.py, analysis2.py, dichotomy check.py, primes vs model.py, missingdigit check.py, ltop check.py), which write their output to the files n..."
- Run: `python -I scripts/dichotomy_check.py`
- Former package: 08: scripts/dichotomy_check.py (v1.0.1: only the name of its output file changed)
- Size: 10001 bytes
- md5: `1cda71627aa88d2bddfc2f5250cb7004`

## `scripts/primes_vs_model.py`

- Nature: **evidence**
- Supports: Appendix C: primes against the cell model; writes numerics_primes.txt
- Cited in the paper:
  - p.72: "...e scripts in the folder scripts (automaton.py, ntt.py, counts.py, analysis2.py, dichotomy check.py, primes vs model.py, missingdigit check.py, ltop check.py), which write their output to the files numerics *.txt, and m..."
- Run: `python -I scripts/primes_vs_model.py (numpy)`
- Former package: 08: scripts/primes_vs_model.py (v1.0.1: only the name of its output file changed)
- Size: 5691 bytes
- md5: `c96d0d2f6d6cc86dcf74bbfde4e32140`

## `scripts/missingdigit_check.py`

- Nature: **evidence**
- Supports: Appendix C, missing digit on both summands; writes numerics_missingdigit.txt
- Cited in the paper:
  - p.72: "...der scripts (automaton.py, ntt.py, counts.py, analysis2.py, dichotomy check.py, primes vs model.py, missingdigit check.py, ltop check.py), which write their output to the files numerics *.txt, and md checks.py and tw chec..."
- Run: `python -I scripts/missingdigit_check.py (numpy)`
- Former package: 08: missingdigit_check.py (moved back to scripts/) (v1.0.1: only the name of its output file changed)
- Size: 6736 bytes
- md5: `59c583981d90e74e8764281da0dbd60c`

## `scripts/ltop_check.py`

- Nature: **evidence**
- Supports: Lemma 9.13(c): the bound for L_top (Appendix C)
- Cited in the paper:
  - p.72: "...py, ntt.py, counts.py, analysis2.py, dichotomy check.py, primes vs model.py, missingdigit check.py, ltop check.py), which write their output to the files numerics *.txt, and md checks.py and tw check.py. C.1 The a..."
- Run: `python -I scripts/ltop_check.py`
- Former package: 08: ltop_check.py (moved back to scripts/)
- Size: 1582 bytes
- md5: `b747184e4e86dfb01317023e41d00fed`

## `numerics_counts.txt`

- Nature: **evidence**
- Supports: output of scripts/counts.py
- Cited in the paper: not by file name (see "Supports").
- Former package: 08 (v1.0.1: renamed from numerics_counts_t39.txt)
- Size: 22637 bytes
- md5: `1051d8df08fcabb6fe3e726e6d58c5ca`

## `numerics_analysis.txt`

- Nature: **evidence**
- Supports: output of scripts/analysis2.py
- Cited in the paper: not by file name (see "Supports").
- Former package: 08 (v1.0.1: renamed from numerics_analysis_t39.txt)
- Size: 13803 bytes
- md5: `351837088a504f6dbc2880f254a05afd`

## `numerics_dichotomy.txt`

- Nature: **evidence**
- Supports: output of scripts/dichotomy_check.py
- Cited in the paper: not by file name (see "Supports").
- Former package: 08 (v1.0.1: renamed from numerics_dichotomy_t40.txt)
- Size: 25760 bytes
- md5: `88a1ae7b3db88b1e50ead30f1a039c2d`

## `numerics_primes.txt`

- Nature: **evidence**
- Supports: output of scripts/primes_vs_model.py
- Cited in the paper: not by file name (see "Supports").
- Former package: 08 (v1.0.1: renamed from numerics_primes_t40.txt)
- Size: 6977 bytes
- md5: `e6d740e696696739660cbb538ef0ad3a`

## `numerics_missingdigit.txt`

- Nature: **evidence**
- Supports: output of scripts/missingdigit_check.py
- Cited in the paper: not by file name (see "Supports").
- Former package: 08 (v1.0.1: renamed from numerics_missingdigit_t41.txt)
- Size: 4048 bytes
- md5: `a05b6c83d30ced49c6c6e402270f6104`

## `zeroD_b5_m3.txt`

- Nature: **evidence**
- Supports: data written by scripts/counts.py
- Cited in the paper: not by file name (see "Supports").
- Former package: not in the package of 08; added from the original layout
- Size: 183 bytes
- md5: `39a24f6af72168c0b9d852ec1b71eddc`

## `zeroD_b7_m4.txt`

- Nature: **evidence**
- Supports: data written by scripts/counts.py
- Cited in the paper: not by file name (see "Supports").
- Former package: not in the package of 08; added
- Size: 57 bytes
- md5: `975c2122998fbac782664fac033c9373`

## `zeroD_b7_m5.txt`

- Nature: **evidence**
- Supports: data written by scripts/counts.py, read by scripts/analysis2.py
- Cited in the paper: not by file name (see "Supports").
- Former package: not in the package of 08; added
- Size: 17445 bytes
- md5: `9c890d2a7645ed4ebb16cf5280bb19c0`

## `md_checks.py`

- Nature: **evidence**
- Supports: independent checks of Section 8 and Section 9.6 (Appendix C)
- Cited in the paper:
  - p.72: "...y, missingdigit check.py, ltop check.py), which write their output to the files numerics *.txt, and md checks.py and tw check.py. C.1 The automaton, the reachable set and the zeros ? For (b, m) = (5, 3), (7, 4),..."
- Run: `python -I md_checks.py > md_checks.log`
- Former package: 08: md_checks.py
- Size: 4139 bytes
- md5: `c34811ed42859e62422f77c806899275`

## `md_checks.log`

- Nature: **evidence**
- Supports: output of md_checks.py
- Cited in the paper: not by file name (see "Supports").
- Former package: 08: md_checks.log
- Size: 2403 bytes
- md5: `f529b02c92afe1759d1fc620ea0fbd2a`

## `tw_check.py`

- Nature: **evidence**
- Supports: independent checks of Section 7.1 (matrix L1 bounds, Lemma 7.3) and of the b0 entry for alpha*_b
- Cited in the paper:
  - p.72: "...heck.py, ltop check.py), which write their output to the files numerics *.txt, and md checks.py and tw check.py. C.1 The automaton, the reachable set and the zeros ? For (b, m) = (5, 3), (7, 4), (7, 5) the count..."
- Run: `python -I tw_check.py > tw_check.log`
- Former package: 08: tw_check.py
- Size: 10241 bytes
- md5: `50ea4477b55688815be0d8ba026d8b72`

## `tw_check.log`

- Nature: **evidence**
- Supports: output of tw_check.py
- Cited in the paper: not by file name (see "Supports").
- Former package: 08: tw_check.log
- Size: 4807 bytes
- md5: `a15d5c0c3c4ccac7db6c2eb1be5231bb`

## `twosided_checks.log`

- Nature: **evidence**
- Supports: checks of the second reading of the two-sided part (Remark 9.8: the smallest non-zero density under rule pp)
- Cited in the paper: not by file name (see "Supports").
- Former package: 08: cg_v2_checks.log (renamed)
- Size: 7408 bytes
- md5: `6924f87676e37d01d297faabb4da69aa`


## Re-run on 2026-11-30

The scripts below were re-run with `python -I` in a copy of this folder; their output was compared with the log of the same name,
ignoring timing fields.

- `b0.py`: matches b0.log [<1 s]
- `b0_two.py`: matches b0_two.log [<1 s]
- `bracket_numerics.py`: the log it writes matches the packaged bracket_numerics.log [3 s]
- `fb_numerics.py`: the log it writes matches the packaged fb_numerics.log [24 s]
- `md_checks.py`: matches md_checks.log [3 s]
- `tw_check.py`: the first 49 lines are identical to tw_check.log; the current script prints 23 further lines (section N2b,
  20 checks, all ok=True), which the packaged log predates [100 s]
- `b0_iv.py`: runs (mpmath); prints the interval enclosures of b0
- `scripts/ntt.py`: self-test ok
- `scripts/ltop_check.py`: 16000 N, 0 violations

The numpy scripts in scripts/ that regenerate the numerics_*.txt files (minutes to hours) were not re-run.
