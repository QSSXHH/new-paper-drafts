# Ancillary files: Goldbach problem for automatic sequences II: Chen's theorem (main text and supplement)

The main text and the Supplement contain numerical sections (e.g. the value Phi_2 = 0.0494 of the sieve bracket, the (Fc) certificates for examples, the numerics of Supplement S16). The source names the files below in internal notes; the PDF does not print file names. The nature of each file must be confirmed by the authors: the sieve-constant computation (s38_phi2_check.py) and the (Fc) certificates for named examples are explicit numerical inputs; the rest is evidence.

Environment: Python 3 (the re-runs listed at the end used CPython 3.14), standard library only unless stated; run each script with `python -I <script>` from this folder. "proof" = the computation is part of a proof in the paper; "evidence" = numerical evidence or a consistency check, not used in any proof; "module" = helper imported by another script.

Third-party packages needed by some scripts: numpy, scipy.

## `s38_phi2_check.py`

- Nature: **proof**
- Supports: the bracket Phi_2 = +0.0494 (Section 4, Numerics; Supplement)
- Cited in the paper: not by file name (see "Supports").
- Run: `python -I s38_phi2_check.py` (seconds)
- Size: 2859 bytes
- md5: `581e9448a4637a75bc27e1b921e7b3be`

## `fc_examples.py`

- Nature: **proof**
- Supports: Supplement S7.1/S9: (Fc) certificates for the named examples
- Cited in the paper: not by file name (see "Supports").
- Size: 1121 bytes
- md5: `c03df716c0459bb9d295813dcbeb25f2`

## `cert_1111.py`

- Nature: **proof**
- Supports: Supplement: a block certificate (Lemma S9.4)
- Cited in the paper: not by file name (see "Supports").
- Size: 373 bytes
- md5: `db91abf9e551a0f682a976db7dfaa685`

## `periodic_bounds.py`

- Nature: **evidence**
- Supports: Supplement S7.3: periodic-point bounds (Table S6)
- Cited in the paper: not by file name (see "Supports").
- Size: 447 bytes
- md5: `11e79530a79578703a098aa4e8b9071b`

## `pattern_fourier.py`

- Nature: **evidence**
- Supports: Supplement: Fourier masses of patterns
- Cited in the paper: not by file name (see "Supports").
- Size: 2508 bytes
- md5: `9ceafafd75cb44b59bca4a6420ec0d45`

## `thmE_all_numerics.py`

- Nature: **evidence**
- Supports: Supplement S8: numerics for Theorem E
- Cited in the paper: not by file name (see "Supports").
- Size: 3231 bytes
- md5: `fa68c63c6cb91bff0081267aabc49a0b`

## `v9_ea_check.py`

- Nature: **evidence**
- Supports: Supplement: independent check of a table
- Cited in the paper: not by file name (see "Supports").
- Size: 2947 bytes
- md5: `00ed16b3831e4967d9fdbcd0059799e4`

## `v8_GE_checks.py`

- Nature: **evidence**
- Supports: checks for the block-q route
- Cited in the paper: not by file name (see "Supports").
- Size: 7236 bytes
- md5: `b0fa0cbd97050c6d678a79f1d8be1c24`

## `v8_degen_checks.log`

- Nature: **evidence**
- Supports: degeneracy checks
- Cited in the paper: not by file name (see "Supports").
- Size: 12789 bytes
- md5: `524b3c5da1a193bbb7c9385907eac472`

## `v8_p2_numerics.py`

- Nature: **evidence**
- Supports: numerics for the well-factorable P2 step
- Cited in the paper: not by file name (see "Supports").
- Size: 5060 bytes
- md5: `718364388aa76fc6912554c975e46d27`

## `lemmaX_audit.txt`

- Nature: **evidence**
- Supports: audit notes of Lemma X
- Cited in the paper: not by file name (see "Supports").
- Size: 8340 bytes
- md5: `128f1f2a49f031a90f208816f63d4a11`

## `dls_numerics.log`

- Nature: **evidence**
- Supports: numerics of the digital large sieve
- Cited in the paper: not by file name (see "Supports").
- Size: 6333 bytes
- md5: `1b93277515a80527a23f5d586704d29f`

## `nonabelian_checks.log`

- Nature: **evidence**
- Supports: checks of the non-abelian examples
- Cited in the paper: not by file name (see "Supports").
- Size: 3982 bytes
- md5: `cc2a777091b0f8b9767337ed36e742e9`

## `v8_both_sides.log`

- Nature: **evidence**
- Supports: numerics, conditions on both sides
- Cited in the paper: not by file name (see "Supports").
- Size: 3337 bytes
- md5: `416d6d6ae320d5b970e3bd68cebab93a`

## `v8_chen_local.log`

- Nature: **evidence**
- Supports: local counts
- Cited in the paper: not by file name (see "Supports").
- Size: 2573 bytes
- md5: `c27f5de52bc9a34c799043b5c999cdb9`

## `v8_chen_nat.log`

- Nature: **evidence**
- Supports: counts along natural ranges
- Cited in the paper: not by file name (see "Supports").
- Size: 10109 bytes
- md5: `6b0c771f9be0cd3946ddb55a72b3d5a6`

## `v8_ninf.log`

- Nature: **evidence**
- Supports: numerics
- Cited in the paper: not by file name (see "Supports").
- Size: 6850 bytes
- md5: `ebebefbc14af9496a449a9fb06c60fce`

## `v8_ninf_random.log`

- Nature: **evidence**
- Supports: numerics (random examples)
- Cited in the paper: not by file name (see "Supports").
- Size: 636 bytes
- md5: `0d11a4b86eee371d5dee3c53e77a3fcd`

## `bg_density.log`

- Nature: **evidence**
- Supports: densities (bounded gaps remark)
- Cited in the paper: not by file name (see "Supports").
- Size: 1757 bytes
- md5: `ea5257d29f12145d64d13744a81afb2d`

## `fc_tools.py`

- Nature: **module**
- Supports: helper imported by fc_examples.py, cert_1111.py, periodic_bounds.py
- Cited in the paper: not by file name (see "Supports").
- Size: 2753 bytes
- md5: `9732ab59571ea218496757c46bdfbc0c`

## Re-run on 2026-11-30

No script was re-run (the scripts need numpy/scipy/mpmath/sympy or a C compiler, or take long).

All other scripts were not re-run.

## Note

The PDF does not cite files by name. The list above was assembled from the file names in the source notes; the authors should confirm which numbers each file supports and add the scripts for the remaining numerical tables of the Supplement (S16).
