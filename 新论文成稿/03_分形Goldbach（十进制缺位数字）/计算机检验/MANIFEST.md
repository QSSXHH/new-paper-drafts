# Ancillary files: Every large integer is a prime plus an integer with a missing digit

Appendix A ("Numerical data") reports a coverage computation up to 3e7 and comparisons with Conjecture 1.2. They are not used in the proof (the theorem is for large N; N0 is not computed). Appendix A says the computation was done twice, with a C program and with an independent Python program. Only the C program was located.

Environment: Python 3 (the re-runs listed at the end used CPython 3.14), standard library only unless stated; run each script with `python -I <script>` from this folder. "proof" = the computation is part of a proof in the paper; "evidence" = numerical evidence or a consistency check, not used in any proof; "module" = helper imported by another script.

Third-party packages needed by some scripts: a C compiler (pm_digits.c).

Not located: the independent Python program of Appendix A (coverage of [4, 2e5] allowing m = 0, the third block of Table 1, and A.3). The authors should add it or drop the sentence.

## `pm_digits.c`

- Nature: **evidence**
- Supports: Appendix A.1 (coverage up to 3e7) and A.2, Table 1, first two blocks
- Cited in the paper: not by file name (see "Supports").
- Run: `gcc -O2 -o pm_digits pm_digits.c -lm; ./pm_digits LIM S0 NS (see header)` (minutes)
- Size: 2820 bytes
- md5: `14dd582bee3828442a34c1bdab578fb7`

## `pm_digits_3e7.log`

- Nature: **evidence**
- Supports: log of the coverage run to 3e7 (A.1)
- Cited in the paper: not by file name (see "Supports").
- Size: 1945 bytes
- md5: `d1d5f1a90ba5e4a383fdd21d08275443`

## `pm_digits.log`

- Nature: **evidence**
- Supports: log of the R(N)/M(N) runs (A.2, Table 1)
- Cited in the paper: not by file name (see "Supports").
- Size: 1951 bytes
- md5: `34f0ceb09945c97f8d85f71aacc7547b`

## Re-run on 2026-11-30

No script was re-run (the scripts need numpy/scipy/mpmath/sympy or a C compiler, or take long).

All other scripts were not re-run.
