# Ancillary files

Paper: *Primes with automatic conditions: powers of two and Piatetski-Shapiro sequences*. Section, lemma and theorem numbers refer to the paper, which lists these files in Appendix A ("Ancillary files") under the names below.

"proof" = the file computes an explicit constant of a theorem; "check" = a numerical check of a constant that is also derived in the text or taken from the literature; "evidence" = a numerical illustration on which no proof depends.

Environment: Python 3, standard library, except ps_probe.py (numpy). Run each script with `python -I <script>` from this folder; the commands that produced the logs are given below.

## `linnik_K.py`

- Nature: **proof**
- Supports: Theorem 1.1, proof in Section 5: the smallest K with K > 2 + log R/log(1/lambda), lambda = 1 - 5.681e-5: 61608 (c_I = 10.93), 49408 (e1 = -e2), 58885 (c_I = 9.363); hence K = 62000 and K = 49500 are admissible
- Run: `python -I linnik_K.py > linnik_K.log`
- Size: 1282 bytes
- md5: `78c5e719e469775ca899ba002b89cd9b`

## `linnik_K.log`

- Nature: **proof**
- Supports: output of linnik_K.py
- Size: 480 bytes
- md5: `26152e33f5c48e98754169c0c013e954`

## `linnik_R0.py`

- Nature: **check**
- Supports: input (I2), Section 4: C0 = 0.660162, C0 R0 = 1.27847 (truncated sums, p <= 2e6, d <= 6e4; the literature value is 1.27844), c_I = 9.3630 (sieve constant 3.3907) and 10.9209 (sieve constant 4)
- Run: `python -I linnik_R0.py > linnik_R0.log`
- Size: 1370 bytes
- md5: `f6a2b347a46837feca45c6f08da3d0b4`

## `linnik_R0.log`

- Nature: **check**
- Supports: output of linnik_R0.py
- Size: 252 bytes
- md5: `e0606b11e9d90eff606baafe1c810b92`

## `linnik_measure.py`

- Nature: **evidence**
- Supports: Lemma 3.1 (large values of G): Monte Carlo at L = 22, lambda = 0.6, 0.7, 0.8; the bound holds with room (remark after Lemma 3.1)
- Run: `python -I linnik_measure.py > linnik_measure.log`
- Size: 1061 bytes
- md5: `fa8fcf07db607dc1fac630d02832a332`

## `linnik_measure.log`

- Nature: **evidence**
- Supports: output of linnik_measure.py
- Size: 447 bytes
- md5: `17d5c314cd7277f03636ede5a9f3b92e`

## `linnik_K_table.py`

- Nature: **evidence**
- Supports: Section 16.1, the table of K against sigma (c_I = 9.363)
- Run: `python -I linnik_K_table.py > linnik_K_table.log`
- Size: 1275 bytes
- md5: `50f740fdbe41fa5e621be26420112cef`

## `linnik_K_table.log`

- Nature: **evidence**
- Supports: output of linnik_K_table.py (contains also the row sigma = 0.05 and sigma = 0.2, not printed)
- Size: 1990 bytes
- md5: `d557597ff563cb96a9cec3ec5f5e6079`

## `tm_rigid.py`

- Nature: **evidence**
- Supports: Section 16.2, "The rigid case": shares of the sign classes at N = 2^20 and N - 2^k
- Run: `python -I tm_rigid.py 20 > tm_rigid_M20.log`
- Size: 1846 bytes
- md5: `fda8db8e9deba9673f84e71e377cd054`

## `tm_rigid_M20.log`

- Nature: **evidence**
- Supports: output of tm_rigid.py 20
- Size: 1392 bytes
- md5: `4de7eeff0daa955bca445d4da6799e3f`

## `tm_cross_decay.py`

- Nature: **evidence**
- Supports: Section 16.2, "Decay of the cross term": c_K(N) for K <= 3
- Run: `python -I tm_cross_decay.py 20 > tm_cross_decay_M20.log; python -I tm_cross_decay.py 18 > tm_cross_decay_M18.log`
- Size: 1563 bytes
- md5: `b16c9557be1c4d956c6b8fe644ad52fe`

## `tm_cross_decay_M20.log`

- Nature: **evidence**
- Supports: output of tm_cross_decay.py 20 (the table of Section 16.2)
- Size: 409 bytes
- md5: `1ceea79a70b9aec094ddd43db1a4f26c`

## `tm_cross_decay_M18.log`

- Nature: **evidence**
- Supports: output of tm_cross_decay.py 18
- Size: 409 bytes
- md5: `ae506f0351904f2b72b07e139e6746d1`

## `ps_constants.py`

- Nature: **check**
- Supports: Section 10 (Lemmas 10.2-10.3: the pair bound 16/(3 sqrt 3) < 2^1.6227, the interval constants 9.30 and 9.66, the identities of the Rudin--Shapiro lemma, random-interval maxima) and the exponent inequality in the proof of Lemma 12.2 for eps in {1/4, 0.1, 0.04, 0.01}
- Run: `python -I ps_constants.py > ps_constants.log`
- Size: 3053 bytes
- md5: `2bdee36b3f797fe4e59adfbe312f9aa3`

## `ps_constants.log`

- Nature: **check**
- Supports: output of ps_constants.py ("ALL OK")
- Size: 591 bytes
- md5: `dc9aac1a4e06c38309fcdb3a319d5ae5`

## `ps_probe.py`

- Nature: **evidence**
- Supports: Section 16.4: the ratio sum t(p)/pi_c(x) over Piatetski-Shapiro primes p <= 1e9 for six values of c
- Run: `python -I ps_probe.py 1e9 > ps_probe_1e9.log  (needs numpy; about 1 GB of memory, 30 s)`
- Size: 3208 bytes
- md5: `0e308652c6c68c0b9edbc7a50454a670`

## `ps_probe_1e9.log`

- Nature: **evidence**
- Supports: output of ps_probe.py 1e9
- Size: 1077 bytes
- md5: `53db4500cdc76fabc338b8cf62cf5513`
