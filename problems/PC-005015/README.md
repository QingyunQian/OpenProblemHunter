# PC-5015 · Detecting physical tachyons from the heavy projected spectrum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5015) · [Proof and criteria](proof.md) · [Development record](trace/log.md)

**Result.** In the negative-weight finite-character setting, two projected spectra whose differences grow more slowly than $\exp(\epsilon\sqrt n)$ for every $\epsilon>0$ must coincide even at the polar levels. This includes the coefficientwise quadratic level-matched closed contribution together with the linear Klein trace. Hence the high data determine the answer even though leading channel averages can fail. With a known library, the test evaluates finite linear combinations of heavy multiplicities above any chosen cutoff. In a second approach one extra oscillator parity suffices for an explicit heavy-only inversion without modular assumptions when the indicated free transverse direction exists.

Section 1 states the hypotheses. Sections 2–4 prove the rigidity theorem. Section 5 gives the finite procedure and a 0′B example. Section 6 gives the alternative two-bin observation. The tested property is absence of physical negative mass squared at tree level. It is insensitive to massless tadpoles as a stability diagnostic. The asymptotic result requires more data than a leading growth exponent.

## Verification

Run on a CPU using Python 3.12 with mpmath 1.3.0.

~~~sh
python3 check.py
python3 projected.py
~~~

[check.py](check.py) · [Recorded output](check_output.txt). The half-integral type 0 tower is generated from its oscillator product. Three pairs of heavy indices recover the closed counts zero and one for the two signs and the open counts zero, 66 and 136 for three brane choices. There are 153 tests with the low data withheld from the inversion. A separate floating-point diagnostic checks the all-index contour expansion of the reciprocal discriminant at negative, zero and positive indices. Its displayed bound estimates the omitted denominators, excluding floating-point error.

[projected.py](projected.py) · [Recorded output](projected.txt). This independent integer check directly enumerates the exchange orbits of closed oscillator configurations and uses open oscillator occupation counts under both projection signs. It compares their traces against the theta identity and recovers the first six entries from higher observations. Neither script is a proof of the general theorem. There is no official checker for this problem.

AI assistance was used for searching, deriving and checking the results, writing the programs and preparing the manuscript. Text and data are CC BY 4.0. Code is Apache-2.0.
