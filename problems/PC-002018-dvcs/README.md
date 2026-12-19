# PC-2018 · Separating the first two quark D-term coefficients

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2018) · [Derivation](proof.md) · [Numerical table](results.csv) · [Exact design check](spin.log) · [Research record](trace/log.md)

**Answer.** Extra scale coverage alone has no model-independent finite error bar in the leading-logarithmic inverse problem with a free higher tower. For any finite set of scales, arbitrarily prescribed changes of the two low coefficients can be hidden exactly. Even continuous coverage of a bounded scale interval with any positive tolerance cannot give a uniform bound. The construction uses finite Gegenbauer polynomials, works inside the coupled singlet system and can leave any specified finite list of higher coefficients unchanged.

With independent information the answer is positive. We give sharp deterministic uncertainty regions, including the whole higher tower. At one reference scale, a higher-spin measurement can be chosen by minimizing the larger of the two marginal errors. At equal absolute noise scales 0.01 and a specified tail budget 0.1, spin 10 wins over **all** even spins at least four. Its two worst errors are about 0.183 and 0.163, compared with 0.331 and 0.435 for spin 4. The ranking changes with the tail budget. This is an experimental-design calculation. It does not imply that equal errors are achievable at different spins.

The scale-evolution example uses a massless three-flavor leading-log model with the Born subtraction coefficient. The independent-moment identities are at a fixed common scale. Theories beyond this approximation require their own response or a controlled remainder. There is no fit to measured proton data, assumed lattice measurement, determination of the physical pressure, or guarantee that every polynomial deformation occurs in a dynamical proton model.

## Reproduce

Use Python 3.12 with mpmath 1.3.0. The spin check uses the standard library alone.

~~~sh
python3 spin.py
python3 verify.py
cp results.csv baseline.csv
python3 verify.py 90
diff baseline.csv results.csv
~~~

[spin.py](spin.py) compares exact rational bounds. [verify.py](verify.py) constructs the scale response, a continuous near-null example, an exact-node numerical check and the worst-case error ellipses. The last two runs agree at the printed precision. [First run at the final cutoff](run.log) · [Higher precision](repeat.log). No official checking program is listed.

AI assistance was used for search, derivation, numerical work, code, verification and drafting. The trace contains timestamped research tool records with redactions described in the log. Text and data are CC BY 4.0. Code is Apache-2.0.

An [independent check](crosscheck.py) computes the Gegenbauer polynomials from their recurrence and integrates the monomials using exact fractions. It also constructs finite-tail extremizers for both targets. Run python3 crosscheck.py. See [recorded output](crosscheck.log). The final spin script certifies the runner-up as well.

For comparison [PC-2017 #415](https://github.com/OpenRSI-Foundation/physics-commons/issues/415) treats a different inverse problem involving spin-two Compton moments and total variation. Here the unknowns are the two low D-term coefficients and their higher-spin and mixing nuisance coordinates.
