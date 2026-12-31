# PC-91583 · Three consecutive rows rule out a Gaussian stabilizer at every mode count

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do equally spaced phases give a maximal Gaussian orbit for a two-photon cutoff?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091583/)

**Full solution**

Yes. After a passive change of modes the linear coefficient vector is all ones and the quadratic coefficient matrix has entries $q_{\min(i,j)}$ off its diagonal and $\sqrt2 q_i$ on the diagonal. Any surviving passive generator would give a nonzero Takagi vector orthogonal to the linear term. Its first nonzero coordinate forces two incompatible conditions within the next two rows. Hence the full ket orbit has dimension $2m^2+3m+1$.

This answers the stated cutoff-two Gaussian question. The argument actually permits arbitrary unimodular phases in the reduced matrix with consecutive phases distinct. No projection of the generators to a finite photon sector is used.

## Reproduction

Run python3 verify.py using the Python standard library. The proof holds at every mode count. The script independently sorts Fock words, checks the reduced exponents and tests the span of successive antilinear iterates by exact reductions of cyclotomic integers to finite fields.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091583/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15755)

Eliott Z. Mamon, [Orbit dimensions in linear and Gaussian quantum optics](https://arxiv.org/pdf/2506.07995), Appendix J, Eq. (J29) and Conjecture J1. The present result concerns the Gaussian ket case in the question.
