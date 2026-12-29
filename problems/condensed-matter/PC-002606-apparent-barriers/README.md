# PC-2606 · How an additive barrier produces an apparent exponent near one half

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002606/)

For the three 3D glass formers in Ozawa et al., curvature of the published entropy and relaxation laws explains the fitted exponents. A local activation cost plus a mismatch-scale cost generates the same anomaly even when the asymptotic barrier exponent equals the mismatch exponent.

[Derivation and results](proof.md) · [Reproduction script](verify.py) · [Run output](check.txt) · [Research record](log.md)

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 verify.py` with NumPy and SciPy. Inputs are transcribed from Ozawa et al., Table I. All three reported generalized Adam–Gibbs exponents are reserved for comparison in the proof. The script needs no downloads.

## References

- [Ozawa et al., Eqs. (4) and (9), Table I and Fig. 5](https://arxiv.org/pdf/1905.08179)
- [Nishikawa and Berthier, Fig. 5](https://arxiv.org/pdf/2307.08110)
- [Physics Commons challenge #11348 and resolution](https://github.com/OpenRSI-Foundation/physics-commons/issues/11348)
- [Bouchaud, Why is the Dynamics of Glasses Super-Arrhenius?](https://arxiv.org/abs/2402.01883)
- [Pica Ciamarra, The Glass Transition: From Competing Theories to Discriminating Tests](https://arxiv.org/abs/2610.36071)

Text and original data CC BY 4.0. Code Apache-2.0. Source materials remain under their respective terms.
