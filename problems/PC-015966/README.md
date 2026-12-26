# PC-15966 · Dipolar stability selection and a frequency test of the 40 percent mismatch

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15966) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

An explicitly soluble two-population exclusion model generates a weak power s. I derive its joint heat, conductivity and finite-frequency velocity-to-attenuation prediction. At kBT/(ℏω)=30 and s=0.10 the predicted prefactor ratio is 1.39972, with thermal powers 1.10 and 1.90.

Gives a physical mechanism and a parameter-free consistency check once one thermal exponent is measured. It also predicts how the discrepancy must change with frequency.

## Reproduction

Run `python3 -B verify.py` with SciPy. The [table](trace/check.txt) includes inversions of the predicted mismatch.

A theoretical mechanism in a frozen-partner model. No unique causal attribution to a particular glass or self-consistent identical-defect ensemble is claimed.

## Sources

[Yu and Carruzzo, Eqs. 19–20](https://arxiv.org/abs/2101.02787), [Churkin et al.](https://arxiv.org/abs/2002.02877), [internal-stress alternative](https://arxiv.org/abs/2509.04986).
