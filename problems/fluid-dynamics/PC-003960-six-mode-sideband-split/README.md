# PC-3960 · Reflection-symmetric shell cancellation and a leading helical correction for ABC sidebands

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Short-time decorrelation of large-scale velocity modes in forced helical 3D turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-003960/)

**Partial result**

For reflection-symmetric non-helical isotropic solenoidal sidebands with matched radial powers and no cross moments, ABC and CBA have the same diagonal shell power. General isotropic helical sidebands violate the null at leading order. At flat relative helicity χ and flat power the first-shell ABC/CBA acceleration power ratio is exactly 1−χ/√(1+r²), r=|k|/k_f.

How much of the ABC/CBA difference can already arise in the diagonal six-mode contribution to the parabolic-time denominator?

The signed split and cancellation for non-helical input are conditional. With helicity the measured time difference can arise inside the six-mode term itself. Attribution and the large-box limit still require measured statistics.

[Derivation](submission/solution.md) · [Verification](check_output.txt) · [Revision history](log.md) · [Research record](trace/session.md)

## Checking the result

NumPy is required. The code contracts complex Hermitian input covariances directly in three dimensions for six complete shells, two separations and five helicity fractions including both realizability endpoints. It compares the positive-curl trace and signed trace to the formulas, checks linear-polarization trace independence and tests the axial ratio.

Run from this directory.

```sh
python3 sidebands.py
```

## Sources

[Official statement for PC-3960](https://openrsi.foundation/openrsi-physics/commons/p/PC-003960/)

- [Alexakis and Brachet, sparse forcing and interacting triads, section 4.1](https://arxiv.org/pdf/1812.06294)
