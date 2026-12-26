# [PC-4372 · Non-Gaussian FBI localizers for analyticity in scattering threshold regions](https://openrsi.foundation/openrsi-physics/commons/p/PC-004372/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A fourth-power FBI kernel continues a two-body channel beyond the centered threshold ball

**Claim** · full solution

For a specified equal-mass four-current channel I give a nonquadratic localizer, contour bounds and a graph inverse with its correction term. The certified domain strictly extends a centered Gaussian certificate. Along an exact complex on-shell path the quartic localizer approaches at most 0.01, while at the endpoint even the largest admissible centered ball Gaussian has limiting value at least 40/21.

**Fourier convention.** I use the all-outgoing momenta of the lecture notes with $`e^{-i\sum p_i\cdot x_i}`$. The final pair has energy $`3+i\eta`$ and $`\operatorname{Im}s=6\eta>0`$. This corrects the sign of the real energy in the earlier version. The localizer comparison and contour constants are unchanged.

The comparison is for one centered inversion in the stated Euclidean control norm. It does not claim optimality over overlapping balls or analytic continuation by other methods. The assumed odd and even thresholds, stable external mass and connected reduction are explicit.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and NumPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Source lecture notes, Sec. 3.1 and Sec. 3.2](https://arxiv.org/pdf/2502.13021), especially Eqs. (3.8)–(3.10), (3.16)–(3.24) and the question after Example 3.4.

Text and data CC BY 4.0. Code Apache-2.0.
