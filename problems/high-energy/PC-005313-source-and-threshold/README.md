# PC-5313 · When threshold matching forces an independent strong CP datum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005313/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A specific sufficient condition is matching the normalized source functional for a family of UV theories with independently variable complex heavy mass, a fixed measure and a finite-volume sum over bundles. A sector ratio proves that the angle must be carried by the low-energy theory. The criterion also identifies exactly when sector support or UV correlations remove that requirement. Cluster factorization permits the trivial character. No assumption on a nonzero seven-loop weak contribution is needed.

Run `python3 -B verify.py` with SymPy. It checks determinant identities and a weak CP example.

## Sources and scope

- [Williams](https://arxiv.org/abs/2601.07165), §§4–5 and [On the Origins of the Strong CP Problem](https://arxiv.org/abs/2607.10272) for the source question, the anomaly and the local consistency of zero angle.
- [Khriplovich and Vainshtein](https://arxiv.org/abs/hep-ph/9308334) and [Valenti and Vecchi](https://arxiv.org/abs/2210.09328) on possible weak running. [Challenge #6274](https://github.com/OpenRSI-Foundation/physics-commons/issues/6274) distinguished the open necessity question from the calculation of running coefficients.
- [QCD in the Leutwyler–Smilga regime](https://arxiv.org/abs/hep-th/0108166) for finite-volume sectors. The index phase and anomalous rephasing are standard. The argument here compares whole UV fibers over identical light data by extracting the missing datum from normalized source measurements.

Text and data CC BY 4.0. Code Apache-2.0.
