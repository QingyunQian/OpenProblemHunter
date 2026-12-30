# PC-11124 · Propagation factors for the 3.4048 eV donor candidate in ZnO second harmonic generation

**Partial result.** This tests optical propagation and conventions. I withdraw the exclusion, the claim that no new resonance is required and the claimed reproduction of all six panels. No relative likelihood of the microscopic assignments has been established.

The review identified the missing propagation factor, a misattributed angular formula and the use of fitted optical parameters. I recompute both energies, both cuts and all three angle prescriptions.

## Propagation at the actual source energies

For a layer of thickness \(L\), integrate the product of a source \(\exp(ikaz)\) and an outgoing factor \(\exp(ikd(L-z))\) over \(0<z<L\), with \(k=E/(\hbar c)\). Apart from a common phase and normalization the resulting dimensionless factor is
\[
|F|^2=|(\exp(ikaL)-\exp(ikdL))/(d-a)|^2.
\]
This single-pass comparison holds interface prefactors fixed. Use L=500 µm, \(s=\sin49^\circ\), \(a^2=n_o^2-s^2\), \(d^2=\epsilon_\perp(1-s^2/\epsilon_\parallel)\) with the damped dielectric functions in the accompanying code and the root attenuating into the sample. At 3.4048 and 3.4338 eV the factors are 76.9974 and 0.99757, respectively. The large change operates on **any** source at the respective energies.

In the historical localization estimate take \(E_b=16.5\) meV, \(M=0.8m_0\), \(N_D=10^{17}\) per cubic cm, linewidth ratio 4 and \(a_b=\hbar/\sqrt{2ME_b}\). The squared source ratio \((4 N_D 8\pi a_b^3)^2=0.0024302\) becomes 0.18758 after propagation. This example omits unknown matrix elements and interference. In particular, for complex background and resonant fields A and B the intensity change contains \(2\Re(A^*B)\), so even a small source-only intensity cannot exclude a visible feature. At 128 K the assumed survival function \(1/(1+30\exp[-E_b/(k_B T)])\) is 0.12951. It predicts partial depletion without a sharp dissociation temperature.

For normal incidence on the (4 −1 −3 2) cut set \(\tan\beta=(5.2069/3.2495)\sqrt{13/3}\), \(a=n_o\) and
\(d^2=\epsilon_\perp\epsilon_\parallel/(\epsilon_\parallel\cos^2\beta+\epsilon_\perp\sin^2\beta)\).
The donor factor becomes 1.1457. Even multiplying the cut ratio by the illustrative factor \((n_o\sin\beta/s)^2\) leaves 0.09291. This reverses the argument based solely on the angular gain.

## Angle and fitting audit

For the earlier lossless check use a fixed 1.97 pump index. Solving \(a^2=d^2\) gives 3.407536 eV with refraction, 3.399935 eV using the uniaxial formula directly at 49°, and 3.402362 eV with the sine and cosine interchanged as in [Lafrentz, Eq. (2.3)](https://doi.org/10.17877/DE290R-5733). These numbers distinguish formulae and do not establish which was used in an original plot. [Kaminski, Sec. 4.3.1](https://doi.org/10.17877/DE290R-8469) already proposed the upper mixed-mode polariton assignment.

M2 fitted amplitudes to ratios and the dip, with the background d33 reaching a bound. The 105 K reflection input was chosen. Predicted ratios 0.023 and 0.010 for panels b and c disagree with 0.15 and 0.18. No comparison of independently constrained fits with and without the donor term has been made.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011124/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14734#issuecomment-8214855096) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/294b33e6eb40c27d34f55708148fcd353460d6c0/problems/optics-photonics/PC-011124-zno-shg-3407ev-peak) · [Sources and checks](README.md)
