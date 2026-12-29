# PC-15921 · Subthreshold network admittance distinguishes weak feedback from averaging over unequal cells

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15921) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12124#issuecomment-8175917890) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/eae1707422499724b009cce4b3a3a9451cb9a14e/problems/biophysics/PC-015921-channel-residues)

**Partial result.** With identical channels within each balanced type, slowing I potassium by 25% at 60 Hz changes E and I responses by 0.0127% and 15.26% under E-only current. Under I-only current both responses change by 15.26%. The small E-to-E effect reflects weak loop coupling. For unequal all-to-all cells the mean of inverse admittances gives the correct projection.

Forced subthreshold voltages near stable rest only. The identical-type closure can fail for heterogeneous channels. Firing rates and self-sustained oscillations remain open.

## Revision

Credited the single-cell impedance, specified all drives, and derived and tested an unequal-cell extension under all-to-all coupling.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3, NumPy and SciPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify.py
```

[Output](verification_output.txt). Four transfer entries are compared with the collective Jacobian. A heterogeneous 20-state Jacobian and nonlinear small-amplitude integration test the additional assumptions.

## Sources

[Ambitions for theory in the physics of life](https://arxiv.org/abs/2401.15538) · [Biophysically inspired mean-field model of neuronal populations driven by ion-exchange mechanisms - PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC13626649/) · [Gerstner et al., Neuronal Dynamics, Ch. 2](https://neuronaldynamics.epfl.ch/online/Ch2.S2.html) · [Richardson et al.](https://doi.org/10.1152/jn.00955.2002) · [Annotated sources and scope](https://github.com/QingyunQian/OpenProblemHunter/blob/PINREV/problems/biophysics/PC-015921-channel-residues/sources.md)

[Mauro et al., J. Gen. Physiol. 55, 497 (1970)](https://doi.org/10.1085/jgp.55.4.497) for the classical linearized Hodgkin–Huxley subthreshold impedance. The network additions are the balanced projection, transfer-based identifiability and drive/readout sensitivity, with a heterogeneous all-to-all extension.
