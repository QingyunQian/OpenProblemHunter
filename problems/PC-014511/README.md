# A residual scaling symmetry and branchwise inference from LISA fluid breaks

[PC-14511 · Transition parameters identifiable from a LISA spectrum of plasma motion](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14511) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

In the double-broken-power-law approximation, even resolving all four breaks and both normalizations leaves a continuous ambiguity if the eddy-duration factor and turbulent fraction are free. I derive its two lifetime branches and a convex feasibility test for every subset of resolved features. The compensating kinetic energy scales with the duration factor to the power 1 or 8/3.

Rescale the duration while preserving both the ratio of turbulent breaks and the absolute turbulent amplitude. The required compensation by kinetic energy reverses the trend of the inferred turbulent fraction across the acoustic lifetime boundary.

This is structural inference in a specified template and a local linear nuisance model. It does not establish which features a given LISA realization will detect. Departures from the template or a calibrated duration can break the symmetry.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Caprini et al., LISA reconstruction pipeline, Sections 2.2.1 and 2.2.2](https://arxiv.org/abs/2403.03723)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
