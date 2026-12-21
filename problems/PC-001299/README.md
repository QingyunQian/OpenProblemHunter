# A signed cutoff diagnostic and a source-dominance test for the MMS1 cyclotron interval

[PC-1299 · Observational attribution of kinetic-scale fluctuations to cascade transfer or plasma instabilities](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1299) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Reanalysis of the 16 published Fig. 8 values gives a 0.2-to-0.9 Hz filter contrast of 7.8694 pW per cubic metre and a minimum uniform monotonicity correction of 0.2185 pW per cubic metre. The sharp comparison is between local net nonlinear convergence and gross particle drive for the same resolved partition. For feasible rectangular uncertainties with $j_-\ge0$ the sharp upper endpoint for $C-G$ is $j_++s_+-\max(0,g_-)$. Two assigned budgets illustrate the algebra.

Net convergence is nonlinear inflow minus outflow in the specified band, location and averaging window. Equal additions to inflow and outflow leave it unchanged, just as equal additions to gross drive and damping leave net work unchanged. This comparison cannot recover gross cascade inflow or the origin of waves that may have propagated into the volume. Changing the species or beam partition can change gross drive. The two assigned budgets are algebraic examples of the test. Independent physical validation of the budget terms and their mapping to the MMS1 filter contrast remains open.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Direct observation of ion cyclotron damping in the magnetosheath, Figs. 7–8 and Methods](https://www.nature.com/articles/s41467-024-52125-8)
- [Figure 8 source data, Zenodo 13207412 (CC BY 4.0, work rates converted to pW per cubic metre)](https://doi.org/10.5281/zenodo.13207412)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
