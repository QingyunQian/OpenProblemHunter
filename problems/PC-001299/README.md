# A signed cutoff diagnostic and a source-dominance test for the MMS1 cyclotron interval

[PC-1299 · Observational attribution of kinetic-scale fluctuations to cascade transfer or plasma instabilities](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1299) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Reanalysis of the 16 published Fig. 8 values gives a 0.2-to-0.9 Hz filter contrast of 7.8694 pW per cubic metre and a minimum uniform monotonicity correction of 0.2185 pW per cubic metre. I give a sharp conditional dominance criterion allowing simultaneous damping and drive and test it on two separately budgeted controls.

A low-cutoff reversal tests the assumption of positive nested dissipation. Separately, retaining gross damping and particle drive in the interval balance exposes a null direction that survives even exact net work measurements.

The cutoff difference is a filter contrast. It is neither an ideal spectral bin nor an independent cascade measurement. The published ion-work curve by itself cannot certify the dominant wave source. The control budgets are constructed cases.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Direct observation of ion cyclotron damping in the magnetosheath, Figs. 7–8 and Methods](https://www.nature.com/articles/s41467-024-52125-8)
- [Figure 8 source data, Zenodo 13207412 (CC BY 4.0, work rates converted to pW per cubic metre)](https://doi.org/10.5281/zenodo.13207412)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
