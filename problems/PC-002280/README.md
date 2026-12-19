# Sharp occupation bounds from two X-ray visits with heterogeneous accretion

[PC-2280 · Central massive black hole occupation fraction in dwarf galaxies and host-galaxy mass threshold](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2280) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

I derive the exact occupation interval from two equal-depth visits with a calibrated contaminant probability, allowing arbitrary persistent heterogeneity of active fractions. I give a simultaneous cutoff test and show when an arbitrarily large quiescent population remains hidden. The example has observationally equivalent host fractions of 16% and 40%.

Decontaminate both the single and paired detection probabilities. An occupied galaxy contributes two moments of one latent probability, giving an attainable interval tighter than the bound from the fraction seen at least once.

The bound assumes conditional independence between visits and a calibrated response above a chosen black-hole mass floor. The two-visit example is synthetic. Published single-catalog estimates are not reinterpreted as repeated observations.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Central Massive Black Holes Are Not Ubiquitous in Local Low-Mass Galaxies](https://arxiv.org/abs/2510.05252)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
