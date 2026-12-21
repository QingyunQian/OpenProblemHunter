# Sharp occupation bounds from two X-ray visits with heterogeneous accretion

[PC-2280 · Central massive black hole occupation fraction in dwarf galaxies and host-galaxy mass threshold](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2280) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

A prospective two-visit design at $M_{\rm BH}\ge10^6 M_\odot$ tests a cutoff below $10^9 M_\odot$ in stellar mass. If 6 of 24 independent selected hosts pass the specified nuclear mass confirmations with joint false-confirmation budget 0.01, a bin occupation fraction at most 10% is excluded at one-sided 5% level. This conditional operating point allows completely dark nuclei ($a=0$). There are no new observed detections.

The moment interval is the degree-two Hausdorff criterion of Curto and Fialkow. The two-list lower bound and occupancy precedents are credited in the revision. The application separates the calibration needed to exploit paired flags from a weaker mass-confirmed union test that permits arbitrary visit dependence and persistent contaminants. Its conclusion is restricted to the optically selected population. Survey counts are hypothetical, and the required dynamical classification accuracy has not been demonstrated for a sample.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Curto and Fialkow (1991), Theorem 4.3 and Remark 4.4](https://hjm.math.uzh.ch/v017n4/0603CURTO.pdf)
- [Brittain and Böhning (2009), §3.2](https://www.personal.soton.ac.uk/dab1f10/Brittain_Boehning.pdf)
- [Royle (2006), §5](https://doi.org/10.1111/j.1541-0420.2005.00439.x)
- [Royle and Link (2006), p. 840](https://pubmed.ncbi.nlm.nih.gov/16676527/)
- [Miller et al., X-ray constraints on local occupation](https://arxiv.org/abs/1403.4246)

- [Central Massive Black Holes Are Not Ubiquitous in Local Low-Mass Galaxies](https://arxiv.org/abs/2510.05252)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
