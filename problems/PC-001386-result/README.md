# PC-1386 · A fixed spectral cut gives the exact saturation test and a gap for unavoidable odd cycles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Saturating a quantum Wasserstein dissipation bound with fixed bath couplings](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1386)

**Partial result**. Gives an exact defect-identity saturation condition for the detailed-balance jump model (zero diagonal production, every mobile edge crossing the fixed rank cut, constant affinity $`q`$, and reaching $`\rho_B`$) together with explicit answers for two restricted settings: the odd-cycle gap and a controlled qubit with constant down rate across the control band, amplitude-only gap control, and diagonal cooling endpoints $`0 < p_B < p_A < 1/2`$.

The product defect is an exact sum of nonnegative terms. One persistent odd cycle of uniformly mobile transitions forces a quantitative gap even with arbitrary time dependence. For a fixed transverse qubit coupling I give the saturating gap waveform and a necessary and sufficient feasibility interval.

The general condition in `proof.md` is the equality case of the defect identity and leaves the existence of a constrained protocol undecided for general permitted Hamiltonians. Strict inequality for each protocol need not imply a uniform gap; the odd-cycle and qubit estimates address that distinction in the stated regimes.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
