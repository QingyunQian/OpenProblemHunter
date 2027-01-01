# Research log for PC-5960

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The four-bin score was kept bounded even when population reaches unused sidebands. The error was first propagated to all coefficients, then to both trace norms, and the conditioning in a separate multiplicity control was kept distinct from the partial trace.

## Verification

The phase bit cancels diagonal terms. Bessel symmetry and recurrence yield the factor 4 J₁²/z. Counting the 63 full and 15 comparison coefficients gives the two union bounds. In the noisy GHZ example the partial transpose has just one potentially negative eigenvalue. Twice the stated radius is smaller than 3/8, as needed for the positive lower endpoint on the simultaneous good event.

## Scope

No measured coincidences. The count benchmark is a prospective calculation for a specified noisy state. Packet labels, support or leakage bounds, phase control and efficiency require independent validation.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005960/)

[1] Tziperman et al., [Two-electron quantum walks can probe entanglement and decoherence in an electron microscope](https://arxiv.org/abs/2505.03707).

[2] [Attosecond electron pulse trains and quantum state reconstruction in ultrafast transmission electron microscopy](https://arxiv.org/abs/1706.03680).

[3] Fang et al., [Quantum tomography of free electrons](https://arxiv.org/abs/2606.25397).

## Prior work on this problem

The two-electron walk [1] and single-electron reconstruction techniques [2,3] supply the physical setting. The contribution is the bounded four-bin readout and its quantitative propagation through the full and reduced partial-transpose norms. No earlier Commons answer was located.
