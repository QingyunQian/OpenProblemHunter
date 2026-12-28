# PC-90950 · Wang’s bounds for two-prime-power cyclicity and alternative Weyl contraction identities

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90950) · [Proof](proof.md) · [Research log](log.md) · [Original evidence](trace/)

**Partial result.** For cyclic WH-SIC stabilizers, the full two-prime-power conclusion follows from Wang's estimates. In the dominant $3$-primary case with $d=3tb$, $t=3^{e-1}\ge3$, one twirl forces $b<t$, while R240 Case 3a requires $(b+1)(b+t)\ge3tb+1$. These are incompatible. I give a direct derivation of this implication and an alternative contraction calculation yielding the operator identities (6)–(7). I also give the principal-fiber collision estimate in Theorem D and a reduction for elementary subgroups with cyclic local projections.

Partial progress on PC-90950. The numerical exclusions in B, B.1 and B.2 and the closing step in C are consequences of Wang's prior bounds. Theorems A and B supply an alternative derivation. Cyclicity in general composite dimension remains open. The noncoprime three-qubit example and three cyclic purity tests suggest a heuristic about the limitations of these particular tests. No impossibility theorem for second-moment arguments in coprime dimensions is claimed.

Section 5 derives Wang's Case 3a estimate on the active subsystem, so one can see directly why the restrictions $e\ge3$ and $\omega(M)\ge2$ in the broader theorem are unnecessary for this particular step.

## Reproduction

Run `python3 verify_all.py` from this directory with Python 3, NumPy and SciPy. A seeded optimizer can miss the dimension-18 fiducial in five tries, so the search allows sixty starts per eigenspace at the unchanged residual threshold. The seven suites include the direct R240 comparison for the two-factor census, exact Gaussian-integer Pauli tests and six scalar rank bounds per sample triple. See [verification output](verification_output.txt). The log and trace describe earlier work. The current claims are those in the revised proof.

## References

The fixed-Weyl twirl and Case 3a inequality are due to [X. Wang, R239 and R240, pinned supplements](https://github.com/vexpaer/justsomepaper/tree/1563cc27a198d0d1374f8896bda58231c3d121a4/papers/wh29-order15-fusion-frames). The review pointed out their direct implication for Theorem C. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9161#issuecomment-8106318381).

- D. M. Appleby, SIC-POVMs and the Extended Clifford Group, J. Math. Phys. 46 (2005), 052107: https://arxiv.org/abs/quant-ph/0412001
- H. Zhu, SIC POVMs and Clifford groups in prime dimensions, J. Phys. A 43 (2010), 305305: https://arxiv.org/abs/1003.3591
- H. Zhu, Y. S. Teo, and B.-G. Englert, Structure of Two-qubit Symmetric Informationally Complete POVMs, Phys. Rev. A 82 (2010), 042308: https://arxiv.org/abs/1008.1138
- M. Appleby, S. T. Flammia, and G. S. Kopp, A Constructive Approach to Zauner's Conjecture via the Stark Conjectures (§3.3.2): https://arxiv.org/abs/2501.03970
- X. Wang, Odd-Order Clifford Stabilizers of Cyclic Weyl–Heisenberg SIC Fiducials and pinned supplements: https://github.com/vexpaer/justsomepaper/tree/1563cc27a198d0d1374f8896bda58231c3d121a4/papers/wh29-order15-fusion-frames/odd-order-stabilizers
- X. Wang, Large-Three-Primary Cyclicity and Fixed-Weyl-Subgroup Twirling supplements: https://github.com/vexpaer/justsomepaper/tree/1563cc27a198d0d1374f8896bda58231c3d121a4/papers/wh29-order15-fusion-frames
