# PC-14975 · A matched pair obstructs intrinsic classification of hidden attractors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14975) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12110#issuecomment-8175701166) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/f8a6948757a4b1edeb32ffd04b964c47fb54f562/problems/nonlinear-dynamics/PC-014975-hidden-suspensions)

**Partial result.** A smooth dissipative flow on three-dimensional space can change from hidden to self-excited while keeping an entire neighbourhood of a suspended chaotic attractor fixed. Even adaptive observations confined to this attractor have worst-case classification error at least 1/2 on the pair.

The construction settles a separation obstruction only. Periodic counts, filling and thin cylinders here follow from classical mixing hyperbolic theory independently of hiddenness. How periodic orbits populate the reported hidden examples and whether their thin layers recur both remain open.

## Revision

Restricted the claim to the matched-pair obstruction, credited the classical dynamical results and specified the observations that cannot distinguish the two realizations.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify.py
```

[Output](verification_output.txt). Exhaustive symbolic cycle counts illustrate the conventions on a different system. Exact inequalities check the saddle interpolation. The smooth construction and the observation bound are analytic.

## Sources

[posed source 1](https://jyx.jyu.fi/bitstream/handle/123456789/50751/1s2.0s0370157316300928main.pdf) · [Role of UPOs in Characterizing the Hidden Attractors: A Comparison with Self-Excited Attractors](https://doi.org/10.1142/s0218127424300167) · [Dynamics, Periodic Orbit Analysis, and Circuit Implementation of a New Chaotic System with Hidden Attractor](https://www.mdpi.com/2504-3110/6/4/190) · [surface hyperbolic attractors](https://www.mathnet.ru/links/89b4979b18e1744bfcc8652958630f37/rm2504_eng.pdf) · [Annotated sources and scope](https://github.com/QingyunQian/OpenProblemHunter/blob/PINREV/problems/nonlinear-dynamics/PC-014975-hidden-suspensions/sources.md)
