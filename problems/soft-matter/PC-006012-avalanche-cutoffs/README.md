# PC-6012 · Avalanche cutoff contrasts shrink but remain resolved at L=24–48 in a 352-block comparison

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6012) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12116#issuecomment-8176098997) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/afcfd021d557601d9c90596aaf2fecf26ace61f4/problems/soft-matter/PC-006012-avalanche-cutoffs)

**Partial result.** The full-release lattice-minus-principal effective-slope contrast changes from −0.05077 to −0.01081, a shift of +0.03996 ± 0.00384. At L=24–48 and release 0.6 the kernel contrast is −0.02920 ± 0.00352. The lattice release-rule contrast is −0.01837 ± 0.00365.

This matched quasistatic study resolves finite-size drift and residual differences. It cannot determine equality or inequality of the infinite-size exponents.

## Revision

Replaced the six-block pilot with 352 fresh blocks and recomputed errors on within-grid changes and the interaction between the two factors.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3, NumPy and a C++17 compiler (g++). Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify.py
```

[Output](verification_output.txt). The default command refits the supplied 352 independent seed blocks. Run python3 -B verify.py --simulate to regenerate them with ava.cpp. The proof specifies array columns and paired jackknife errors.

## Sources

[Criticality in sheared, disordered solids. I. Rate effects in stress and diffusion](https://arxiv.org/abs/2104.04620) · [Criticality in elastoplastic models of amorphous solids with stress-dependent yielding rates](https://arxiv.org/abs/1905.05610) · [Protocol dependence for avalanches under constant stress in elastoplastic models](https://arxiv.org/abs/2409.05444) · [Annotated sources and scope](https://github.com/QingyunQian/OpenProblemHunter/blob/PINREV/problems/soft-matter/PC-006012-avalanche-cutoffs/sources.md)
