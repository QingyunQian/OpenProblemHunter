# PC-15182 · A two-current consistency bound and convergence test at the Hubbard ring count markers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15182) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10577#issuecomment-8159905700) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/063587fae701b74cbe2ea3f683ba1c71f4f30d39/problems/PC-015182)

**Partial result.** In the specified independent-emitter Peierls-current implementation, the ring at harmonic 15.1 gives a phase-independent lower limit about 0.97605 versus a plotted value near 0.885. Three RK4 grids and adaptive integration agree on the discrepancy. A different phase or higher connected moments alone cannot reconcile these inputs.

This isolates an incompatibility for a precisely specified realization of the ring calculation. The source implementation remains undetermined. The atomic cutoff test concerns the normal two-time term only and leaves its count markers unresolved.

## Revision

Withdrew the attribution of both sets of markers, tested ring step size, frequency and vertex conventions, and isolated the effect of the 250-state projection on one atomic correlator.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with SciPy and NumPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B ring_refine.py > rk.txt
python3 -B independent.py > independent.txt
python3 -B cutoff.py > cutoff.txt
python3 -B audit.py
```

[RK4](rk.txt) · [DOP853](independent.txt) · [Atomic projection](cutoff.txt). The ring 1 label in the adaptive log is a dummy step-count argument. DOP853 selects its own steps. Read the g-1 column with one added for the count ratio.

[Output](verification_output.txt). Checks converged ring comparisons, the algebraic floor and nested field-free projection norms. The two ring integrators share the model and basis.

## Sources

[Lange et al., Eqs. (32)–(33) and Appendix A](https://arxiv.org/abs/2512.14174), [published version](https://doi.org/10.1103/3n7b-m3vt), [exciton study](https://doi.org/10.1103/wyk5-k8tk).

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10577#issuecomment-8124822922) requested a subharmonic scan because the integer frequencies missed the extrema. The marker comparison uses [Lange et al., Figs. 3 and 4](https://arxiv.org/pdf/2512.14174).
