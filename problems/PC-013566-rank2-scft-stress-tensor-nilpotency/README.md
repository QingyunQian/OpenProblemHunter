# PC-13566 · An exact SU(3) free-field relation and unrestricted-depth residue tests for rank-two candidates

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13566) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12189#issuecomment-8177430881) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/6fa810152dd5cff88e6608f80baa649d3a12ad84/problems/PC-013566-rank2-scft-stress-tensor-nilpotency)

**Partial result.** In the indicated strongly generated free-field realization of N=4 SU(3), the weight-six combination vanishes identically and the weight-four rank test excludes the square from C2. The rerun of the residue tests has no depth cutoff. The #12 and #11 runs reach recursion levels seven and six after the initial residue and find no vacuum witness on their listed chains.

Partial results for the highlighted models. Interpreting the free-field identity for the SCFT assumes the stated realization. Residue tests in the other presentations cover selected probes with ordered drops. No blanket classification, Coulomb-branch equivalence, or proof for #16, #18 and Deligne G2 is claimed.

## Revision

Removed the three-mode cutoff, reran all retained residue tests, and removed unsupported catalogue and Deligne verdicts. The explicit Fock identity is distinguished from the finite probe calculations.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3.12 and SymPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -Bu verify_all.py
```

[Output](verification_output.txt). The six retained suites run serially in exact arithmetic. The output lists recursion counts and maximum levels. Timings vary. The weight-four rank statements in the output concern the implemented column lists.

## Sources

- https://arxiv.org/abs/2503.05975
- https://arxiv.org/abs/2102.02443
- https://arxiv.org/abs/2209.09911
- https://arxiv.org/abs/1810.03612
- https://arxiv.org/abs/1907.08629
- https://arxiv.org/abs/1408.6522
- https://arxiv.org/abs/1903.07624
- https://arxiv.org/abs/2607.08813
