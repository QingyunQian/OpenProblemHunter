# PC-15957 · One-pass adaptive qudit teleportation with coherent translated masks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15957) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

I construct a coherent time-controlled frequency analyzer for the two internal sites of a four-qudit cluster. All d² outcome pairs have equal probability and the same corrected channel. For the qutrit gate the Choi fidelity is one on every branch and falls to 11/27 on average if the setting control is removed while keeping the frame.

The translated mask is selected by the time output path before a single destructive two-register event. Terminal Pauli measurements need only relabeling. This saves an adaptive detection round without discarding outcomes. The proof includes a two-setting verification and an error bound.

## Reproduction

Run `python3 -B verify.py` in this directory with Python 3 and no packages. Compare [the output](trace/check.txt). The script sums the two original graph phases for each input basis state and checks the entire branch Gram matrix, including off-diagonal entries. Its tolerance on fidelity is 1e-10.

The analytic and simulated demonstration concerns ideal addressable optical modes. A laboratory realization and measured wall-clock speedup are outstanding. A live output requires storage or frame tracking.

## Sources

[Reimer et al.](https://doi.org/10.1038/s41567-018-0347-x), [Imany et al.](https://doi.org/10.1038/s41534-019-0173-8) and [photonic coherent control](https://doi.org/10.1038/s41566-024-01524-w).
