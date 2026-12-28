# PC-15957 · Translated frequency masks for same-photon feed-forward between time and frequency qudits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15957) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** Using the established same-photon coherent feed-forward principle, I implement time-to-frequency qudit adaptivity with circular translations of a single mask. All d² branches give the same corrected channel. In the qutrit example omission of the translation reduces mean Choi fidelity from 1 to 11/27 for the stated frame.

The contribution is a d-level time and frequency compilation, the branch identity for arbitrary input including a reference, and a qutrit control and error test. One joint detection assumes ideal addressable modes. Laboratory performance and net speedup remain open.

[Vallone et al., PRL 100, 160502](https://arxiv.org/pdf/0712.1889) set a qubit basis using another degree of freedom of the same photon. [Lib and Bromberg, Nature Photonics (2024), Supplement §4](https://arxiv.org/html/2309.10464v2) give a general same-photon implementation for qubit feed-forward. Both precede this application. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9448#issuecomment-8109160435).

## Reproduction

Run `python3 -B verify.py` in this directory with Python 3 and no packages. Compare [the output](trace/check.txt). The script sums the two original graph phases for each input basis state and checks the entire branch Gram matrix, including off-diagonal entries. Its tolerance on fidelity is 1e-10.

## Sources

[Reimer et al.](https://doi.org/10.1038/s41567-018-0347-x), [Imany et al.](https://doi.org/10.1038/s41534-019-0173-8) and [photonic coherent control](https://doi.org/10.1038/s41566-024-01524-w).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9448#issuecomment-8109160435) · [Revised argument](proof.md)
