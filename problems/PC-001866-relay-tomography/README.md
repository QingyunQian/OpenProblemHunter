# PC-1866 · Reading out a distribution of interacting shear instabilities

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1866) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

Symmetric strain cycles of cooperative pairs have an idempotent training map. The lower-side readout recovers the entire weighted two-threshold density, which predicts all the slope jumps of a multiamplitude protocol. For signed couplings across pairs the readout error is bounded independently of the number of training repetitions.

Existing hysteron work already explains qualitative memory. The new test uses four readouts per bin, predicts multiple corners and bounds the effect of cross-pair interactions. It assumes additive displacement weights and a specified training order.

## Reproduction

Run `python3 -O check.py` in this directory with Python 3.10 or later. Only the standard library is needed. The checks illustrate specific steps and do not verify the entire argument.

## Sources

None found for this problem. Related published work is linked under Sources used.

[Multiple memory formation in glassy landscapes](https://pmc.ncbi.nlm.nih.gov/articles/PMC8357226/), [driven glasses](https://arxiv.org/abs/2401.09385). [Hysteron latch](https://arxiv.org/abs/2306.07177), [cyclic elastoplastic memory](https://arxiv.org/abs/2409.07621).

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
