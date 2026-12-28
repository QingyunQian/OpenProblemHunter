# PC-14934 · Two-active-sheet strain test for LiFeAs with all other pairing channels decoupled

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14934) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** In a closed two-sheet model a fixed symmetric pairing matrix forces susceptibility changes to cancel with weight 140/37. The deep flat-sheet exclusion is restricted to those two sheets with no active omitted channel.

The reduction assumes a decoupled observed block and isolates what its two gaps can test. It is not a fitted elimination of the electron pockets or the incipient hole band.

## Reproduction

Run `python3 -B verify.py` using the standard library. The [output](trace/check.txt) shows the secondary eigenvalues and the two fixed potentials.

## Sources

[Liu et al., Fig. 2 and supplement](https://arxiv.org/abs/2111.03786), [wrinkle study](https://www.nature.com/articles/s41467-021-26708-8), [directional comparison](https://arxiv.org/abs/2411.01585).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9869#issuecomment-8114311334) · [Revised argument](proof.md)
