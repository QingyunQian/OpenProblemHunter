# PC-2557 · Pointed spectral reconstruction at a distinguished preparation time

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2557) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

**Partial result.** Within an arithmetic promise class, data tied to a distinguished preparation time recover the pointed structure. Holding the recovered factorization fixed and supplying elapsed time gives examples with static redundant bits and ballistic packets.

Preparation time and the choice to retain that factorization are extra inputs. The construction leaves recovery of a fixed evolving world from instantaneous invariants open.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3 and NumPy for finite cross-checks.

## References

[Carroll](https://arxiv.org/abs/1801.08132), [Stoica](https://arxiv.org/abs/2102.08620), [Soulas et al.](https://arxiv.org/abs/2512.07468), [comment](https://arxiv.org/abs/2603.07674).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10411#issuecomment-8120667092) · [Revised argument](proof.md)
