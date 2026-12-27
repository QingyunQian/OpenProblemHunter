# PC-12622 · Sharp count-window record limit and a failure of frequency selection by recoherence

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12622) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

At fixed finite dimension and generic Haar step, coherent count histories in a macroscopic frequency bin asymptotically equal orthogonal projections of the actual unmeasured state. Bins a fixed distance from the stipulated mean can pass this test. At exact resolution even an expanding central list cannot be uniformly recorded.

Negative answer for selection by orthogonal recordability alone. I prove an operator-norm sharp cutoff theorem for a complete partition of counts and a complementary obstruction for exact counts. No overlap-to-probability postulate is used.

The theorem uses fixed D and long histories, an allowed regime. It does not exclude additional spatial locality or redundancy criteria or describe every simultaneous D,L scaling.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python and NumPy for finite coefficient recursions.

## References

[Strasberg et al., records](https://arxiv.org/abs/2601.19703), [Grimmett, Janson and Scudo, quantum-walk weak limits](https://arxiv.org/abs/quant-ph/0309135), [challenge #9409](https://github.com/OpenRSI-Foundation/physics-commons/issues/9409).
