# PC-14494 · Soft Ward identities and restricted obstructions for scalar Dirichlet self-dual AdS4 correlators

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14494) · [Proof](proof.md)

**Partial result.** The scalar Dirichlet calculation gives soft identities from the stated Lie point symmetries and a three-point obstruction to smooth multiplicative single-leg rotation dressings. The field equation implies commutation of the displayed vector fields. The converse fails.

The rotation test concerns a particular action and does not cover Lipstein–Nagy. Compensating transformations and nonlinear identities involving the response remain open. The chiral and exclusive restoration claims are withdrawn. Paired modes are conditional linear data only.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10822#issuecomment-8143204384) provided the cubic counterexample and identified the scope restrictions and missing twistor conditions. See [Bittleston et al.](https://arxiv.org/abs/2403.18011).

## Reproduction

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10822#issuecomment-8143204384) · [Revised argument](proof.md)
