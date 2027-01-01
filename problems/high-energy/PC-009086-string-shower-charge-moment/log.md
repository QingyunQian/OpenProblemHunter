# Research log for PC-9086

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

Projecting onto a flavor-odd Mellin moment removes the undetermined gluon column. The shower overlap is the scalar evolution on the valence line. Its inverse defines the input from the simulation, and varying the target hard scale gives a check distinct from changing the cutoff.

## Verification

The quark and antiquark each give the same angular charge moment, accounting for the factor of two. Real minus virtual branching gives zero at N = 1 and −25 C_F/12 at N = 3. Integrating the running coupling gives the exponent 2p_N/β₀. The common resolution cancels between the forward and inverse operators, even for a signed or zero moment. This is an inclusive observable test.

## Scope

The interface predicts specified one-particle inclusive observables at leading power and leading timelike collinear logarithmic accuracy. It requires a continuum QCD current preparation or its matched equivalent and a perturbative cutoff. It does not claim an exclusive probability distribution, a numerical real-time QCD result or a matching of arbitrary classical external endpoint sources.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009086/)

- [PC-009086, expert prompt in shard 454](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/454.json) and [quantum simulation of hadronization white paper](https://arxiv.org/abs/2611.00214).
- [Cutoff matching in cluster hadronization](https://arxiv.org/abs/2404.09856) for the distinction between changing the shower cutoff and changing the input.
- [PDG fragmentation review, Sec. 19](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-frag-functions.pdf#page=1) and [asymmetric fragmentation coefficients](https://arxiv.org/abs/hep-ph/9609379) for the physical angular projection and the existence of finite hard corrections.

## Prior work on this problem

No matching issue or posted solution was found. The workshop white paper and cutoff studies motivate the separation. I use ordinary nonsinglet single-inclusive factorization to specify an observable for which the subtraction and a signed generator interface can both be given analytically.
