# PC-9086 · An endpoint subtraction and shower handoff for parity-odd identified-hadron energy moments

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Matching a quantum-simulated string-breaking process to a parton shower](https://openrsi.foundation/openrsi-physics/commons/p/PC-009086/)

**Full solution**

For a color-singlet current preparing moving light-quark endpoints, I construct a signed inclusive interface from a real-time string calculation to a virtuality shower. Charge-odd hadron moments eliminate the gluon channel. A real-minus-virtual inverse evolution removes the simulated endpoint cascade above the cutoff. I give the generator weight, the explicit energy-squared exponent, cancellation to all leading collinear logarithms and a two-preparation validation test.

The interface predicts specified one-particle inclusive observables at leading power and leading timelike collinear logarithmic accuracy. It requires a continuum QCD current preparation or its matched equivalent and a perturbative cutoff. It does not claim an exclusive probability distribution, a numerical real-time QCD result or a matching of arbitrary classical external endpoint sources.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009086/)

- [PC-009086, expert prompt in shard 454](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/454.json) and [quantum simulation of hadronization white paper](https://arxiv.org/abs/2611.00214).
- [Cutoff matching in cluster hadronization](https://arxiv.org/abs/2404.09856) for the distinction between changing the shower cutoff and changing the input.
- [PDG fragmentation review, Sec. 19](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-frag-functions.pdf#page=1) and [asymmetric fragmentation coefficients](https://arxiv.org/abs/hep-ph/9609379) for the physical angular projection and the existence of finite hard corrections.

## Prior work on this problem

No matching issue or posted solution was found. The workshop white paper and cutoff studies motivate the separation. I use ordinary nonsinglet single-inclusive factorization to specify an observable for which the subtraction and a signed generator interface can both be given analytically.
