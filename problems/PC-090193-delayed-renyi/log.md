# Work log

17 December 2026, UTC. The goal was to exhibit a channel with exact two-copy equality and a strict multi-copy violation, with particular attention to min-entropy.

- Around 08:07–08:11, checked the proposal and filings. Looked at label-matched error operators acting on entangled inputs and at estimates for sums of tensor products. A single large output eigenvalue would suffice at high order.
- Around 08:11–08:14, identified the three lists of matrices and checked the literature. Wang's Hexagon manuscript already gives the existential conclusion for orders near one. The range at high order became the focus. Replacing unitaries with scaled phases keeps the entangled contraction exact and allows direct counting of balanced entry moments.
- Around 08:14–08:17, extended the three-list construction to any prescribed first failure. The important step is to test all shorter words including repetitions. In a word containing the conjugate list, expose a family absent from the other positions and keep its randomness until last. A deterministic constant-output branch attains the common bound.
- Around 08:18, ran the integer and rational checks on two CPU hosts. The repeated-family example checks the matching count in two ways. The enumeration is a small control separate from the existence argument.

The general proof and the optional checks are in [proof.md](proof.md) and [check.py](check.py).
