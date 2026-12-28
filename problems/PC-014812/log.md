# Work log for PC-14812

27 December 2026, UTC+8. Times are approximate.

Checked conditional Schmidt ranks via product effects, the odd-sector eigenvalues and the reduction inequality after an arbitrary reference filter.

See the [research record](trace/README.md) and [independent checks of the main steps](checks.md).

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9556#issuecomment-8110648446). A logarithmic horizon already follows from the earlier rank-two bound with a perturbation estimate. The additions are the improved base, the general block inequality and the explicit interval, including the whole one-use range. The earlier statement on fixed positive mixing was incorrect and is superseded below.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.


## Second revision on 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9556#issuecomment-8152785591). [Zhen Wu, *A Generalized PPT Criterion for Zero Quantum Capacity*, Theorem 3, Eq. (10)](https://arxiv.org/pdf/2612.32229v1#page=8) proves $Q(\mathcal M_p)=0$ for **every fixed** $0<p\le 1/12000$. This settles the unassisted capacity question for the full stated interval. The distinct finite-copy question here is when every partially transposed Choi power through $N$ copies is nonnegative on all Schmidt-rank-at-most-two vectors across the reference–output cut. We give a sufficient interval for this test. No new zero-capacity theorem is claimed.

I checked that Wu uses the same normalized Choi state (four times this state is the unnormalized Choi matrix), and separated the conclusion of his Theorem 3 from the rank-two estimate and its coherent-information consequence. The arithmetic tests include both parity transitions.
