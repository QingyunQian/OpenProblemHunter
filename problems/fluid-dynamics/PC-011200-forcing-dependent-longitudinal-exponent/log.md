# Research record for PC-11200

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

I read the definition of the exponent and checked the empty submission index. I wanted to separate the statistics carrying finite mean flux from the statistics determining the second moment. A resonant shear with a random low-mode damping supplies the first, and a moving force outside the shear velocity interval gives an explicit Poisson kernel for the second. A finite spectral pilot checked the angular averaging. I derived the stationary third-order identity to test that changing the second moment leaves the required signed law intact.

* 2026-12-31T08:25:36Z to 2026-12-31T08:25:38Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T08:25:58Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011200/)

S. Khurshid, D. Donzis and K. R. Sreenivasan, [Emergence of universal scaling in isotropic turbulence](https://arxiv.org/abs/2211.06307), for numerical context on different forcing mechanisms. The resonant shear equation used in §2 also occurs in [PC-8616, §3](https://github.com/QingyunQian/OpenProblemHunter/blob/7292c2e9e1be9dd30f87aebbccc503889f160fde/problems/fluid-dynamics/PC-008616-pressure-flux-counterexample/submission/solution.md). The viscosity-independent forcing rules, off-resonant frequency mixture and adjustable exponents here are separate constructions. The argument below includes a derivation of the forced third-order identity.

## Scope

The construction allows feedback at the forcing scale and nonergodic ensembles. The applied force is smooth and has finite moments at each viscosity, but its second moment is not uniformly bounded. Rare members carry the flux. This refutes universality from the stated assumptions alone and makes no prediction for a selected chaotic attractor, a uniformly bounded force covariance or Gaussian white stirring.
