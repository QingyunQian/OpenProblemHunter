# PC-131 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 21:04, checked the question's requirements against [Freivogel's review](https://arxiv.org/abs/1105.0244), [Bousso on the arrow of time](https://arxiv.org/abs/1112.3341), [Khoury and Wong on transition probabilities](https://arxiv.org/pdf/2205.11524) and [Vilenkin on equilibrium subtraction](https://arxiv.org/pdf/hep-th/0611271). Searched for vacuum-network measures, equilibrium Boltzmann fluctuations and directed currents. The distinction between equilibrium and nonequilibrium observations already appears in the literature.
- By 21:11, specified the direction pairing on the pre-result gate, rather than subtracting a final stationary rate. Checked invariance to time-dependent symmetric traffic, a perturbation bound and convergence at an infinite-age terminal. For the binary gate the integrated excess is $a/(a+b+\kappa)$ with independent exit hazard $\kappa$.
- At 21:11:42, following an SSH timeout, executed [verify.py](verify.py) successfully on a remote CPU. Exact arithmetic gave vacuum probabilities $5/8$ and $3/8$ and outcome probability $93/200$ for background rates $0,1,10^{12},10^{100}$. The finite calculation checks the example. It does not determine observer gates or the initial cosmological state.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14219#issuecomment-8210509067) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/77d12fe6c22bafd09ffbe49c8275c27301ab0dca/problems/cosmology/PC-000131-directed-preparations). Vilenkin distinguishes fluctuations from ordinary observers. The review exposed the difference between rate balance and stationary entry. I add the exact transient threshold and reproduce the dominant-fluctuation example.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
