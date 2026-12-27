# Scope, sources and verification

For [PC-009652](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9652), the new claim is a normalized-energy reduction for supplied small-block partitions, with two-site output on the quotient graph. The path case gives an unbounded logarithmic gain in one step until saturation.

* [Aharonov, Arad and Vidick, The Quantum PCP Conjecture](https://arxiv.org/abs/1309.7495) motivate the locality-preserving amplification problem.
* [Derandomised Tensor Product Gap Amplification for Quantum Hamiltonians](https://arxiv.org/abs/2510.01333) treats normalized amplification with increased locality. The present tradeoff instead uses small interfaces and grouping into larger sites.
* [Gap Amplification for Local Hamiltonians with Combinatorial Soundness](https://arxiv.org/abs/2610.04952) addresses general instances with a different soundness metric. Here the guarantee concerns energy expectations on the restricted graphs.
* [Anshu, Arad and Vidick, A simple proof of the detectability lemma and spectral gap amplification](https://arxiv.org/abs/1602.01210) use coarse graining for the excitation gap in frustration-free systems. Here NO instances are necessarily frustrated. The channel on each block makes the sum of internal interactions small for every decoded state. Its adjoint transfers each crossing interaction to a positive contraction.

## Verification log

Python 3.12.3, standard library, one CPU core. Ran `python3 verify.py` and obtained `PASS 12 noncommuting four-site tests, exact rational PSD checks`. The checks exercise the dual map, internal-energy bound and edge inequalities using exact Schur complements. The proof supplies the general result. No empirical scaling is assumed.

OpenAI Codex (GPT-6) assisted with literature review, mathematical development, writing and verification.
