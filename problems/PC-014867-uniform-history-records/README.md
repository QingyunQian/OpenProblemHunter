# Selecting quasiclassical histories from redundant environmental records

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-14867](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14867) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A fragment SDP and disjoint packing characterize uniform redundant records. Its error controls all coarse events and multiple readers without a history-count factor, whereas vanishing mean guessing error permits an order-one probability anomaly. A Hamiltonian residual test then bounds the probability of histories outside a classical trajectory tube.

Uniform accuracy means reproducing the component of any coarse event by grouping one physical readout. The resolution, duration and candidate classical flow must be specified. The results concern the sampled times.

## Sources and relation to previous results

No earlier solution found for PC-14867. [Titov #2818](https://github.com/OpenRSI-Foundation/physics-commons/issues/2818) studies compatibility of different temporal families and protected records in PC-14213. I test a single family uniformly over its event algebra and its dynamical agreement with classical trajectories.

[Riedel, Zurek and Zwolak](https://arxiv.org/abs/1312.0331), [Redundant Records of the Past](https://arxiv.org/abs/2610.09845), and [Approximate Decoherence, Recoherence and Records](https://arxiv.org/abs/2601.19703) for history records and decoherence.

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A uniform record criterion for quasiclassical histories with growing alphabets. Whole selection question at given operational resolution. The rule allows equivalent coarse descriptions. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
