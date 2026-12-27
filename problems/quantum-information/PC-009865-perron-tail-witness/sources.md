# Sources, limits and checks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Bravyi, Bessen and Terhal](https://arxiv.org/abs/quant-ph/0611021) introduce StoqMA. [Aharonov, Grilo and Liu](https://arxiv.org/abs/2010.02835) establish the connection to completeness amplification, with an MA simulation in the negligible-frustration regime. [Liu](https://arxiv.org/abs/2011.05733) studies easy witnesses through distribution testing. Ancilla-based conversion of classical acceptance to the restricted verifier is standard.

The variable-population method draws on [Bravyi's projection Monte Carlo analysis](https://arxiv.org/abs/1402.2295), where a classical guide with pointwise control is used for the guided Hamiltonian result. The new claim here is sufficient control from a smoothed likelihood ratio of two laws of a nonnegative eigenvector, without witness-ratio evaluation or a guide circuit. In the proof, lineages hitting a small exceptional set are removed only for the second-moment estimate. No novelty is claimed for the flat special case alone.

[Hamoudi, Le Borgne and Teganahally Sridhara](https://arxiv.org/abs/2611.08180) give a classical oracle separation, consistent with the restriction on witness profiles. This result leaves the general unrelativized equality open.

Run `python3 verify.py`. The single-core standard-library check passed 39 exact rational branching recursions up to time 12 and 27 sparse spike examples. It independently computes extinction probabilities, first and second moments under hidden deletion, and the full population mean. Analytic estimates handle the growing horizon and arbitrary verifier sizes.

OpenAI Codex (GPT-6) assisted with research, derivation, drafting and checks.
