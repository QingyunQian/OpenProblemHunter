# Sources and verification for PC-002303

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- [Pippenger](https://doi.org/10.1109/TIT.2003.809569) established the closed cone for three parties. [Christandl, Durhuus and Wolff](https://arxiv.org/pdf/2306.00199), Sec. I and Theorem 1, address exact realization near the tip and provide the positive half-cone background. The new part is the classification on all the negative-$m$ two-dimensional faces, with the sharp qubit exception.
- [Deschamps, Nechita and Pellegrini](https://arxiv.org/pdf/1509.06543), Prop. 7.2, supplies the qubit unitary structure, rederived in the proof. [Rather et al.](https://arxiv.org/abs/2104.05122) supplies the six-level AME construction and describes the Euler exception.
- Literature and [Open Quantum Problems E13](https://openquantumproblems.com/p/E13) were checked for exact boundary results. No equivalent five-independence criterion was identified in this search. This is a limited comparison, not a claim to have solved the other faces.

## Verification

A single remote CPU process ran `python3 verify.py` with the standard library. Result was `PASS 7 coordinate directions, 5 odd-order AMEs, 3 Bell-control constructions`. Integer partial traces test every required marginal, including both signs of Bell superpositions. Nonexistence and the general dimension statement rely on the proof, not the samples.

## AI assistance

OpenAI Codex assisted with source review, the proof, manuscript preparation and exact computational checks. No independent human or formal proof verification is asserted.
