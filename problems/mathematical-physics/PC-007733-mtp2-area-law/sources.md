# Sources, comparison and checks

* [PC-007733](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7733) asks for all uniquely gapped three-dimensional spin boxes. This contribution handles nonnegative amplitudes with an MTP2 Born distribution, including gapped ferromagnetic transverse-field Ising models with site-dependent fields.
* [Aizenman and Warzel, Entanglement Entropy Bounds for Pure States of Rapid Decorrelation](https://doi.org/10.1007/s00220-025-05324-3), remarks following Corollary 4.7 and Secs. 6–7, provide the FKG and quantum Ising background. The remarks following (4.17) distinguish the general regular-cut logarithmic loss from the special strict cylinder result. The new argument uses coherent conditional rotations and charges each entropy increment to a mean change in a single conditional distribution. This gives a strict bound on arbitrary subsets, with no regularity assumption.
* [Fallat et al., Total positivity in Markov structures](https://arxiv.org/abs/1510.01290) gives the standard marginalization, conditioning and association properties. [Winter, Lemma 2](https://arxiv.org/pdf/1507.07775) supplies the continuity estimate independent of the size of the conditioning system. [Nachtergaele and Sims](https://arxiv.org/abs/math-ph/0506030) supply exponential clustering. These results are used as established inputs.

## Verification log

Ran `python3 verify.py` using the Python standard library on one CPU core. The average conditional variation inequalities passed for 240 binary and 24 ternary choices of a pair and conditioning set. These checks use exact rational laws with a hidden spin marginalized out. The vector-distance comparison uses floating point. The crossing count passed for all 256 subsets of a 2 by 2 by 2 box. The general theorem is analytic.

OpenAI Codex (GPT-6) assisted with primary-source comparison, proof development, writing and verification.
