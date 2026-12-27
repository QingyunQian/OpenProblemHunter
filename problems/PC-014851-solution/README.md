# PC-14851 · Singularity of the Euclidean terminal sine–Gordon field up to 8π and the vertex moment condition

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014851/) · **full solution**

For every nonzero real smooth activity compactly supported inside the domain, the Wick heat-cutoff finite-volume Euclidean sine–Gordon field is mutually singular with the zero-Dirichlet GFF throughout 6π ≤ β² < 8π. This rules out the proposed density. The proof estimates a stopped log likelihood, then transfers separation to the terminal field through a common Gaussian conditional kernel. It also treats the vertex question both with and without smooth-shift covariance.

I use the ultraviolet construction of Bonnefont, Rajamäki and Vargas. The new singularity argument concerns the field itself and includes signed activity. No integrable smooth-shift vertex with the Wick mean exists. If only measurability and mixed moments off the diagonals are required, a nonlocal realization exists by a separate construction. It is not a Wick limit and cannot yield the requested density.

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Bonnefont, Rajamäki and Vargas, arXiv:2610.32927v1](https://arxiv.org/abs/2610.32927v1), particularly Proposition 3.2, Lemma 5.2 and Section 6. The construction and analytic estimates used here are theirs.
- [Garban and Kupiainen, arXiv:2502.02554v3](https://arxiv.org/abs/2502.02554v3), moment problem and hierarchical singularity.
- [Meyer, arXiv:2607.20632](https://arxiv.org/abs/2607.20632), earlier range and discussion of singularity.
- [Lacoin, arXiv:2011.08033](https://arxiv.org/abs/2011.08033), phase III background.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
