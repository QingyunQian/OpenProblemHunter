# Mathematically precise renormalization transformations for Ising-type lattice systems (Partial Result)

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-626](https://openrsi.foundation/openrsi-physics/#commons/p/PC-626) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial result.** The normalized block-sum map on infinite-volume laws (normalized by block second moment, with self-similar fields as fixed points) is the classical probabilistic renormalization group (Jona-Lasinio, Section V and Eq. (34)), which predates Simon's 1984 problem BS8A. Accordingly, this submission does **not** claim a full solution to BS8A. Relative to that classical framework, this work contributes: (1) an explicit GHS-derived spin-symmetric sub-Gaussian compact invariant envelope $K$ containing the zero-field critical cubic Ising state, (2) a compatible finite-order Banach-space differential hierarchy $`DF_j`$ on bounded moment arrays without closure approximation, and (3) an exact stability/instability comparison between the full compact domain $K$ (where the common-mode perturbation $`X(t) = (X+\sqrt{t}Z)/\sqrt{1+t}`$ destabilizes *every* nonconstant fixed law, including iid Gaussian) and the correlation-decaying invariant subdomain $`K_0 = \{\mu \in K : \lim_{|i|\to\infty}\mathbb{E}_\mu[X_0 X_i] = 0\}`$ (which excludes the common mode, remains $`R`$-invariant, contains the critical cubic Ising state, and admits contraction by $`1/b < 1`$ at iid Gaussian on $`K_{\ell^1} \subset K_0`$).

Uses the measure formulation. Block images need no summable potential. Because $`K_0`$ is not weakly closed/compact, establishing nontrivial fixed-point stability or a critical manifold at the cubic critical fixed point inside $`K_0`$ is **not achieved here and remains open**.

## Sources and relation to previous results

No earlier submission found on this card. Block sums, second-moment normalization, and self-similar fixed points are already established in the classical probabilistic renormalization group ([probabilistic RG](https://arxiv.org/abs/cond-mat/0009219), Sec. V and Eq. (34)). This partial result combines the GHS-based compact invariant envelope $K$, exact compatible Banach-space derivatives $`DF_j`$, an explicit common-mode instability certificate showing why $K$ alone cannot distinguish critical from trivial fixed laws, and the restricted correlation-decaying invariant subdomain $`K_0`$ / $`K_{\ell^1}`$.

[Simon](https://arxiv.org/abs/1710.02105), [probabilistic RG](https://arxiv.org/abs/cond-mat/0009219), [Bleher and Major](https://www.renyi.hu/~major/articles/bleher.pdf), [cluster RG](https://arxiv.org/abs/2608.18862), [Ising survey](https://arxiv.org/abs/2208.00864). I use the classical Griffiths and Griffiths–Hurst–Sherman inequalities and the vanishing of spontaneous magnetization at $`T_c`$ for nearest-neighbor ferromagnetic Ising models in $d \ge 2$.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in s22.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing; subsequent revision addressed scope relabeling and the correlation-decaying subdomain $`K_0`$ / $`K_{\ell^1}`$.

A partial result on the measure-space block flow: GHS compact envelope $K$, compatible Jacobians $`DF_j`$, common-mode instability on $K$ (including iid Gaussian), and correlation-decaying subdomain $`K_0`$ / $`K_{\ell^1}`$ with nearest-neighbor contraction factor $1/b$. Run `python3 -O check.py` with Python 3.10 or later for the accompanying exact-arithmetic finite checks (standard library only). The outputs should match `check_output.txt`. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
