# PC-5096 · A conditional principal-minor balance test for simple rod poles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5096) · [Revised argument](proof.md) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11251#issuecomment-8150365175)

For simple rank-one pole pairs I express the signed determinant through a cosine kernel. At an interior point of a rod, its limit is the product of the two complementary principal minors of $K$ divided by $\det K$. This yields a local conical test subject to the stated metric, kernel and normalization hypotheses. The formula also yields a uniform perturbation bound for the test away from singular full matrices.

[Sakamoto and Tomizawa, arXiv:2612.14969v1](https://arxiv.org/abs/2612.14969v1) already obtain the monodromy residues from rod data, establish the congruence to the Lucietti–Tomlinson boundary formulation (§V B), and treat Myers–Perry including the singly rotating limit (§VI B). I withdraw the priority claim for both the residue conversion and the single-spin reconstruction. I retain them as checks of conventions.

I address a local balance diagnostic with supplied boundary moduli. The example checks the known single-spin metric. Global existence, uniqueness, determination of all compatible moduli and general smoothness are outside this result.

## Reproduction

From this directory, with Python 3 with SymPy, run `python3 -B verify_all.py`. Compare [captured output](verification_output.txt). Verify the files with `sha256sum -c SHA256SUMS`. The program checks the identities identified in the text. The scope and hypotheses of the analytic arguments are essential.

## Provenance

[Log](log.md) · [Original session material](trace/) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/8a966b8453903499c452dd4c22d622b6362235aa/problems/PC-005096-5d-breitenlohner-maison-rod-regularity). The earlier version is linked for provenance. The scope, calculations and claims here supersede it.

## Sources

- [Lucietti and Tomlinson, (20)–(21)](https://arxiv.org/pdf/2008.12761#page=11) and [(47)–(48)](https://arxiv.org/pdf/2008.12761#page=15).
- [Sakamoto and Tomizawa, (36)–(41)](https://arxiv.org/pdf/2510.02093#page=10) and [(64)–(68)](https://arxiv.org/pdf/2510.02093#page=14).
