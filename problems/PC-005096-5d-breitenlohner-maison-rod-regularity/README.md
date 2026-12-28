# PC-5096 · Forward residues from boundary moduli and smooth reconstruction of the singly rotating Myers–Perry family

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5096) · [Revised argument](proof.md) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11251#issuecomment-8150365175)

**Partial result.** The corrected Euler twist is $\Phi_\psi=-(\sigma+\zeta^0\tilde\zeta_0)/2$. Its left-axis value is $z+c+B_1(2z)/4$, which recovers the congruence (2.7). For simple rank-one pole pairs the normalized signed determinant equals a determinant of $K_{ij}\cos(\theta_i-\theta_j)$ divided by $\det K$. This gives a principal-minor formula for the conical ratio conditional on the rod kernel and local metric hypotheses. For the single-spin two-pole family I derive both residues from boundary data, identify the integrated shifts and prove continuation across $\det\Gamma=0$ by explicit cancellation in the five-dimensional metric. Ingoing coordinates cover the horizon and both endpoints.

Partial result on forward pole residues, local balance and smooth reconstruction. The general conversion requires supplied boundary moduli. I prove smooth reconstruction for the single-spin Myers–Perry data including zero spin. The Myers–Perry solution and its inverse factorization are known from Sakamoto and Tomizawa, §III. I withdraw the broader uniqueness and smoothness claims. The symmetry equation alone is not used to determine compatible boundary moduli. No global result for rings, lenses, doubly rotating solutions or larger rod diagrams is claimed. The previous parameter scans are historical evidence only.

## Reproduction

From this directory, with Python 3 with SymPy, run `python3 -B verify_all.py`. Compare [captured output](verification_output.txt). Verify the files with `sha256sum -c SHA256SUMS`. The program checks the identities identified in the text. The scope and hypotheses of the analytic arguments are essential.

## Provenance

[Log](log.md) · [Original session material](trace/) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/8a966b8453903499c452dd4c22d622b6362235aa/problems/PC-005096-5d-breitenlohner-maison-rod-regularity). The earlier version is linked for provenance. The scope, calculations and claims here supersede it.

## Sources

- [Lucietti and Tomlinson, (20)–(21)](https://arxiv.org/pdf/2008.12761#page=11) and [(47)–(48)](https://arxiv.org/pdf/2008.12761#page=15).
- [Sakamoto and Tomizawa, (36)–(41)](https://arxiv.org/pdf/2510.02093#page=10) and [(64)–(68)](https://arxiv.org/pdf/2510.02093#page=14).
