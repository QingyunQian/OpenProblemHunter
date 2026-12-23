# PC-5204 · Infinite mean critical boundary in the periodic excitation metastate, even after taking the local limit first

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Existence of zero-density unbounded critical droplets in short-range Edwards-Anderson Ising spin glasses](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5204)

**Partial result**. A necessary heavy-tail law for finite critical boundaries, in every dimension $`d\ge2`$ for periodic excitation limits. It also applies to any translation-covariant excitation law equivariant under finite spin gauges with the standard one-bond update.

Let $`S`$ count the bonds in a critical boundary rooted at a uniformly chosen positive coordinate edge at the origin. For $`p=d/(d-1)`$, $`\mathbb E\min(S^p,R^d)\ge c_d R`$ and $`\mathbb E\min(S,R^{d-1})\ge c'_d\log R`$. The mean boundary in the infinite-volume law is infinite. Under cubic symmetry this holds for each orientation.

Infinite expectation is compatible with almost sure finiteness. The result does not decide the atom at infinity asked for in the question.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
