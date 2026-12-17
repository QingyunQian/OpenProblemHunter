# PC-90200 · Traces, symmetries and the threshold five

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90200) · [Proposal and previous results by Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/2079)

**Partial result for expert review.** Let $t(K)=3(K-1)/(2(K+1))$. At maximum degree four we obtain uniqueness and global synchronous convergence when $t(\kappa(G))+t(\kappa(\operatorname{Tr}_iG))\le1$ for every output leg $i$ of every Gram matrix. This includes an open set of entangled matrices beyond the earlier general bound and reaches five for scalar partial traces.

Independently, through condition number five every fixed point respects all compatible unitary symmetries, and symmetry differences decay under iteration. This threshold for invariance is sharp. Scalar commutants give global convergence to maximally mixed messages. Abelian commutants give uniqueness below five using the earlier diagonal theorem. The unrestricted problem is open.

* [Proof and examples](proof.md) gives the comparison, the two results and their scope.
* [check.py](check.py) checks 12,544 endpoint tables at rational parameter pairs and verifies the Pauli, GHZ and sharpness examples by exact arithmetic. See [output](output.txt).
* [replay_scalar.py](replay_scalar.py) is an additional replay of the proposers' scalar certificate used only for the abelian-commutant corollary. It replaces polynomial generation by integer grid interpolation and reuses the proposers' orbit and sign tests. See [scalar output](scalar-output.txt).
* [Work log](log.md) and [timestamped research records](trace/README.md) describe the investigation.

## Reproduction

The main controls use Python 3.10 or later and its standard library.

~~~sh
sha256sum -c SHA256SUMS
python3 -IS check.py
~~~

The additional replay uses NumPy (tested with 2.4.3) and the original [pinned verify.py](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/fb9c596438b2482c06d8aa18a34399dcbb4e3066/gram/verify.py). Save that file separately. The replay checks its SHA-256 digest before executing its definitions. It removes the FLINT import and substitutes the determinant function.

~~~sh
python3 -IB replay_scalar.py /path/to/verify.py
~~~

The new function evaluates the polynomial matrix $A$ in the [covariance argument](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/fb9c596438b2482c06d8aa18a34399dcbb4e3066/gram/covariance.md) at $0,\ldots,2d-2$ on every axis. The determinant has degree at most $2d-2$ per axis as proved there. For $r=2d-2$, the Lagrange basis polynomial at $i$ times $r!$ has coefficients given by expanding $(-1)^{r-i}\binom ri\prod_{j\ne i}(x-j)$. Exact divisibility is checked after each axis. All products up to the matrix entries fit in signed 64-bit integers by $Z,|\partial Z|,|\partial^2 Z|\le5\cdot7^4$ and grid coordinates at most six. The determinant and interpolation use Python integers. This confirms the finite certificate with a different coefficient calculation. The analytic parts require mathematical review.

## Attribution

The problem, prior contraction interval, diagonal uniqueness result and counterexample above five are from [Zhang and Cui's proposal materials](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/fb9c596438b2482c06d8aa18a34399dcbb4e3066/gram). The balanced trace-one comparison, partial-trace condition, symmetry decay and entangled examples are the results here. For broader context see [Midha et al., Theorem 1](https://arxiv.org/pdf/2604.21919v2) and [Tindall et al.](https://arxiv.org/pdf/2612.13693v1).

OpenAI GPT-6 in Codex assisted with research, derivation, computation and drafting. Original text and data are licensed CC BY 4.0. Original code is licensed Apache-2.0. The external verifier is linked separately.
