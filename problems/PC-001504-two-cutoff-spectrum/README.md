# A two-cutoff certificate in spacetime dimensions three and four (Partial Result)

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1504](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1504) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial result (rigorous error-certified Gaussian benchmark).** Provides computable, non-perturbative two-cutoff upper and lower spectral-gap enclosures ($e_K$ for omitted angular-momentum shells $l > K$ and $\eta_N$ for omitted Fock-space occupation states $H_0 > N$) for a free real conformal scalar on $\mathbb{R} \times S^{d-1}_R$ ($d = 3, 4$) deformed by a smooth spatially varying mass $0 < v \le V(x) \le B$.

**Scope and relation to `arXiv:1409.1581`.** Because the mass deformation $\frac{1}{2}\int V(x):\phi^2(x):$ is quadratic, the deformed theory is **Gaussian** and exactly solvable by one-particle diagonalization; this submission does **not** settle interacting QFTs or UV counterterms. Using the free massive scalar flow as a controlled Hamiltonian-truncation test with known exact spectrum was already done by **Hogervorst, Rychkov, and van Rees** (*Phys. Rev. D* **91**, 025005 (2015), `arXiv:1409.1581`, Sec. 6). The new certified element here is the explicit non-perturbative two-cutoff gap enclosure $(e_K, \eta_N)$ covering spatially varying mass profiles $V(x)$ in $d = 3, 4$.

## Sources and relation to previous results

No earlier submission found on PC-1504. Builds on:
- M. Hogervorst, S. Rychkov, and B. C. van Rees, *A cheap alternative to the lattice?*, Phys. Rev. D **91**, 025005 (2015), [arXiv:1409.1581](https://arxiv.org/abs/1409.1581), Sec. 6.
- [Hamiltonian truncation background](https://arxiv.org/abs/2003.00018).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. OpenAI Codex assisted with literature review, mathematical development, checks and writing; subsequent revision withdrew the full-solution framing, recast the submission as a partial result (rigorous error-certified Gaussian benchmark), and explicitly credited Hogervorst, Rychkov & van Rees (`arXiv:1409.1581`, Sec. 6).

Run `python3 -O check.py` with Python 3.10 or later (standard library only). The outputs should match `check_output.txt`. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
