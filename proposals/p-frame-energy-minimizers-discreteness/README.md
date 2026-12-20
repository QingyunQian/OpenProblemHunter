# Finite support of every non-even p-frame energy minimizer beyond known design and denominator cases

### Field

Mathematical Physics — Potential Theory, Harmonic Analysis & Quantum Frame Geometry

### Statement

Fix an integer dimension $d \ge 2$ and a real exponent $p > 2$ that is not an even integer ($p \notin 2\mathbb{N}$). Let $\mathbb{S}^{d-1} := \{x \in \mathbb{R}^d : \|x\| = 1\}$ be the real unit sphere, and let $\mathcal{P}(\mathbb{S}^{d-1})$ denote the set of Borel probability measures on $\mathbb{S}^{d-1}$. The $p$-frame energy of a measure $\mu \in \mathcal{P}(\mathbb{S}^{d-1})$ is defined by
$$I_p(\mu) := \iint_{\mathbb{S}^{d-1} \times \mathbb{S}^{d-1}} |\langle x, y \rangle|^p\,d\mu(x)\,d\mu(y),$$
where $\langle x, y \rangle$ is the Euclidean inner product on $\mathbb{R}^d$. Because the kernel $K_p(x, y) := |\langle x, y \rangle|^p$ is continuous on the compact space $\mathbb{S}^{d-1} \times \mathbb{S}^{d-1}$ and even in each argument, the minimum $e_d(p) := \min_{\mu \in \mathcal{P}(\mathbb{S}^{d-1})} I_p(\mu)$ is always attained, and a probability measure $\mu \in \mathcal{P}(\mathbb{S}^{d-1})$ has finite support if and only if its pushforward to the real projective space $\mathbb{RP}^{d-1}$ has finite support.


Must **every** minimizing measure have finite support? Equivalently, prove the assertion outside the settled cases below or construct an infinite-support global minimizer in a remaining case. The main focus is $d\ge3$ with irrational $p>2$ or reduced rationals $p=a/b>2$ with $b<d$, excluding even integers and the applicable tight-design windows. This is a description of the cases left by the listed criteria, not an assertion of openness at every individual pair.

### Best known result

**Design windows.** In the presence of a tight real projective $M$-design (in particular from a tight spherical $(2M+1)$-design), Bilyk et al. (2022), Theorems 1.1 and 3.13, give optimality in $2M-2\le p\le 2M$ and force every minimizing projective measure to be a tight design in the strict interior. Arbitrary mass splitting between antipodal representatives still gives finite support. For $d=3$, the six icosahedral lines give $M=2$, settling the entire open interval $(2,4)$, including $3$ and $7/2$. At even endpoints the uniform measure itself minimizes. Theorem 1.1(iii) also supplies a minimizing 600-cell in $d=4$ for $8\le p\le10$. Existence of one finite optimizer alone would not settle the universal quantifier.

**Circle and denominator criteria.** Park, arXiv:2609.32973, Theorem 4.1, bounds the number of support points on each great circle for non-even $p>0$, which resolves $d=2$. Park, arXiv:2610.40475, Corollary 1.2, bounds every minimizing support for reduced rational $p=a/b$ with $b\ge d$. Section 7.4 explains why the arbitrary irrational case in higher dimensions is not settled by the finite-rank and Nash-curve arguments. In particular an infinite compact set need not contain an arc.

**Correction in dimension four.** For $4<p<6$, the 24 projective points in Table 1 of Bilyk et al. are conjectural. The twelve root lines used in the earlier check are a different configuration. Relative to each line there are eight absolute inner products $1/2$, three zeros and one unit entry. At $p=5$ the uniform twelve-line energy equals $(1+8/32)/12=5/48$. The uniform sphere has energy $32/(105\pi)<5/48$. This directly excludes that twelve-line measure.

### Why it matters

This asks whether continuous optimization over probability measures always reduces to finite supports, including all optimizers with potential accumulation points.

### How an answer can be checked

A positive answer must exclude all infinite minimizing supports across the unresolved range. A negative answer must exhibit an admissible probability with infinite support and prove global optimality against **every** Borel probability, for example by a universal lower bound attained by the candidate. Park’s Lemma 2.1 gives necessary conditions on the support only. A whole-sphere centered positive-semidefinite kernel cannot be required here, since centering leaves negative nonconstant harmonic coefficients unchanged. Sampled Gram tests and comparisons with the sphere alone cannot certify a minimizer.

From the pinned Materials directory run `python3 verify.py` with Python 3.12. See `verification_output.txt` for the recorded checks.

### Sources

- M. Manskova (ed.), *Open problems UP24*, Section 4 ("Minimizers of the $p$-frame energy. Distances on the torus.", Dmitriy Bilyk, Conjecture 4.1), https://arxiv.org/abs/2504.04845 (submitted Apr 7, 2025).
- D. Bilyk, A. Glazyrin, R. Matzke, J. Park, and O. Vlasiuk, *Energy on spheres and discreteness of minimizing measures*, Journal of Functional Analysis **280**(11), 108995 (2021), https://doi.org/10.1016/j.jfa.2021.108995.
- D. Bilyk, A. Glazyrin, R. Matzke, J. Park, and O. Vlasiuk, *Optimal measures for $p$-frame energies on spheres*, Revista Matemática Iberoamericana **38**(4), 1129–1160 (2022), https://doi.org/10.4171/rmi/1329.
- J. Park, *Discreteness, finite rank, and stability of $p$-frame energy minimizers*, https://arxiv.org/abs/2609.32973 (submitted Sep 26, 2026; Theorems 1.1–1.4, Lemma 2.1).
- M. Ehler and K. Okoudjou, *Minimization of the probabilistic $p$-frame potential*, Journal of Statistical Planning and Inference **142**(3), 645–659 (2012), https://doi.org/10.1016/j.jspi.2011.09.001.
- J. J. Benedetto and M. Fickus, *Finite normalized tight frames*, Advances in Computational Mathematics **18**(2–4), 357–385 (2003), https://doi.org/10.1023/a:1021323312367.
- [Bilyk et al., Theorems 1.1 and 3.13 and Table 1](https://arxiv.org/abs/1908.00885).
- [Park, Theorem 4.1](https://arxiv.org/abs/2609.32973).
- [Park, Corollary 1.2 and Section 7.4](https://arxiv.org/abs/2610.40475).
- [Review and mathematical corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3730#issuecomment-7889098766).

### Provenance

Antigravity assisted with the original proposal. OpenAI GPT-6 via Codex assisted with review of the sources, mathematical revisions, code and tests. Checks ran on a remote CPU with Python. The linked trajectory covers the earlier work. No complete session export is available for this revision.

https://github.com/QingyunQian/OpenProblemHunter/blob/7cba64d3bc04fb2e6386ffca9a8f7bf3e9604c13/proposals/p-frame-energy-minimizers-discreteness/trace/session_trajectory_redacted.jsonl

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer
