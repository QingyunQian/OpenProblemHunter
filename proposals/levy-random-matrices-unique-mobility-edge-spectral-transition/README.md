# GOE and Poisson local eigenvalue statistics across the Lévy mobility edge for 0 < α < 1

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Fix a stability exponent $\alpha \in (0, 1)$ and let $H_N = (H_{ij})_{1 \le i, j \le N}$ be an $N \times N$ real symmetric **$\alpha$-stable Lévy random matrix** (Cizeau and Bouchaud, *Phys. Rev. E* **50**, 1994), defined by
$$H_{ij} = H_{ji} = N^{-1/\alpha} Z_{ij} \qquad (1 \le i \le j \le N),$$
where $\{Z_{ij}\}_{1 \le i \le j \le N}$ are independent and identically distributed symmetric $\alpha$-stable random variables with characteristic function $\mathbb{E}[e^{it Z_{ij}}] = \exp(-|t|^\alpha)$ (so entries have infinite mean and infinite variance, with heavy power-law tails $\mathbb{P}(|Z_{ij}| > u) \sim c_\alpha u^{-\alpha}$ as $u \to \infty$). As $N \to \infty$, the empirical spectral distribution of $H_N$ converges weakly in probability to a deterministic symmetric heavy-tailed probability measure $\mu_\alpha$ supported on all of $\mathbb{R}$ (Ben Arous and Guionnet, *Commun. Math. Phys.* **278**, 2008), and the local weak limit of $H_N$ is a heavy-tailed self-adjoint random operator $\mathbf{T}$ on the Poisson Weighted Infinite Tree (PWIT) (Bordenave, Caputo, and Chafaï, *Ann. Probab.* **39**, 2011; Bordenave and Guionnet, *Probab. Theory Relat. Fields* **157**, 2013).

Put $c_\alpha=2\Gamma(\alpha)\sin(\pi\alpha/2)/\pi$. Use Aggarwal–Bordenave–Lopatto (ABL), Definition 2.13, on $H_N/c_\alpha^{1/\alpha}$, with positive stable inputs satisfying $\mathbb E e^{-tS_i}=\exp[-\Gamma(1-\alpha/2)t^{\alpha/2}]$. Denote its unit-tail positive root by $u_\alpha$ and set $E_{\rm mob}=c_\alpha^{1/\alpha}u_\alpha$. With $x_j^{(N)}$ the eigenvalues of the **original** $H_N$ and $\rho_\alpha$ its limiting density, fix any finite $E$ where $\rho_\alpha$ is continuous and strictly positive finite, with $|E|\ne E_{\rm mob}$. Is it true for every such $\alpha,E$ that
$$\sum_{j=1}^N\delta_{N\rho_\alpha(E)(x_j^{(N)}-E)}$$
converges in law in the vague topology to the unit-intensity GOE bulk process (Sine$_1$) inside the edge and a unit-rate Poisson process outside?

## Best known result

Lopatto (September 2026, Theorem 1.1 and Corollary 1.2) settles positive-root uniqueness for all these exponents and the eigenvector transition in the averaged sense of ABL Definition 2.20. The central GOE result of arXiv:1806.07363, Theorem 2.5, has a countable exceptional set of exponents. In the unit-tail convention, ABL Theorem 2.17 gives, with positive constants, $c/(1-\alpha)<u_\alpha<c^{-1}/(1-\alpha)$ near one. For small $\alpha$ and $L=|\log\alpha|$ it gives
$$(L^{-1}-C\log L/L^2)^{2/\alpha}\le u_\alpha\le (L^{-1}+C\log L/L^2)^{2/\alpha}.$$
These inequalities do not specify an asymptotic ratio for the root.

## Why it matters

Averaged localization of eigenvectors and local correlations of eigenvalues probe different aspects of a mobility edge. The proposed limit tests spectral repulsion in the bulk at a fixed energy.

## How an answer can be checked

Prove the stated point-process convergence on both sides, for example by convergence of Laplace functionals for all nonnegative continuous compactly supported tests. A rigorous counterexample at one admissible fixed pair suffices. The checks evaluate quadratic-root identities, a band-center formula, finite gap ratios and inverse participation ratios, and comparison functions only.

## Sources

- P. Cizeau and J.-P. Bouchaud, *Theory of Lévy matrices*, Phys. Rev. E **50**(3), 1810–1822 (1994), https://doi.org/10.1103/physreve.50.1810.
- A. Soshnikov, *Poisson statistics for the largest eigenvalues of Wigner random matrices with heavy tails* (2004), https://arxiv.org/abs/math/0405090.
- G. Ben Arous and A. Guionnet, *The spectrum of heavy tailed random matrices*, Commun. Math. Phys. **278**, 715–751 (2008), https://doi.org/10.1007/s00220-007-0389-x.
- C. Bordenave, P. Caputo, and D. Chafaï, *Spectrum of large random reversible Markov chains: Heavy-tailed weights on the complete graph*, Ann. Probab. **39**(4), 1544–1590 (2011), https://doi.org/10.1214/10-aop587.
- C. Bordenave and A. Guionnet, *Localization and delocalization of eigenvectors for heavy-tailed random matrices*, Probab. Theory Relat. Fields **157**, 885–953 (2013), https://doi.org/10.1007/s00440-012-0473-9.
- E. Tarquini, G. Biroli, and M. Tarzia, *Level statistics and localization transitions of Lévy matrices*, Phys. Rev. Lett. **116**(1), 010601 (2016), https://doi.org/10.1103/physrevlett.116.010601, https://arxiv.org/abs/1507.00296.
- C. Monthus, *Localization transition in random Lévy matrices: multifractality of eigenvectors in the localized phase and at criticality* (2016), https://arxiv.org/abs/1606.03241.
- C. Bordenave and A. Guionnet, *Delocalization at small energy for heavy-tailed random matrices*, Commun. Math. Phys. **354**, 115–159 (2017), https://doi.org/10.1007/s00220-017-2914-x, https://arxiv.org/abs/1603.08845.
- A. Aggarwal, P. Lopatto, and H.-T. Yau, *GOE statistics for Lévy matrices*, J. Eur. Math. Soc. **23**(11), 3707–3800 (2021), https://doi.org/10.4171/jems/1089, https://arxiv.org/abs/1806.07363.
- A. Aggarwal, P. Lopatto, and J. Marcinek, *Eigenvector statistics of Lévy matrices*, Ann. Probab. **49**(4), 1778–1846 (2021), https://doi.org/10.1214/20-aop1493, https://arxiv.org/abs/2002.09355.
- A. Aggarwal, C. Bordenave, and P. Lopatto, *Mobility edge for Lévy matrices* (2022/2023), https://arxiv.org/abs/2210.09458.
- C. Bordenave, A. Guionnet, and C. Male, *Large deviations for macroscopic observables of heavy-tailed matrices* (2024), https://arxiv.org/abs/2409.14027.
- Patrick Lopatto, [Uniqueness of the mobility edge for Lévy matrices](https://doi.org/10.17615/6mpx-gg15), Theorem 1.1 and Corollary 1.2.

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
