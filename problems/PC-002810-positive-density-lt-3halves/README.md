# [PC-2810] Solution: Transferring sharp periodic Lieb–Thirring bounds to the relative problem

For a scalar defect in any $d\ge1$, I give the transfer from the sharp periodic theorem to the relative inequality for $\gamma\ge3/2$. I also prove an equivalence at the semiclassical constant whenever $\gamma>1$ and $p=\gamma+d/2\ge2$ (also $\gamma=1$ for $d\ge2$). The comparison concerns validity at that specific constant. It does not compute the relative constant when the vacuum constant is larger.

Write $p=\gamma+d/2$, $C=(4\pi)^{-d/2}\Gamma(1+\gamma)/\Gamma(1+p)$. For real $V\in L^2\cap L^p$ and $\mu>0$ the relative bound is
$$R_\gamma(\mu,V)\le C\int[(\mu-V)_+^p-\mu^p+p\mu^{p-1}V]\,dx.$$
Here $R_1$ is the squared Hilbert–Schmidt norm with the perturbed weight in FLLS Definition 2.2 and Theorem 4.1. Higher moments integrate $R_1$ against the positive layer kernel. In one dimension the FLLS logarithmic condition holds at almost every layer by integrating the moving Fourier singularity. No assertion at exceptional individual levels is needed.

The proof takes FGL Theorem 1.1 and equations (1.4)–(1.5) as input, as suggested by the reviewer. The added argument copies a finite-rank variational trial at each fixed energy to all twisted cells with a blockwise Gram correction. This proves a uniform-in-twist lower limit. The exact free and first-variation subtractions cancel the bulk before Fatou. The reverse direction follows by taking the chemical potential to zero. This gives equivalence of semiclassical validity, including in the overlapping subcritical range, without settling the open vacuum constants.

The previous Lemma 3 and its determinant, threshold and spectral-shift arguments are withdrawn, together with the old lifting proof and subcritical numerical bounds. The new proof uses no channel decomposition. The linked historical trajectory predates this replacement. Codex assisted with the revision.

See [proof.md](proof.md). Run `python3 -B verify_all.py` with NumPy for finite consistency checks. The proof is analytic.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
