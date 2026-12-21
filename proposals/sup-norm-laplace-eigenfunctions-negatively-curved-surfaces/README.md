# Is there a power saving in the sup norm of every eigenfunction on each closed negatively curved surface?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

For every fixed connected closed smooth Riemannian surface $(M,g)$ with strictly negative Gaussian curvature everywhere, do there exist $\delta(M,g)>0$ and $C(M,g)<\infty$ such that
$$\|\psi\|_\infty\le C(M,g)\lambda^{1/2-\delta(M,g)}$$
for all $\lambda\ge1$ and every complex $L^2(M,dV_g)$ unit vector in the exact eigenspace of $-\Delta_g$ at eigenvalue $\lambda^2$? The constants are uniform over the whole unit sphere of every multiple eigenspace. The surface and metric may affect the constants.

## Best known result

- **Universal and non-positive-curvature benchmarks:**
  - Hörmander (*Acta Math.* **121**, 193–218, 1968) and Sogge (*J. Funct. Anal.* **77**, 123–138, 1988; *Hangzhou Lectures*, Princeton Univ. Press, 2017) proved the sharp general-manifold $L^\infty$ bound $\|\psi_\lambda\|_{L^\infty} \lesssim \lambda^{(n-1)/2}$ ($\lambda^{1/2}$ for $n = 2$), saturated by zonal spherical harmonics on $S^n$.
  - Bérard (*Math. Z.* **155**, 249–276, 1977) proved the universal logarithmic saving $\|\psi_\lambda\|_{L^\infty} \lesssim \lambda^{(n-1)/2}/\sqrt{\log \lambda}$ on any compact manifold without conjugate points (including all negatively curved surfaces), using the wave parametrix on the universal cover up to the Ehrenfest time $c \log \lambda$.
  - Donnelly (*J. Funct. Anal.* **187**, 247–261, 2001) proved that if a compact manifold has maximal-order $L^\infty$ growth, it must carry strong geometric refocusing; Hassell and Tacy (*Forum Math.* **27**, 1435–1451, 2015) and Blair and Sogge (*J. Differential Geom.* **109**, 189–221, 2018; *Invent. Math.* **217**, 703–748, 2019) established logarithmic improvements in $L^p(M)$ norms for $2 < p \le \infty$ under nonpositive curvature via Toponogov's theorem and microlocal Kakeya–Nikodym estimates.
  - Canzani and Galkowski (*Duke Math. J.* **168**, 2991–3055, 2019; *J. Differential Geom.* **124**, 443–522, 2023) developed geodesic-beam methods proving logarithmic $L^\infty$ improvements under weak non-looping dynamical assumptions and quantifying explicit defect-measure constraints.
- **Arithmetic Hecke–Maass forms and recent 2026 progress:**
  - Iwaniec and Sarnak (*Ann. Math.* **141**, 301–320, 1995) proved $\|\psi_\lambda\|_{L^\infty} \ll_\varepsilon \lambda^{5/12 + \varepsilon}$ for Hecke–Maass eigenfunctions on compact arithmetic hyperbolic surfaces (saving $1/12$ over $1/2$) and posed the sup-norm conjecture $\|\psi_\lambda\|_{L^\infty} \ll_\varepsilon \lambda^\varepsilon$. Subsequent arithmetic advances obtained power savings in the *level* or *volume* aspect (e.g., Blomer and Holowinsky, *Invent. Math.* **179**, 645–681, 2010), while the eigenvalue-aspect exponent $5/12$ on fixed compact arithmetic surfaces remains unbeaten.
  - Recent 2026 developments obtain power savings in *special* settings: Hou and Huang (`arXiv:2602.05697`, 2026) gave a microlocal Kakeya–Nikodym proof of power-saving $L^6$ bounds for arithmetic congruence Hecke–Maass forms, and Chabert and Lefeuvre (`arXiv:2603.12177`, 2026) obtained polynomially improved $L^\infty$ bounds for *magnetic* Laplacians on hyperbolic surfaces at the critical magnetic energy (where horocyclic dynamics replace geodesic flow). For the ordinary Laplace–Beltrami operator $-\Delta_g$ on compact non-arithmetic negatively curved surfaces, **no polynomial saving $\lambda^{1/2 - \delta}$ ($\delta > 0$) is known**.

## Why it matters

The square of this norm measures the largest probability density in a stationary quantum state. A bound for a chosen basis can miss concentrated superpositions in a multiple eigenspace. The question asks whether negative curvature always forces a power saving relative to the general surface bound.

## How an answer can be checked

A proof must establish this statement with some positive saving on each surface. A disproof must exhibit one fixed admissible surface and exact normalized eigenfunctions at frequencies $\lambda_j\to\infty$ with $\limsup_j\log\|\psi_j\|_\infty/\log\lambda_j=1/2$. This is equivalent to failure by the universal upper bound and compactness of bounded-frequency unit spheres. A result for one surface, joint Hecke eigenfunctions alone, or a logarithmic saving is a milestone. Subpolynomial growth would suffice but is stronger than requested. The example computations do not test the uniform quantifier.

## Sources

- L. Hörmander, *The spectral function of an elliptic operator*, Acta Math. **121**, 193–218 (1968), https://doi.org/10.1007/bf02391913.
- P. H. Bérard, *On the wave equation on a compact Riemannian manifold without conjugate points*, Math. Z. **155**, 249–276 (1977), https://doi.org/10.1007/bf02028444.
- C. D. Sogge, *Concerning the $L^p$ norm of spectral clusters for second-order elliptic operators on compact manifolds*, J. Funct. Anal. **77**(1), 123–138 (1988), https://doi.org/10.1016/0022-1236(88)90081-x.
- H. Iwaniec and P. Sarnak, *$L^\infty$ norms of eigenfunctions of arithmetic surfaces*, Ann. Math. **141**(2), 301–320 (1995), https://doi.org/10.2307/2118522.
- H. Donnelly, *Bounds for eigenfunctions of the Laplacian on compact Riemannian manifolds*, J. Funct. Anal. **187**(1), 247–261 (2001), https://doi.org/10.1006/jfan.2001.3817.
- V. Blomer and R. Holowinsky, *Bounding sup-norms of cusp forms of large level*, Invent. Math. **179**, 645–681 (2010), https://doi.org/10.1007/s00222-009-0228-0.
- A. Hassell and M. Tacy, *Improvement of eigenfunction estimates on manifolds of nonpositive curvature*, Forum Math. **27**(3), 1435–1451 (2015), https://doi.org/10.1515/forum-2012-0176.
- C. D. Sogge, *Hangzhou Lectures on Eigenfunctions of the Laplacian*, Annals of Mathematics Studies **188**, Princeton University Press (2017), https://doi.org/10.23943/princeton/9780691160757.001.0001.
- M. D. Blair and C. D. Sogge, *Concerning Toponogov's theorem and logarithmic improvement of estimates of eigenfunctions*, J. Differential Geom. **109**(2), 189–221 (2018), https://doi.org/10.4310/jdg/1527040871.
- M. D. Blair and C. D. Sogge, *Logarithmic improvements in $L^p$ bounds for eigenfunctions at the critical exponent in the presence of nonpositive curvature*, Invent. Math. **217**, 703–748 (2019), https://doi.org/10.1007/s00222-019-00873-6.
- Y. Canzani and J. Galkowski, *On the growth of eigenfunction averages: Microlocalization and geometry*, Duke Math. J. **168**(16), 2991–3055 (2019), https://doi.org/10.1215/00127094-2019-0020.
- Y. Canzani and J. Galkowski, *Improvements for eigenfunction averages: An application of geodesic beams*, J. Differential Geom. **124**(3), 443–522 (2023), https://doi.org/10.4310/jdg/1689262062.
- J. Hou and X. Huang, *$L^q$-norm bounds for arithmetic eigenfunctions via microlocal Kakeya–Nikodym estimate* (2026), https://arxiv.org/abs/2602.05697.
- A. Chabert and T. Lefeuvre, *Zonal states and improved $L^\infty$ bounds for eigenfunctions of magnetic Laplacians on hyperbolic surfaces* (2026), https://arxiv.org/abs/2603.12177.

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
