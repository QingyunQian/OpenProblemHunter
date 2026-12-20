# Sharp low-dose Bayes risk for adaptive lossy phase estimation with a uniform prior

Qingyun Qian and Huai-Ming Yu

Write $R_0=\pi^2/3$, $c_k=\sum_{j=0}^{k-1}\eta^j$ and $S=\sum_{k\ge1}\eta^k/(k^4c_k)$. For dose $0<D<1$ we prove
$$
 R_0-4\sqrt{DS}-\pi^2D
 \le R_{\rm all}\le R_{\rm single}\le
 R_0-4\sqrt{DS}+4D^{3/2}\sqrt S+\pi^2 D .
$$
Here each risk is an infimum. Reference paths, passive optical mixing, and controlled choices of repeat passages are allowed, with a fresh vacuum loss port at every encounter. All particles entering the sample count. The estimator is arbitrary. The result concerns global wrapped squared error over the full prior.

## Converse with feedback

Purify inputs, keep intermediate readouts in orthogonal registers and defer evaluation. Later controls can be conditioned on those registers. Keep all discarded registers. On the branch with no photons ever lost, a passage acts as $z^{\hat n}$ where $z=\sqrt\eta e^{i\theta}$. All intervening isometries are parameter independent. Hence the subnormalized branch has the form $f(z)=\sum_{k\ge0} u_k z^k$ with $\sum_k\|u_k\|^2\le1$. Indeed this is a vector-valued analytic contraction in the disk, by the spectral series of the nonnegative number operator and composition. Integrate its norm squared at radius $r<1$ and send $r$ up to one. This also covers unbounded photon-number inputs. Histories of different pass counts need not be orthogonal.

Averaging no-loss probability over the prior gives $\sum\eta^k\|u_k\|^2$. The complementary probability is at most the expected number absorbed, exactly $(1-\eta)$ times the actual prior-averaged incident dose by conditional expectation at each sample use. Consequently
$$
 \sum_{k\ge1}c_k\|u_k\|^2\le D,\qquad
 1-\|u_0\|^2\le D .
$$
For the second inequality use $1-\|u_0\|^2=P_{\rm loss}+\sum_{k\ge1}\eta^k\|u_k\|^2\le(1-\eta)D+\eta D$. A finite adaptive circuit can be padded by bypasses. For a stopping rule terminating almost surely, truncate at a deterministic encounter or operation cutoff and guess uniformly on the remaining tail. The cost does not increase and the bounded risk converges.

Subtract the constant $R_0$ from the loss function everywhere. Its Fourier coefficients for nonzero integer $k$ are $2(-1)^k/k^2$, by integration by parts. The $u_0$ diagonal term averages to zero. For the final estimate POVM each Fourier moment is a contraction by dilation. Thus all cross terms with $u_0$ contribute in absolute value at most
$$
 4\|u_0\|\sum_{k\ge1}\eta^{k/2}\|u_k\|/k^2\le 4\sqrt{DS}.
$$
The remaining no-loss quadratic term and all loss branches together have mass $1-\|u_0\|^2$. They contribute in absolute value at most $\pi^2 D$. Orthogonality of the discarded loss records justifies the branch split even when losses are not heralded. This proves the converse.

## One particle and no fringe promise

Use modes $0,\ldots,K$ with path $k$ routed through the sample $k$ times and otherwise bypassed. Delays or controlled swaps synchronize the surviving modes. The input amplitudes are
$$
 a_k=(-1)^{k+1}\sqrt{D/S_K}\,\frac{\eta^{k/2}}{k^2c_k}\quad(1\le k\le K),
 \qquad a_0=\sqrt{1-\sum_{k=1}^K|a_k|^2},
$$
where $S_K$ is the truncated sum. Each populated path has expected dose $c_k$, hence the dose is exactly $D$ and $a_0\ge1-D$. Mix the surviving modes by a discrete Fourier transform and report the associated grid phase. Equivalently use the effects with vectors $(e^{ik\alpha})_{k=0}^K/\sqrt{K+1}$ for $\alpha=2\pi j/(K+1)$. Report a uniform guess on vacuum. Integrating first over the uniform true phase gives the same integral for each outcome after shifting by $\alpha$. Thus the cross term is exactly $-4a_0\sqrt{DS_K}$, with the remaining centered terms bounded as before. The distinct pass labels are orthogonal paths of a single particle. No adaptive preliminary estimate or local phase information is required. Take the infimum over finite $K$ and use monotone convergence of $S_K$. For an explicit cutoff, $S-S_K\le\eta^{K+1}/((K+1)^4(1-\eta))$.

The possible risk improvement over independent particles is therefore at most $2\pi^2D+4D^{3/2}\sqrt S$. This does not determine its sign beyond the common leading term.

## Sources

- [PC-8890](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8890)
- [Optimal Dose-Limited Phase Estimation without Entanglement](https://arxiv.org/abs/2203.10137)
- [Dose-efficient Quantum Phase Estimation in Lossy Optical Interferometry](https://arxiv.org/abs/2606.14254)
- [Fundamental and operational limitations of Fisher-information-based quantum metrology](https://arxiv.org/abs/2603.08306)
