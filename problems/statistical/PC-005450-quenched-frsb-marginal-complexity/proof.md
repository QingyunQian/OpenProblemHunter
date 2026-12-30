# PC-5450 · A uniform negative-curvature region for random homogeneous residuals with offsets

**Partial result.** I retain a sufficient no-positive-minimum region for a constant plus pure-degree covariance and finite-hierarchy diagnostics. Neither the general full-RSB complexity formula nor the dynamics or an exact threshold is established.

The previous fixed-point argument left a uniformity gap. A joint net over positions and residual directions and a rank estimate give a simultaneous bound even as e decreases to zero. The revised computation reports endpoint attempts separately from interior solves and selects restarts on residual alone.

## A uniform negative-curvature criterion

Here is a replacement for the no-minima argument. Consider M independent fields with covariance \(\xi_0+c_p(x\cdot y/N)^p\), fixed integer \(p\ge2,\ c_p>0\), on the sphere of radius \(\sqrt N\). Write \(V=W+g\) for the degree-p and constant parts and \(H=\|V\|^2/2,\ e=H/N\). Let \(M/N\to\alpha\in(0,1)\). Put \(b=p(p-1)c_p\).

**Claim.** For any fixed \(\delta>0\), with probability tending to one, simultaneously at every point with \(e>0\),
\[
\lambda_{\min}(\operatorname{Hess}_S H)
\le -2pe+\sqrt{2e}\left(p\sqrt{\alpha\xi_0}-2\sqrt{b(1-\alpha)}+\delta\right).
\]
In particular if \(p\sqrt{\alpha\xi_0}<2\sqrt{b(1-\alpha)}\), every local minimum has zero residual with high probability. Compactness then gives a zero. This includes arbitrarily small positive energies on the same event, with no assertion of a uniform gap at zero. The strict inequality is equivalent to \(\alpha<4(p-1)c_p/(p\xi_0+4(p-1)c_p)\). This is a sufficient region only.

**Proof.** Use the ambient derivatives of the homogeneous polynomials. Write \(J=D W|_{T_x}\) and
\[
B(x,u)=\sqrt N\sum_{i=1}^M u_i\,D^2W_i|_{T_x\times T_x},
\qquad \|u\|=1.
\]
At positive residual take \(u=V/\|V\|\). The spherical Hessian is \(J^TJ+\sqrt{2e}\,B-\mu I\), where Euler's formula gives
\(\mu=x\cdot\nabla H/N=2pe-pV\cdot g/N\ge2pe-p\sqrt{2e}\|g\|/\sqrt N\).
It remains to bound B on the null space of J uniformly. The strategy is related to the uniform Hessian analysis of [Montanari and Subag, §3](https://arxiv.org/pdf/2405.01735). The direction u is netted independently of x to avoid division by a small residual in the continuity argument.

At fixed deterministic x and u use an orthonormal tangent frame. Differentiating the covariance gives iid entries of J with variance \(pc_p/N\). B is an independent GOE matrix with off-diagonal variance \(b/N\) and double diagonal variance. Indeed, in tangent increments s,t the covariance is \(c_p(1+s\cdot t/N)^p\), so the mixed first/second covariance vanishes and the second/second covariance has just the two index pairings. Thus conditional on J the compression to its kernel is GOE of dimension \(d=N-1-M\) with the same entry scale, almost surely.

Fix a small slack \(\eta>0\). At a deterministic pair, except with probability \(\exp(-cN^2)\), this compression has a subspace U of dimension at least \(\rho N\) with Rayleigh quotients at most \(-2\sqrt{b(1-\alpha)}+\eta\), for some fixed \(\rho>0\). Also J has fewer than \(\rho N/2\) singular values (counting M values) below \(a=\sqrt{pc_p}(1-\sqrt{\alpha})/2>0\), with the same type of failure bound. For clarity, these two probability estimates follow by applying the semicircle and Marchenko–Pastur laws to bounded Lipschitz test functions. For the first use a tent of height one strictly inside the lower edge interval of width \(\eta\), of positive limiting integral. For the second use a majorant equal to one up to a and zero above \(3a/2\), of limiting integral zero. The averages over d eigenvalues or M singular values are \(O(N^{-1/2})\)-Lipschitz in Frobenius norm by Hoffman–Wielandt or the singular value inequality. Entry normalization supplies another \(N^{-1/2}\) against independent standard Gaussians. Gaussian concentration at a fixed deviation therefore gives the stated bounds, conditionally for the first estimate. Only a positive fraction of low directions and an upper bound on the count of small singular values are required.

Take nets of mesh \(N^{-K}\) for \(x/\sqrt N\) and u, of combined size \(\exp(O_K(N\log N))\). The two estimates hold at all net points with high probability by a union bound. To see that polynomial mesh suffices, realize each \(W_i\) as \(\sqrt{c_p}\) times an iid standard Gaussian p-tensor contracted against \((x/\sqrt N)^{\otimes p}\). The Frobenius norm of the entire coefficient array is at most \(N^{p+2}\) with high probability by its second moment. Multilinearity then bounds both operator norms and Lipschitz constants of J and B by \(O_p(N^{p+2})\) in the normalized coordinates, comparing nearby tangent frames by a plane rotation of norm-distance at most twice the point distance from identity. Here the implied constant depends on the fixed polynomial degree and variance. Take \(K=4p+12\).

After such identification denote net matrices by \(J_0,B_0\), actual ones by J,B, and their maximum norm difference by h. For a unit vector v in U we have \(\|Jv\|\le h\). By singular value perturbation fewer than \(\rho N/2\) of the M actual singular values lie below \(a/2\). Choose v in U orthogonal to all right singular directions for the **positive** singular values below \(a/2\). This is possible by dimension. Its projection onto the remaining positive singular directions has norm at most \(2h/a\). Normalizing the kernel projection changes v by at most \(4h/a\). Thus there exists a unit vector in the actual kernel with B quotient at most
\(-2\sqrt{b(1-\alpha)}+\eta+h+8h\|B_0\|/a\).
The last two errors are uniformly \(o(1)\). Since \(\|g\|/\sqrt N\) converges to \(\sqrt{\alpha\xi_0}\), choosing \(\eta<\delta/3\) proves the claim. No net of the random map \(x\mapsto V/\|V\|\) is needed.

This proof does not imply an exact transition at equality, a critical point count, or convergence of a specified descent algorithm. The finite-N descent evidence is withdrawn. In particular the reported Model A multiplier near −0.35 differs visibly from −0.3265, and 0.0462 and 0.0533 both exceed the proposed band endpoints 0.0421 and 0.0461.

## Separate finite-hierarchy audit

[verify_all.py](verify_all.py) uses the earlier replica stationarity equations as a numerical model. The singular-point interpretation is not required for the theorem. At aspect 0.8 use covariances \(1.44+0.5q^2\) (A) and \(1.44+0.5q^2+0.03q^4\) (B). Use the 2000-step algorithmic energy estimate as the endpoint label GS and the RS replicon root as the upper interpolation point. The interior check is 0.48 squared of the way from the first to the second. The output tuples give complexity, beta, breakpoint scale, last overlap, largest off-diagonal diagnostic and residual. The last field on each line separately summarizes residuals over all retained steps.

For k=8 and 16 we try direct endpoint solves from lower-level interpolants as well as continuation. The selected converged estimate minimizes the residual among the candidates tried, without using an expected complexity. The solver reports missing branches. The generous fallback solver tolerance of 5e−6 permits continuation trials but is insufficient evidence for small endpoint complexities. In the [captured run](verification_output.txt) the k=8 and 16 **endpoint** residuals are all below 4e−12. The k=8 complexities are about 5.10e−8 and 1.36e−7. At k=16 they are about 1.68e−8 and 1.38e−8, both above 1e−8. Even these are point estimates without a validated inverse-Jacobian bound. No universal numerical assertion on the k=8 complexity is imposed.

At k=32 the interior estimates are about 0.00070942 and 0.00184933. There is no k=32 endpoint. The old asymmetric Model C exploration went only to 1RSB and is excluded from this test. These runs do not establish branch uniqueness, an extrapolation or a particular statistical-mechanical interpretation.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005450/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14351#issuecomment-8211921723) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/c987478aaf818521a33e12dc6b4338041dd40009/problems/statistical/PC-005450-quenched-frsb-marginal-complexity) · [Sources and checks](README.md)
