# A positive pair spectrum for position-only irreversibility in a weakly active dilute gas

Qingyun Qian and Huai-Ming Yu

## Setting and result

Use natural logs. In a periodic cube of volume $V=L^d$, let
$$
 dX=\lambda F(X)dt+vUdt+\sqrt{2D}\,dW,\qquad
 F=-\nabla\sum_{i<j}\phi(X_i-X_j).
$$
Here $D>0$, $\phi$ is the periodization of a smooth even compactly supported pair potential, with mobility absorbed. $U$ consists of independent unit vectors diffusing with generator $D_r\Delta$ per sphere, independent driving noises, $\gamma=(d-1)D_r>0$. Use the unique stationary law. Let $\sigma$ be the time-asymptotic KL rate on positions alone. Write $k$ for full configuration frequencies, $\mu_k=D|k|^2$, $F_k$ for Fourier coefficients in normalized volume. Then
$$
 \lim_{\lambda\to0}\lambda^{-2}\lim_{v\to0}v^{-4}\sigma
 =\frac1{D^2d^2}\sum_{k\ne0}
 \frac{|k|^2|F_k|^2}{(\gamma+\mu_k)^2}
 \frac{\mu_k}{2\gamma(2\gamma+\mu_k)}. \tag{1}
$$
In particular the coefficient is strictly positive for a nonconstant potential and at least two particles if the periodized force is nonzero.

## Why the long-time coefficient is a finite-window score variance

We give details to avoid assuming that a finite-time likelihood expansion is uniform in time. At fixed box and particle number the joint diffusion is smooth elliptic on a compact connected manifold. Its positive invariant density $\pi$ is smooth in both parameters near zero in every fixed finite differentiability norm. Indeed the stationary elliptic operator at zero has a bounded inverse from mean-zero Hölder data to mean-zero functions with two more derivatives, and the normalized equation follows by Neumann expansion. The same applies near $v=0$ at small fixed $\lambda$. Under time reversal of the full stationary process the drift changes to minus itself plus twice the diffusion tensor times $\nabla\log\pi$ (take the weighted adjoint). We need only its position marginal. At $v=0$ both models reduce to reversible gradient diffusion times independent uniform orientations.

Here are estimates justifying use of the projected drifts. In either model write $b=\lambda F$, position drift $b+h$, orientation generator $A+c\cdot\nabla_u$ with $A$ the free sphere generator. The smooth functions $h,c$ are $O(v)$ with bounded derivatives in a neighborhood of zero. With $\eta$ the conditional orientation distribution, the predicted position drift is $b+\eta h$. On a given record it satisfies the filter equation for deterministic orientation tests $f$
$$
 d\eta f=\eta(Af+c\cdot\nabla f)dt+
 \frac{\eta(fh)-(\eta f)(\eta h)}{2D}\cdot(dX-bdt-\eta h\,dt).
$$
This follows by changing to a reference position drift $b$, multiplying the test by the drift-change stochastic exponential, conditioning on the record and dividing by the corresponding weight of one. The two noises have zero cross variation. Start each filter at its own stationary conditional law given the initial position. Evaluate both on a forward record. Girsanov in the position filtration gives
$$
 D_{\rm KL}(P_T\Vert P_T^R)=\frac1{4D}\int_0^T
 {\mathbb E}|\eta^+h^+-\eta^-h^-|^2\,dt .
$$
The initial position distributions agree. Position increments on the torus use the continuous lift from the starting point.

For clarity we spell out the stability estimates used here. Let $m$ be uniform on the orientation product, $P_s=e^{sA}$. For smooth tests use the norm $C^1$. The centered semigroup has norm $C e^{-as}$ on this space for some $a>0$ and maps $C^1$ to $C^2$ with bound $C(1+s^{-1/2})e^{-as}$ after centering, by heat smoothing and the compact spectral gap. For two filters of the same model driven by the same forward record put $d_t=\sup_{\|f\|_{C^1}\le1}\|(\eta_t-\eta'_t)f\|_{L^2}$. Tests depending smoothly on current position may be used in estimates by expanding them in position Fourier series and summing their $C^1$ coefficient norms. This costs a finite constant at fixed box, since position derivatives to any fixed order are bounded. The position factors in that expansion have modulus one.

Insert $P_{t-s}(f-mf)$ in the mild filter equation. Subtract the two equations and use boundedness of probability averages, the displayed heat estimates, and Itô isometry for the forward Brownian noise. One gets
$$
 d_t\le C e^{-at}d_0+C|v|\int_0^t(1+r^{-1/2})e^{-ar}d_{t-r}\,dr
 + C|v|\left(\int_0^t e^{-2ar}d_{t-r}^2dr\right)^{1/2}.
$$
Indeed only the drift with $\nabla f$ needs the extra derivative, and the observation covariance differences are bounded by expanding the difference of the two products. The true hidden drift in $dX-bdt$ is bounded by $\sqrt N|v|$. Taking the supremum after multiplying by $e^{at/2}$ absorbs both kernels for small enough $v$. Starting farther in the stationary past therefore gives limiting predicted drifts in $L^2$ and the time average has a limit.

For the coefficient write $h=vh_1+v^2h_2+O(v^3)$ and similarly for $c$. Orientation inversion with $v\mapsto-v$ implies $mh_1=0$. The same mild equation gives $\eta-m=O(v)$ in the test norm just used, uniformly in time, since initial errors are $O(v)$ and both kernels are integrable in their respective norms. Its linear term $v\xi$ is obtained by propagating the first initial derivative, inserting $m,c_1,h_1$ in the two drift-perturbation and covariance coefficients and using $dX-bdt$ as integrator. Substituting back gives $\eta-m-v\xi=O(v^2)$ uniformly by the same bounds. Consequently
$$
 \eta h=v^2(mh_2+\xi h_1)+O_{L^2}(v^3).
$$
All constants can be taken uniform for small $\lambda$ at fixed volume. The linear term has an exponentially decaying past kernel. Its squared expectation in the stationary limit is continuous at $v=0$ by first truncating the past, then using smooth finite-window dependence (couple the diffusions with the same noises and use Itô isometry). Thus the coefficient of $v^4$ in the rate equals the limit of the coefficients in finite windows divided by $T$. This justifies the first interchange.

On a finite window let $S_\lambda$ be the coefficient of $v^2$ in the **forward minus reverse log position likelihood** relative to passive equilibrium. Since both likelihoods are even in $v$ and normalized, the $v^4$ KL coefficient is $\mathbb E_\lambda S_\lambda^2/2$ by Taylor expansion. All finite-window derivatives exist in every finite $L^p$ by bounded drifts and smooth initial densities.

## Computing the antisymmetric score

The forward weight conditional on a passive position path is the free orientation average of the initial density ratio times
$$
 \exp\left\{\frac{v}{2D}\int U\cdot(dX-\lambda Fdt)-\frac{Nv^2T}{4D}\right\}.
$$
Use $\mathbb E U_a(t)U_b(s)=\delta_{ab}e^{-\gamma|t-s|}/d$. Under reversal the quadratic displacement term is unchanged, as are the force-force term and diagonal Itô correction. One can see this on step sums using off-diagonal pairs, with the force integrals converging in ordinary time. The mixed terms change sign. Hence
$$
 S_\lambda=-\frac{\lambda}{2D^2d}
 \left(\int_0^T F(X_t)\cdot Y_t\,dt+\int_0^T Z_t\cdot dX_t\right)+O_{L^2}(1),
$$
where $Y_t=\int_0^t e^{-\gamma(t-s)}dX_s$ and $Z_t=\int_0^t e^{-\gamma(t-s)}F(X_s)ds$. Initial density derivatives yield bounded endpoint terms because their first orientation moment propagates with $e^{-\gamma t}$, and the same argument at the opposite endpoint uses passive reversibility.

For fixed $\lambda$ write the parenthesis as a martingale plus drift $F\cdot Y+\lambda F\cdot Z$. Its asymptotic second moment per time is continuous at $\lambda=0$. To verify this, apply the joint passive generator to $u=G\cdot Y+J\cdot Z+H$. With $L_\lambda=D\Delta+\lambda F\cdot\nabla$, choose
$$
 (\gamma-L_\lambda)G=F,\qquad J=\lambda G,\qquad
 -L_\lambda H=\lambda F\cdot G+F\cdot J+2D\,\operatorname{div}G.
$$
The last right side integrates to zero against passive equilibrium by integration by parts. The extra terms arise from the drift of $Y,Z$ and the shared noise of $X,Y$. Thus adding $u_T-u_0$ removes the entire drift. The endpoint has bounded second moment. The martingale variance per time tends to the stationary average of
$$
 2D|Z+G+(\nabla G)^T Y+(\nabla J)^T Z+\nabla H|^2 .
$$
Here $(\nabla G)_{ij}=\partial_jG_i$. Resolvents and the centered Poisson solution vary smoothly by elliptic inversion. The convolution variables have bounded moments and exponentially small tails from the remote past, proving continuity. This step controls the second limit without a long-time Taylor expansion of passive trajectories.

## Free equilibrium and density

At $\lambda=0$, $G$ is a gradient and $\nabla H=-2G$. Conditional on the present $x$, the backward path $X_{-s}=x+\sqrt{2D}\,W_s$ is Brownian. Then $Y=-\sqrt{2D}\int_0^\infty e^{-\gamma s}dW_s$. Applying Itô to $e^{-\gamma s}G(X_{-s})$ gives
$$
 Z-G(x)+(\nabla G(x))^TY
 =\sqrt{2D}\int_0^\infty e^{-\gamma s}
 [\nabla G(X_{-s})-\nabla G(x)]\,dW_s.
$$
The Jacobian is symmetric. Squaring, using uniform $x$ and Parseval gives a variance rate for the parenthesis of
$$
 8D^2\sum_k |k|^2|G_k|^2
 \int_0^\infty e^{-2\gamma s}(1-e^{-\mu_k s})ds.
$$
Combining with the score prefactor and the half from KL proves (1).

For each nonzero pair frequency $p\in(2\pi/L)\mathbb Z^d$, a configuration frequency has $p,-p$ at precisely the two labels. Different unordered pairs have disjoint supports. With the Euclidean Fourier transform $\widehat\phi(p)=\int e^{-ipx}\phi(x)dx$, one has $|F_k|^2=2|p|^2|\widehat\phi(p)|^2/V^2$. Dividing (1) by $N$ and passing to $N/V\to\rho$ therefore gives
$$
 \frac{\rho}{2D^2d^2}\int_{\mathbb R^d}
 \frac{4|p|^4|\widehat\phi(p)|^2}{(\gamma+2D|p|^2)^2}
 \frac{2D|p|^2}{2\gamma(2\gamma+2D|p|^2)}
 \frac{dp}{(2\pi)^d}.
$$
Smooth compact support justifies the Riemann limit. The coefficient is exactly linear in density. Each nonzero mode decreases with increasing rotational decay rate. This is an ordered weak-activity, weak-force result. It does not interchange those limits with the thermodynamic limit or treat singular hard spheres.

## Sources

- [PC-9471](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9471)
- [Thermodynamic nature of irreversibility in active matter](https://arxiv.org/abs/2308.03625)
- [Quo vadis, stochastic thermodynamics?](https://arxiv.org/abs/2604.26601)
