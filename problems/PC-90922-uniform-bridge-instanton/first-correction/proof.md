# PC-90922 · Independent audit and a uniform first correction

Qingyun Qian · 26 December 2026 · supplement to [#9050](https://github.com/OpenRSI-Foundation/physics-commons/issues/9050)

I checked the [frozen argument](https://github.com/QingyunQian/OpenProblemHunter/blob/3aa8517cdea6778f291e1d7ed6c55f68c09fb847/problems/PC-90922-uniform-bridge-instanton/proof.md) against the [statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/7891). The seven numerical checks reproduce. They test the example and finite parameter selections. The following results identify exactly what can be recovered analytically and what still needs justification. Write $h=\hbar$.

## A cutoff estimate relative to the saddle

A bound of order $O(h^\infty)e^{-t\inf V_R/h}$ in Proposition 2 need not be small relative to $e^{-S_*/h}$. A separate localization argument is possible near diagonal reactant endpoints.

Suppose the real heat kernel $K_t(x,x)$ obeys, for the times and endpoints under discussion, a locally uniform upper estimate $C h^{-M}\exp(-S_t(x,x)/h)$ with smooth real action. At a diagonal return $x_*=y_*$ and duration $t_*>0$, suppose $\partial_t S_{t_*}(x_*,x_*)\le E_{\max}-\delta$ uniformly on the compact family, as intended by the plateau condition. Then for $t,x,y$ in a uniform neighborhood and **all** real $s$,
\[
 |[e^{-(t+is)H_R/h}(1-w(H_R))](x,y)|
 \le e^{-\sigma E_{\max}/h}
 \sqrt{K_{t-\sigma}(x,x)K_{t-\sigma}(y,y)}
\]
for any fixed $0<\sigma<t$. Indeed, split the spectral sum symmetrically, use $0\le 1-w\le1$ supported above $E_{\max}$ and apply Cauchy–Schwarz. Choose $\sigma$ small uniformly by compactness. At the saddle, $\sigma E_{\max}+S_{t_*-\sigma}(x_*,x_*)\ge S_{t_*}(x_*,x_*)+\sigma\delta/2$. Continuity retains at least $\sigma\delta/4$ in a smaller neighborhood when compared to the saddle action. If other factors have compatible local absolute estimates, reduce that neighborhood again to absorb their variation. This supplies an exponential margin without an unjustified Fourier tail estimate. On a bounded local time segment the time integral has finite length. This lemma does not supply a bound for integration over unbounded $s$.

## Safely interchanging the spectral and time integrals

Start with the delta distribution replaced by
\[
 g_\epsilon(x)=(4\pi\epsilon)^{-1/2}e^{-x^2/(4\epsilon)}
  =(2\pi h)^{-1}\int e^{itx/h-\epsilon t^2/h^2}\,dt .
\]
At fixed $h,\epsilon>0$ the finite reactant sum, gap bound for every bridge and bounded spectral semigroup at positive real product time now give absolute integrability. For a shifted real time, first apply the Gaussian approximate identity to the weighted spectral measure $e^{\tau(E_\mu-E)/h}d\langle\psi_\mu,P_E\psi_\mu\rangle$ at $E_\mu$. The weight equals one there, is bounded on the spectrum for fixed $h$ and fixed positive $\tau$, and continuity of the spectral density there is sufficient. Show localization for these integrals uniformly as $\epsilon\downarrow0$, or formulate the tail assumption directly for the resulting Abel limits. For a variable contour shift, shift the regulator as well. An assertion of time $L^1$ decay cannot follow simply from nontrapping on a bounded energy window. Spectrum away from the window still occurs in the raw time integrand.

## A first correction uniform even as faces change

This part is an independent finite-dimensional theorem. Suppose the exact local reduction has been justified to relative $O(h)$ with a common fixed-radius neighborhood, uniformly bounded $C^4$ reduced action $\phi$ and $C^2$ amplitude $P$, with $|P(m)|\ge p_0>0$ for the constrained minimizer $m$. Assume a uniformly negligible relative tail. Put $H=\phi''(m)\succeq\lambda I$, $a=\nabla\phi(m)\ge0$, $m\ge0$ and $a\cdot m=0$. Take $d=2N$. Write $\mathbb E_h$ for the normalized law
\[
 {\bf1}_{y\ge-m/\sqrt h}\exp[-a\cdot y/\sqrt h-y^THy/2]\,dy .
\]
Denote by $I_0$ the direct quadratic integral with prefactor $P(m)$. Then, uniformly in the face and distances to all other faces,
\[
 \frac{I}{I_0}=1+\sqrt h\,\mathbb E_h\left[
   \nabla\log P(m)\cdot y-\tfrac16D^3\phi(m)[y,y,y]\right]+O(h).
\]
For complex amplitudes use $\nabla P/P$ in place of a logarithm. The correction depends on $h$ through both the center and the scaled slope. Freezing this expectation at an exact crossing generally loses uniformity. The corrected formula cancels the entire order-$\sqrt h$ term throughout the transition layer.

To prove the claim, condition on the unit direction of $y$. Every allowed ray is an interval starting at zero. On a ray of positive length the radial law is a chi density proportional to $r^{d-1}e^{-\lambda r^2/2}$ multiplied by a nonnegative decreasing function (including the interval cutoff), because $a\cdot y\ge0$. For increasing $F$, its expectation after that tilt is no larger than before. This follows by integrating $(F(r)-F(s))(g(r)-g(s))\le0$ against two copies of the original law for the decreasing tilt $g$. Thus all moments of $(1+|y|^k)e^{\lambda |y|^2/4}$ are uniformly bounded for fixed $k$, in the sense that their first expectations are uniformly bounded. This remains true after mixing the directions. In a small fixed neighborhood in the unscaled variables the phase beyond quadratic, divided by $h$, is bounded by $C\sqrt h |y|^3\le\lambda |y|^2/8$. Taylor expansion of the exponential with integral remainder and the amplitude leaves at most $Ch(|y|^2+|y|^4+|y|^6)e^{\lambda |y|^2/8}$ after division by $P(m)$. Its normalized integral is $O(h)$. The Gaussian tails outside the neighborhood are exponentially small by the same moment bound. This proof requires no lower bound on the solid angle or on the orthant normalizer.

The correction uses only shifted Gaussian moments. For $Z(a)=\int_{y\ge-m/\sqrt h}e^{-a\cdot y/\sqrt h-y^THy/2}\,dy$ with $m,H$ held fixed, each order-$k$ raw moment equals $(-\sqrt h)^k(\partial^k_a Z)/Z$. This also gives a derivative-based implementation with no need for numerical differentiation across a switching surface.

## Remaining gap

A nondegenerate full stationary Hessian alone does not imply the positive real block bounds in Section 5. For instance the real saddle Hessian with rows $(0,1)$ and $(1,-1)$ is invertible while its real spatial block is zero. This algebraic example is not a counterexample to the physical problem. A sectorial estimate or an independent coercivity argument is required. One should also justify the local semiclassical expansion at complex durations for smooth potentials and the use of the moving time contour under the precise tail hypothesis. In particular, a term bounded by $e^{-c/h^{1/3}}$ cannot simply be replaced by $e^{-c'/h}$.

I would retain the verified numerical evidence and the conditional reduction above, and avoid treating this audit as a second proof of the full physical assertion.

## A real-time replacement for the local complex-duration step

Here is a conditional local argument for the smooth product potential. It isolates precisely the extra real heat-kernel and coercivity estimates required. No holomorphic continuation of a classical trajectory in the configuration variables is needed.

Use the midpoint identity, for real $t>0$,
\[
 K_{t+is}(x,y)=\langle U_x,e^{-isH/h}U_y\rangle,\qquad
 U_x(a)=K_{t/2}(a,x),\qquad \|U_x\|^2=K_t(x,x).
\]
All uses of $t$ below lie in a compact subset of the positive real axis. Assume a real one-branch heat-kernel expansion with a strict unique nondegenerate minimum $a_x$ of the half-time action in $a$, a uniform action gap outside a compact neighborhood, and uniform local smooth expansions to arbitrary finite order including a corresponding $L^2$ bound on the exterior tail. These assumptions are explicit extra inputs. Then the normalized packet $u_x=U_x/\|U_x\|$ has, after centering at $a_x$ and scaling space by $\sqrt h$, a real Gaussian times polynomial expansion in $\sqrt h$ with remainder $O(h^M)$ in $L^2$ for any specified $M$. Taylor expansion on a fixed small ball proves this using the strictly positive real quadratic part to absorb cubic terms. The stated tail bound handles the complement. If $E_x=V(a_x)$ stays in the interior of the nontrapping energy window, $\nabla V(a_x)$ cannot vanish. Otherwise $(a_x,0)$ would be a trapped equilibrium. By compactness the gradient is bounded away from zero.

For sufficiently small fixed $s_0$ and every $J,M$,
\[
 |\langle u_x,e^{-isH/h}u_y\rangle|
 \le C_J(1+|s|/\sqrt h)^{-J}+C_M h^M,\qquad |s|\le s_0 .
\]
To verify this estimate, propagate each Gaussian-polynomial packet along the real Hamiltonian orbit $(a(s),\xi(s))$ starting at $(a_y,0)$. In coordinates $b=(a-a(s))/\sqrt h$ factor off the phase
$\exp(i[\int_0^s(\xi\cdot\dot a-H_{\rm cl})\,d\sigma+\xi(s)\cdot(a-a(s))]/h)$.
The constant and linear terms of the equation cancel by Hamilton's equations. After division by $h$ the leading equation has the time-dependent quadratic Hamiltonian $-\Delta_b/(2m)+b^T V''(a(s))b/2$. Its Gaussian evolution stays strictly decreasing in modulus at infinity for small real times by continuity of the complex width matrix. At order $h^{j/2}$ the inhomogeneous term is a sum of Taylor polynomials of degree $k+2$ times earlier coefficients of order $j-k$ for $1\le k\le j$. Factoring out the common evolving Gaussian leaves a triangular finite-dimensional polynomial system at each order, with bounded coefficients on the compact family. A fixed smooth tube cutoff makes the packets compactly supported where the Taylor remainders are uniform. Its derivatives contribute exponentially small terms. Keeping terms through degree $2M$ in $\sqrt h$ leaves an $L^2$ residual $O(h^{M+1/2})$ in the equation divided by $h$, so Duhamel's inequality proves the stated propagated accuracy. In the resulting overlap, integration by parts $J$ times along $\xi(s)$ in scaled coordinates costs at most $C_J(\sqrt h/|\xi(s)|)^J$. Derivatives of the two translated Gaussian-polynomial factors have bounded product $L^1$ norms by Cauchy–Schwarz independently of their separation. Finally $|\xi(s)|\ge c|s|$ by the force bound at $a_y$. This proves the estimate, using the trivial unit bound for the innermost interval.

The local time integral is consequently on the $\sqrt h$ scale. For instance $h^{1/2-\eta}\le |s|\le s_0$ is negligible to any fixed algebraic order for every fixed $0<\eta<1/2$, after normalization by the diagonal heat kernels. Within that scale the leading diagonal profile for $s=\sqrt h\,z$ is especially simple. Write $G$ for the normalized scaled real Gaussian at $a_x$ and $\ell=\nabla V(a_x)$. Factoring off $e^{-i z V(a_x)/\sqrt h}$, the scaled generator in $z$ is
\[
 \ell\cdot b+\sqrt h\,[-\Delta_b/(2m)+b^TV''(a_x)b/2]+O(h|b|^3).
\]
Duhamel comparison on each compact $z$-interval with $e^{-iz\ell\cdot b}G$ gives an $O(\sqrt h)$ norm error by the same cutoff argument. The limiting normalized overlap is $\int |G(b)|^2e^{-iz\ell\cdot b}db$, a strictly decaying Gaussian. The Gaussian-polynomial expansion above gives uniform control for integrating these profiles, provided the remaining spatial integration has suitable coercivity. This derivation uses the exact real unitary evolution even for a merely smooth potential.

**Scope.** Multiplying the overlap bound by $\sqrt{K_t(x,x)K_t(y,y)}$ is indispensable. To convert it into a relative estimate one still needs control of the full *diagonal* envelope at the same exponential scale as the chosen saddle, or an equivalent phase-space localization. Nor does this prove the real one-branch expansions from (i)–(v), or justify the entire moving contour. It supplies a replacement for the local time-decay assertion once those inputs are established.
