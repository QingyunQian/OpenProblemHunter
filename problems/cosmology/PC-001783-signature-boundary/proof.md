# What the loop-cosmology sign change implies for geometry

## Answer and assumptions

The sign change is real as a change in the **type of the linear equations** in the stipulated effective truncation. By itself it does not establish a physical Euclidean era through which a Lorentzian universe bounces. With the inverse spatial metric read from the given bracket, ordinary proper-time normalization of its lapse and a finite, nonzero canonical scale at a finite-time zero, a regular passage is impossible. The negative branch has a formal definite metric wherever this reconstruction is valid, but is separated by a curvature singularity. If only the characteristic operator is specified, the geometry is underdetermined. If the perturbation constraints are changed, even the zero can disappear from the geometric structure function while the homogeneous equations are unchanged.

The free massless scalar singularity and an alternative regular perturbative model are results of Bojowald, Díaz and Duque. The upheld clarification #8042 is important here. Their singular case does **not** exhibit dynamical signature change. Below the obstruction is proved independently for a much larger class of histories, including zeros of arbitrary order, and contrasted with the information contained in the wave equation alone.

## 1. Three distinct inputs

Take a regular perturbation variable away from degeneracies. In conformal time the principal part in the stated model is
\[
 \partial_\eta^2-\Omega(\eta)\delta^{ij}\partial_i\partial_j .
\]
The quadratic form in real covectors has inertia $(1,3)$ for $\Omega>0$, rank one at zero if this representation remains regular, and inertia $(4,0)$ for $\Omega<0$, up to overall sign. Smooth real nonsingular coordinate changes act by congruence, so no such time redefinition removes the distinction. If a chosen perturbation variable or a lower-order coefficient is singular right at the zero, the principal-symbol test applies on the open sides and supplies no matching rule there.

On a closed subinterval of a negative region with $\Omega\le-b<0$, remove any regular first time derivative by a bounded integrating factor. A scalar Fourier mode then obeys $y''=(-\Omega k^2+U)y$ with bounded $U$ in the ordinary second-order truncation. For $bk^2\ge2\|U\|_\infty$, initial data $(1,0)$ yield $y(\eta)\ge\cosh[k\sqrt{b/2}(\eta-\eta_0)]$. Indeed $y$ stays positive and convex, and comparison with the constant-coefficient equation follows by integrating the difference against the positive hyperbolic sine Green function. Hence no uniformly stable continuum Cauchy propagation in fixed finite Sobolev norms follows through such a region. A finite effective cutoff limits this argument to retained modes. A Euclidean boundary-value interpretation would need separate physical input.

The sine holonomy prescription gives $\Omega=\cos(2\lambda k_b)=1-2\rho/\rho_c$ when the homogeneous constraint identifies $\sin^2(\lambda k_b)=\rho/\rho_c$. For the class in which the deformation is half the second derivative of the homogeneous modification $f(k_b)$, $f=\sin^2(\lambda k_b)/\lambda^2$ gives precisely this cosine at fixed background triad. More generally a strict nondegenerate maximum of $f$ forces negative deformation there in **that class**. Closure of first-class constraints by itself neither forces that particular counterterm relation nor proves metric covariance. Changes to the perturbative terms, inverse-triad effects or additional derivative operators must be checked in their own algebra.

The third input is geometric. Choose the normal and lapse convention in which the classical Lorentzian hypersurface bracket contains $+q^{ij}$. The modified bracket has coefficient
\[
 S^{ij}=\Omega\,a^{-2}\delta^{ij}
\]
multiplying $N_1\partial_jN_2-N_2\partial_jN_1$ in the diffeomorphism generator. Here $a^2=|\bar p|$ is canonical. If the transformations are genuine normal deformations, with a unit normal and physical lapse $N$, this coefficient fixes the signed inverse induced metric. Its magnitude gives $A=a/\sqrt{|\Omega|}$, and its sign selects the relative sign of normal and tangential terms. With zero shift the line element, up to constant overall sign on a branch, is
\[
 ds^2=-\operatorname{sgn}(\Omega)N^2dt^2+
              {a^2\over|\Omega|}d\mathbf x^2 .
\]
One must check the transformation law of this emergent metric and the matter clocks. An arbitrary first-class deformation need not admit such a reconstruction. This is the flat specialization of the reconstruction in Eq. 39 of the singularity paper, with a sign convention making spatial slices positive.

## 2. A matter-independent obstruction

Let $\tau$ be proper time from the Lorentzian side, so $d\tau=Ndt$. Assume $A$ is $C^2$ on the open side. If $\Omega\to0^+$, $a\to a_*\in(0,\infty)$ and $\tau\to\tau_*$ finite, then $A\to\infty$. Write $H_A=\partial_\tau\ln A$. In a flat FLRW geometry the Kretschmann scalar is
\[
 K=12[(\dot H_A+H_A^2)^2+H_A^4].
\]
If $K$ were bounded in any final neighborhood then $H_A$ would be bounded, and integration on a finite interval would bound $\ln A$. Contradiction. Thus the curvature is unbounded in every such neighborhood, excluding a regular $C^2$ metric continuation along the comoving worldlines. No assumption on matter or the order or even monotonicity of approach to zero was needed. More quantitatively,
\[
 \sup_{[\tau_1,\tau_2]}K\ \ge\
 12\left|{\ln[A(\tau_2)/A(\tau_1)]\over\tau_2-\tau_1}\right|^4 .
\]
Changing the coordinate lapse without changing the proper time cannot help. An infinite proper-time endpoint would not be a finite-time crossing. A simultaneous vanishing of the canonical scale, or a different physical lapse and metric assignment, calls for a fresh analysis.

For a zero $\Omega=x^m b(x)$ with $x=|\tau-\tau_*|$, $m>0$ and $a,b$ smooth and positive at zero, put $p=m/2$. Then $A=x^{-p}$ times a smooth positive factor. Direct substitution gives
\[
 R\sim {6p(1+2p)\over x^2},\qquad
 K\sim {12[p^2(p+1)^2+p^4]\over x^4}.
\]
A sign flip is not essential for this divergence. Even a tangency can cause it. Comoving observers reach it in finite proper time. A null geodesic with conserved comoving momentum magnitude $P>0$ has $|d\tau/d\lambda|=P/A$ by the null condition. Its remaining affine length is proportional to $\int_0^\epsilon x^{-p}dx$, finite precisely for $m<2$. Thus null completeness alone cannot diagnose smoothness of the putative transition.

For comparison, take the standard homogeneous dynamics
\[
 H_a^2={8\pi G\over3}\rho(1-\rho/\rho_c),\qquad
 \dot\rho=-3H_a(\rho+P_m).
\]
At $\rho_c/2$, $H_a$ is nonzero. Finite nonzero $\rho+P_m$ gives a simple zero by $\dot\Omega=6H_a(\rho+P_m)/\rho_c$. For constant $w>-1$, put $g=1/[3(1+w)]$ and $u=\sqrt{6\pi G\rho_c}(1+w)\tau$, centered on the **canonical** bounce. One obtains
\[
 X=1+u^2,\quad \rho/\rho_c=1/X,\quad a=a_b X^g,\quad
 A=a_b X^{g+1/2}/\sqrt{u^2-1}\quad(u>1).
\]
These histories illustrate the reconstruction if their canonical evolution and physical clock are retained. This is a kinematic family test, without assuming that every matter coupling has a completed covariant perturbation theory. The minimum of $A$ occurs at $u^2=1+1/g$, or $\rho/\rho_c=1/(5+3w)$, rather than at the canonical bounce. For $w=1$ the density fraction is $1/8$. At $u=1$ the dimensionless limiting coefficients of $R$ and $K$ are 6 and $15/2$ in units set by $du/d\tau$. These results show why the physical Hubble parameter cannot simply be read from $\dot a/a$.

## 3. Why the wave equation alone cannot settle the geometry

On the open Lorentzian side a wave speed fixes a ratio of lapse to spatial scale. For example the two candidate metrics
\[
 -dt^2+{a^2\over\Omega}d\mathbf x^2,\qquad
 -{\Omega\over a^2}dt^2+d\mathbf x^2
\]
give the same principal cone for $N=1$. The second is flat there by $dT=\sqrt{\Omega}\,dt/a$ and has a formal flat definite counterpart on the negative side. It is degenerate at zero. Its relation to the first uses a conformal factor vanishing at the boundary and a different assignment of physical proper time. It does not repair the singularity of the first metric or provide a second covariant realization of the same unit-normal constraints. It proves directly how much information is lost if one reasons from characteristic speeds alone. Any continuous change of inertia of a real finite metric must in any event pass through degeneracy.

Finally, the alternative covariant example in Sec. 4 and Eqs. 64–65 of the singularity paper changes the perturbative modification functions. Its metric stays regular and Lorentzian at the would-be transition, with the same homogeneous phase-space dynamics. The distinction is between reconstructions and effective dynamics, not a relabeling of the density in a single metric. In the stipulated sine model a negative gradient coefficient establishes ellipticity. Under the bracket-based reconstruction with finite nonzero canonical scale and finite proper time it does **not** deliver a traversable or smoothly generated Euclidean epoch. A physical Euclidean sector would require additional dynamics, a justified metric and clock prescription, and a specification of boundary data. No conclusion about a unique fundamental quantum spacetime follows from the linear truncation.
