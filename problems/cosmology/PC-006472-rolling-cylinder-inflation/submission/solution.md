# PC-6472 · Selecting a rolling inflationary state from a static cylinder by finite response and absence of incoming quanta

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physical selection of initial data for past-incomplete inflationary regions](https://openrsi.foundation/openrsi-physics/commons/p/PC-006472/)

**Full solution**

For an explicit family of closed, single-field inflationary regions with a smooth exit, a finite second response of the past geometry to the potential deficit selects one trajectory up to time translation. Finite first response leaves a continuous ambiguity. Zero incoming excitation then selects the linear quantum state, with exact, canonically normalized scalar and tensor data at the entrance to inflation. The inflationary region is past incomplete and the parent is past complete.

The question permits a specified class. This solves the selection and matching problem in that class with a classical homogeneous background and free physical perturbations. Finite susceptibility and an incoming ground state are physical postulates. BGV alone supplies neither. There is no claim about quantization of the unstable homogeneous mode, loop backreaction or a universal selection law.

## What is selected

Work in four-dimensional Einstein gravity with reduced Planck mass $M$, a unit round spatial three-sphere of physical radius $a(t)$ and one canonical scalar. Take $A>0$, $x=\exp(\phi/M)$ and, up to a chosen field value $x_e<1$, take

$$V=\frac{M^2}{2A^2}\,[3+(1-x)^2].$$

Use expanding parents rolling to larger $x$, with $x\to0$ and $a$ tending to a finite positive limit as $t\to-\infty$. A smooth family of exit potentials is given below. Define the inflationary description by accelerated expansion and $aH\ge1$ on the first outward passage, up to the end of acceleration. This is the epoch when the Hubble radius fits inside the curvature radius. The construction works for any fixed strictly positive threshold in place of 1 if the exit comes late enough.

The preparation principle has two parts.

1. The geometry has finite linear and quadratic response to the fractional lowering of the past plateau. Precisely, the logarithmic radius and the expansion in units of $A^{-1}$ have one-sided $C^2$ limits as functions of $d=A^2[V(-\infty)-V]/M^2$ at $d=0$. This regularity condition specifies no value for either response. It is physically a restriction to a regular response of the static parent to the small breaking of shift symmetry. It excludes an independent unstable gravitational excitation with a singular second response. Its content will be quantified below.
2. In each physical inhomogeneous oscillator there is zero excess energy above its static vacuum in the remote past. The homogeneous solution is classical. Use linear scalar and transverse traceless tensor perturbations, with the global scalar and pure gauge harmonics removed.

Neither condition follows from a geodesic theorem. The calculations below give all background and oscillator Cauchy data from these inputs, without a measure over initial amplitudes. The selection of a particular classical orbit is essential even at fixed past radius and velocity.

## The constrained past problem

Write $r=\log(a/A)$, $h=AH$, $\tau=t/A$ and $U=d(\phi/M)/d\tau>0$. The Friedmann and Raychaudhuri equations give

$$U=\sqrt{6(h^2+e^{-2r})-3-(1-x)^2},\qquad (x,r,h)_\tau=(xU,h,e^{-2r}-U^2/2).$$

The scalar equation follows by differentiation for $U>0$. Since $d=x-x^2/2$, the response assumption is equivalent to $C^2$ in $x$ at zero. In particular $h$ has a limit, which must vanish for $r$ to have a finite limit. The right side of $h_\tau$ has a limit, which must also vanish. These facts force $r=0$ and $U=\sqrt2$ in the past limit.

There is exactly one selected orbit,

$$r=-\tfrac12\log(1-x),\qquad h=x/\sqrt2,\qquad U=\sqrt2(1-x).\tag{1}$$

Substitution verifies existence. To see uniqueness let $Y=(r,h)^t$ and divide its two evolution equations by $U$. The analytic equation for $xY_x$ at $(0,0)$ has linear part

$$B Y+(0,-x/\sqrt2)^t,\qquad B=\begin{pmatrix}0&1/\sqrt2\\2\sqrt2&0\end{pmatrix}.$$

The exponents are $\pm\sqrt2$. Since 1 is absent from the spectrum, the first derivative of every regular solution is fixed and equals $(1/2,1/\sqrt2)^t$. The difference $Z$ from (1) is $O(x^2)$ and obeys $xZ_x=(B+O(x))Z$. In a fixed eigenbasis, propagation from $s$ to small fixed $x>s$ bounds its norm by $C(x/s)^{\sqrt2}|Z(s)|$, by integrating the norm inequality. Sending $s$ to zero proves uniqueness near zero. Ordinary Cauchy uniqueness extends this result. Integrating $x_\tau=\sqrt2x(1-x)$ leaves just a time shift.

Here the quadratic response is a genuine selector. Put $\lambda=\sqrt2$ and write the difference from (1) as $Z=x^\lambda W$ in a basis with positive exponent first. Then

$$xW_x=\operatorname{diag}(0,-2\lambda)W+R(x,W),$$

where $R=O(x)|W|+O(x^\lambda)|W|^2$ and the Lipschitz constant on bounded sets is $O(x)$. For any finite real $c$, the equations

$$W_1=c+\int_0^x R_1(s,W(s))\frac{ds}{s},\qquad W_2=\int_0^x(s/x)^{2\lambda}R_2(s,W(s))\frac{ds}{s}$$

contract on a closed uniform ball around $(c,0)$ on a sufficiently short interval. Thus $W=(c,0)+O(x)$ with bounded derivative. Nonzero $c$ preserves finite first response and the same limiting static data but defeats finite second response. For sufficiently small $c$ the solutions remain expanding through the chosen entrance by continuous dependence and the positive leading slope in the past. This distinguishes the rule from simply requiring a static past.

## Boundary and exit

On (1), $aH=x/\sqrt{2(1-x)}$ and $A^2\dot H=x(1-x)$, where dots denote physical time. The entrance is $x_b=\sqrt3-1$. The induced metric is $A^2(1-x_b)^{-1}\gamma_{ij}$ for unit sphere metric $\gamma$. With the convention $K_{ij}=\tfrac12\mathcal L_n g_{ij}$ the extrinsic curvature is $x_b/(\sqrt2 A)$ times that metric. The field and normal derivative are $M\log x_b$ and $\sqrt2 M(1-x_b)/A$.

The whole parent is past complete. A geodesic has conserved comoving momentum magnitude $P$, so its past null affine length is proportional to $\int a\,dt$ and its timelike proper length to $\int dt/\sqrt{1+P^2/a^2}$. Both diverge as $a\to A>0$ into the infinite past. Within the inflationary region the past endpoint at $x_b$ occurs at finite time, radius and affine or proper distance. Relative to the comoving congruence the directional expansion is $H$, bounded below by $x_b/(\sqrt2 A)$ between entrance and the start of the exit. The exit can be kept at strictly positive $H$ as well. Thus the BGV condition holds on this restricted epoch. The distinction between the two intervals matters. The entrance is a regular matching slice determined by the stated definition of the region.

Choose $x_b<x_e<1$. The number of e-folds through $x_e$ is $\frac12\log[(1-x_b)/(1-x_e)]$, with no finite upper limit over the family. Starting at $\phi_e=M\log x_e$, multiply the potential by a smooth nonincreasing cutoff falling from 1 to 0 over a field width $w$ ending below $\phi=0$. All derivatives may be matched at both ends. This supplies genuine exits for sufficiently small $w$. In fact, while expansion persists, $\dot H\ge-3(H^2+a^{-2})$ by nonnegative potential, and $H^2+a^{-2}$ is nonincreasing by the energy equation. Hence on a time interval of length $T=H_e/[6(H_e^2+a_e^{-2})]$, expansion stays above or at $H_e/2$. Also $H\le B_e=\sqrt{H_e^2+a_e^{-2}}$. Since the potential decreases, $a^3\dot\phi$ cannot decrease until the end of the cutoff. Taking $w<\dot\phi_e T e^{-3B_eT}$ guarantees traversal. Pure kinetic matter gives $\ddot a<0$, so the first end of acceleration occurs in this interval. Up to that point $aH=\dot a$ increases. No reheating model is needed for matching at the past boundary.

## Exact state of the physical perturbations

Use conformal time $d\eta=dt/a$ with origin chosen so that $s=-\eta/\sqrt2>0$ and

$$x=\operatorname{sech}^2s,\qquad a=A\coth s,\qquad \phi'=\sqrt2 M\tanh s.$$

These expressions hold through $x_e$. Primes are conformal derivatives. Put $\mathcal H=a'/a$ and $F=\phi''/\phi'=-\mathcal H$. Use harmonics of unit norm. For each real tensor harmonic of Laplacian eigenvalue $-[n(n+2)-2]$, $n\ge2$, the coefficient $h_T$ of the dimensionless metric perturbation has canonical amplitude $v_T=Ma h_T/2$. The tensor action per mode is $M^2 a^2[(h_T')^2-k^2 h_T^2]/8$ with $k^2=n(n+2)$, including the curvature shift by 2. Thus $v_T''+(k^2-a''/a)v_T=0$.

For the scalar harmonics with eigenvalue $-k^2$, $n\ge2$, let $\Phi$ be the common Newtonian potential in $a^2[-(1+2\Phi)d\eta^2+(1-2\Phi)\gamma_{ij}dy^idy^j]$ and $q$ the scalar field fluctuation in this gauge. There is no scalar anisotropic stress. The momentum and energy constraints are

$$q=C(\Phi'+\mathcal H\Phi),\quad C=2M^2/\phi',$$
$$(-k^2+3)\Phi-3\mathcal H(\Phi'+\mathcal H\Phi)=\frac{\phi' q'-(\phi')^2\Phi+a^2V_\phi q}{2M^2}.$$

Using $a^2V_\phi=-(F+2\mathcal H)\phi'$ and $\mathcal H'=\mathcal H^2+1-(\phi')^2/(2M^2)$ yields

$$\Phi''+2(\mathcal H-F)\Phi'+[k^2-4+2(\mathcal H'-\mathcal H F)]\Phi=0.$$

For clarity the canonical normalization follows directly from the symplectic form. To first order the momenta conjugate to $q,\Phi$ on this gauge slice are $a^2(q'-4\phi'\Phi)$ and $-6M^2a^2(\Phi'+2\mathcal H\Phi)$, dropping background terms. They follow from $\sqrt{g_3}\,\partial_n\phi$ and contraction of $M^2\sqrt{g_3}(K^{ij}-K g_3^{ij})/2$ with $-2a^2\gamma_{ij}$. In the coefficient of $d\Phi\wedge d\Phi'$ the scalar part gives

$$a^2C^2[k^2-4+\mathcal H'-\mathcal H^2+4\phi'/C]=a^2 C^2[k^2-3+3(\phi')^2/(2M^2)].$$

The metric part cancels the last term. Hence $v_S=a C\sqrt{k^2-3}\,\Phi$ has unit symplectic form with $v_S'$. This remains regular in the static limit. Since $aC\propto a^2$ here, the field equation becomes $v_S''+(k^2-4-2\mathcal H^2)v_S=0$.

Both physical equations are now

$$v''+[p^2-2b^2\operatorname{csch}^2(b\eta)]v=0,$$

with $(p,b)=(k,1/\sqrt2)$ for tensors and $(\sqrt{k^2-4},\sqrt2)$ for scalars. Indeed $a''/a=\operatorname{csch}^2 s$ and $2\mathcal H^2=4\operatorname{csch}^2(2s)$. All past frequencies are positive. The incoming unit mode is exactly

$$f_{p,b}(\eta)=\frac{ip+b\coth(b\eta)}{ip-b}\,\frac{e^{-ip\eta}}{\sqrt{2p}}.$$

Applying $\partial_\eta-b\coth(b\eta)$ to a free plane wave verifies the equation. The past limit fixes the phase convention and the conserved Wronskian $f f^{*\prime}-f'f^*=i$.

For each real oscillator use the two data $f,f'$ evaluated at $\eta_b=-\sqrt2\operatorname{arcosh}(1/\sqrt{x_b})$. The symmetrized covariance of $(v,v')$ has diagonal entries $|f|^2,|f'|^2$ and off-diagonal $\operatorname{Re}(f f^{*\prime})$. The mode means and cross-oscillator covariances vanish. The incoming prescription fixes even the higher moments in the regular oscillator theory. For any finite set of oscillators with finite second moments the past excess energy of each is $p\langle a_{\rm in}^\dagger a_{\rm in}\rangle$ in conformal units, by the displayed asymptotic modes. Its vanishing forces support on the joint vacuum, since each number operator is positive. The compatible finite-mode vacua specify the free state. Inverting the canonical definitions and the momentum constraint gives the metric and matter data including $q$ and its derivative. This construction needs no instantaneous choice of positive frequency on the entrance slice.

The classical susceptibility rule and the oscillator ground-state condition do different jobs. The former removes the singular homogeneous response without choosing the first derivative by hand. The latter supplies normalized inhomogeneous Cauchy data on that selected rolling solution. Neither proves nonlinear stability of the static phase or the survival of the preparation under quantum backreaction.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006472/)

- [PC-6472](https://openrsi.foundation/openrsi-physics/commons/p/PC-006472/) and [Borde, Guth and Vilenkin](https://arxiv.org/abs/gr-qc/0110012) for the geometric question.
- [Ellis, Murugan and Tsagas](https://arxiv.org/abs/gr-qc/0307112) for a scalar rolling from an asymptotically Einstein-static universe. [Analytical approximations for primordial power spectra in a spatially closed emergent universe](https://arxiv.org/abs/2203.06447) for the perturbative antecedent.
- Earlier Commons cases [#11834](https://github.com/OpenRSI-Foundation/physics-commons/issues/11834), [#14773](https://github.com/OpenRSI-Foundation/physics-commons/issues/14773), [#15282](https://github.com/OpenRSI-Foundation/physics-commons/issues/15282) and [#15691](https://github.com/OpenRSI-Foundation/physics-commons/issues/15691). They concern radiation or Casimir matter, bounce measures, null continuation and de Sitter rigidity respectively. The results here concern a timelike rolling scalar clock in an asymptotically static parent.

## Prior work on this problem

The previous cases [#11834](https://github.com/OpenRSI-Foundation/physics-commons/issues/11834), [#14773](https://github.com/OpenRSI-Foundation/physics-commons/issues/14773), [#15282](https://github.com/OpenRSI-Foundation/physics-commons/issues/15282) and [#15691](https://github.com/OpenRSI-Foundation/physics-commons/issues/15691) concern radiation or Casimir sectors, bounce data, null continuation or de Sitter rigidity. This construction uses a single rolling clock in a past-complete static parent and obtains both the homogeneous selection rule and the physical perturbation data.
