# Boosted half-space first laws in a finite-dimensional approximate code

**PC-014102 · Partial construction**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Claim and scope

Here is a family of isometric codes with a regulated free Weyl field in $3+1$ dimensions. The reference links give flat areas on the faces of a cubic grid. One encoding simultaneously enforces, at its reference state, the first-order relation
$$
\dot S_{\mathrm{physical}}=\dot S_{\mathrm{matter}}+\dot S_{\mathrm{geometry}}=0
\tag{1}
$$
on all parallel planes between successive layers of cells. The two contributions are entropies of specified separate decoder outputs. Complementary recovery of the two logical sides becomes arbitrarily accurate. Microscopic single-share erasures can also be corrected exactly.

Finite-dimensional unitary flows on the code converge on fixed wave packets to free-field changes of inertial frame. For particle-hole perturbations we prove convergence **also of the entropy derivatives**. In coordinates of any fixed inertial frame the limiting geometric derivative for the plane $x^1=a$ is
$$
-2\pi\int_{x^1>a}(x^1-a)\,\dot T^{00}(0,\mathbf x)\,d^3x .
\tag{2}
$$
In particular $\dot T^{00}$ is the component with two contractions against the normal of that frame. We give a nonzero example which changes under an arbitrarily small boost. For packets with timelike Fourier transfer separated from the light cone we check compatibility of all these plane integrals with one linearized metric.

The geometry tested is that of **integrated flat plane areas** in observer coordinates. The construction builds in the free-field dynamics and tunes the encoding at the reference state. It does not derive those dynamics from a local microscopic Hamiltonian. The response of individual links is not asserted to recover a pointwise metric. We take first derivatives at each regulator before removing the cutoff. These restrictions leave open the general emergent-gravity question.

## 1. Encoding the entropy response

Take any finite array of matter factors with a pure reference $\Omega$. For each of the chosen cuts $c$, let $R_c$ denote the right side and $\rho_c$ its reference state. Use natural logarithms. Put
$$
k_c=(I-|\Omega\rangle\langle\Omega|)(-\log\rho_c\otimes I)\Omega ,
$$
extending the logarithm by zero on the kernel. For a normalized path with tangent $v\perp\Omega$ the matter entropy derivative is $2\operatorname{Re}\langle k_c,v\rangle$, using the inner product linear in the second slot. This works also for deficient rank. On a smooth pure-state path the initially zero squared Schmidt coefficients are $O(t^2)$ by the singular value perturbation bound, hence contribute $o(t)$ to entropy. The positive cluster obeys the ordinary trace derivative formula. The same centered vector is obtained from the other side by the Schmidt decomposition.

Give every nearest-neighbor link of the open cubic grid a pair of registers in the state
$$
\chi=2^{-1/2}(|00\rangle+D^{-1/2}\textstyle\sum_{j=1}^D |jj\rangle),\qquad
b=2^{-1/2}(-|00\rangle+D^{-1/2}\textstyle\sum_{j=1}^D |jj\rangle).
$$
Here $D>1$ is an integer. On either endpoint the reference entropy is $s_0=\log 2+\tfrac12\log D$, and the centered modular vector of this pair is $g b$ where $g=\tfrac12\log D$. Write $X$ for the product of all reference pairs, $X_e$ for the product with link $e$ changed to $b$. These are orthonormal. The centered vector for the geometric registers on $R_c$ is $g\sum_{e\in E_c}X_e$, where $E_c$ consists of the links crossing $c$. Fully internal links do not contribute. At spacing $\ell$, the conversion $4G_{\rm reg}=\ell^2/s_0$ makes the reference entropy times $4G_{\rm reg}$ the flat area of any union of separating cell faces. This is a calibration on grid faces, with no assumption of isotropy of staircase approximations to oblique planes.

Parallel layer cuts have disjoint $E_c$. Assign $y_e=k_c/(g|E_c|)$ to their crossing links, zero elsewhere. Define
$$
F=\sum_e |y_e\rangle\langle y_e|,\quad A=(I+F)^{-1/2},\qquad
V\psi=A\psi\otimes X-\Omega\otimes\sum_e X_e\langle y_e,A\psi\rangle .
\tag{3}
$$
Then $V^\dagger V=A(I+F)A=I$, and $V\Omega=\Omega\otimes X$. In each cell put the matter modes and the link endpoints there. The decoder separates these registers. For the path tangent $v$, the decoded matter derivative is $2\operatorname{Re}\langle k_c,Av\rangle$, and the decoded geometric derivative is
$$
-2g\operatorname{Re}\sum_{e\in E_c}\langle y_e,Av\rangle
=-2\operatorname{Re}\langle k_c,Av\rangle.
$$
At the reference the two outputs on that side are a product, so their modular logarithms add on the support. This proves (1) for both sides. No exact entropy decomposition at finite displacement is used.

After discarding all links the matter channel is
$$
\rho\longmapsto A\rho A+\Omega\Omega^\dagger\operatorname{Tr}[(I-A^2)\rho].
$$
Its diamond distance from identity is at most $2\|I-A\|+\|I-A^2\|\le 2\|F\|$, by expansion of the first term and the completely positive norm of the second. Tracing out the other side commutes with local discards. Thus each side recovers its own logical subsystem with this bound even in the presence of a reference. For every grid choose $D$ so that
$$
(1+\max_c\|k_c\|)\sum_c\frac{\|k_c\|^2}{g^2 |E_c|}\le 1/L
\tag{4}
$$
where $L$ is the regulator index tending to infinity. This bounds both $\|F\|$ and the absolute first-order error from replacing $Av$ by $v$ for unit tangents. There is no efficiency claim on link dimensions. Large modular fluctuations of the links allow nonvanishing entropy response as recovery error vanishes.

If desired, encode each cell locally into three shares by
$|j\rangle\mapsto q^{-1/2}\sum_r |r,r+j,r+2j\rangle$
over an odd prime field with $q$ at least the cell dimension. Any two shares determine $j,r$, and can reversibly output $j$ and the missing share value, which is uniform independently of $j$. This corrects any one erased share. Whole-cell isometries preserve the cut entropies. This inner code protects microscopic shares and plays no role in the approximate complementary recovery estimate.

## 2. A finite Weyl sea and boosts

Use the Cauchy-data space $\mathcal H=L^2(\mathbb R^3,\mathbb C^2)$, with Fourier waves $e^{i\mathbf p\cdot\mathbf x}$, Hamiltonian $h=\boldsymbol\sigma\cdot\mathbf p$ and negative-energy projector $P$. At integer $L$ take $N=2L^2+1$ momenta per coordinate, $p_j=j/L$ with $-L^2\le j\le L^2$. Their discrete Fourier sites are $x_d=2\pi Ld/N$ with the same index range, so $\ell=2\pi L/N$. Let $P_L$ fill the negative spinor at every momentum (choose one at zero) and let $\Omega_L$ be this Slater determinant. Order sites with decreasing first coordinate so every right half-space is a prefix of the occupation factors. Its usual fermionic reduction agrees with the tensor-factor reduction. Use (3) for this reference and all layer cuts normal to the first coordinate.

Embed momentum vectors as normalized piecewise constants on cubes of side $1/L$ centered at the grid momenta. Write $E_L$ for the range projection. Thus $E_L\to I$ and $P_L\to P$ strongly by density and pointwise convergence away from zero. Write $Q_L$ for the site projector on a right half-space whose cut position tends to $a$. Then $Q_L\to Q=1_{x^1>a}$ strongly. To see this, start with smooth compact momentum data. Its cell averages after discrete Fourier transformation, divided by $\ell^{3/2}$, converge uniformly on bounded spatial sets to the ordinary unitary inverse Fourier transform by Riemann sums. Norms on fixed spatial boxes converge, as do norms on their intersections with the half-space. Unitarity and convergence of total norms bound the tails by passing to large boxes. Polarization gives weak convergence on a dense set and the projection identity gives strong convergence. All grid operators here are extended by zero off their grid.

For clarity the continuum action is specified directly. On each sheet $p^0=\pm|\mathbf p|$ of free solutions, a boost sends $p$ to $p'=\Lambda p$ and the Fourier coefficient to
$$
f'(\mathbf p')=\frac{|p^0|}{|p'^0|} S f(\mathbf p),\qquad
S=\exp(\eta\,\boldsymbol\sigma\cdot\mathbf n/2)
$$
for rapidity $\eta$ with $p'^0=p^0\cosh\eta+(\mathbf n\cdot\mathbf p)\sinh\eta$. Indeed $S(p^0 I+\boldsymbol\sigma\cdot\mathbf p)S^\dagger=p'^0 I+\boldsymbol\sigma\cdot\mathbf p'$ maps the occupied spinor line on that sheet to the new one. On that line the squared norm factor of $S$ is $|p'^0|/|p^0|$, also the momentum Jacobian. This proves unitarity and preservation of $P$. Rotations act by spin rotations and translations by plane-wave phases. These are the free Weyl actions on Cauchy data, including the spin double cover.

Here is one choice of finite generators. For any of the three coordinate boost or rotation groups $e^{itK}$, clamp the spectral values of $K$ to $[-m,m]$, giving $K^{(m)}$. Use the finite Hermitian generator
$$
P_L K^{(m)}P_L+(E_L-P_L)K^{(m)}(E_L-P_L).
$$
For fixed $m$ this converges strongly to $K^{(m)}$ because $P$ reduces $K$. Power series give strong convergence of the flows uniformly for $t$ in compact intervals. Removing the clamp has the same compact-time strong convergence by the spectral theorem. Choose a common slowly increasing $m(L)$ by testing the first $m$ vectors of a countable dense set on $|t|\le m$ for the finite list of generators, making the grid-to-clamped error below $1/m$ once $L$ is sufficiently large. Use grid momentum and $h$ directly for translations. Finite products therefore converge to the corresponding inertial transformations, and different factorizations of the same spin transformation agree in the limit on fixed packets.

Second quantize these finite unitaries, removing the determinant phase of the filled subspace so the reference is fixed. A particle-hole vector $c^\dagger(u)c(v)\Omega_L$ with $u\in E_L-P_L$ and $v\in P_L$ transforms by applying the one-particle unitary to both packets. Here membership in a projection denotes membership in its range. Encode each flow $W$ by $VWV^\dagger+I-VV^\dagger$, including the optional inner isometries in $V$. Thus changing frame acts on the prepared state within one fixed physical code at each cutoff. The same construction works for any fixed number of particles and holes by multilinearity. The convergence is on fixed packets, with no operator-norm convergence asserted on the full code.

## 3. The entropy derivative survives the limit

Convergence of state vectors alone would not suffice here. For finite occupied and spatial projections $P,Q$ temporarily suppress the cutoff. Let
$$
S=PQP|_{P},\quad T=(I-P)QP,\quad k(s)=\log[(1-s)/s].
$$
The matter derivative for the particle-hole tangent $c^\dagger(u)c(v)\Omega$ is
$$
2\operatorname{Re}\langle u,Mv\rangle,\qquad M=T k(S).
\tag{5}
$$
Set endpoint values of the finite logarithm to zero. Indeed a Slater determinant restricted to $Q$ has independent occupation probabilities given by the eigenvalues of $QPQ|_Q$. This follows by singular-value decomposition of $Q$ on the occupied orbitals, writing each orbital as a sum of orthogonal inside and outside modes. The entropy is the trace of binary entropy of the compression. Rotating the occupied subspace with generator $|u\rangle\langle v|-|v\rangle\langle u|$ gives the stated tangent and projection derivative $|u\rangle\langle v|+|v\rangle\langle u|$. Differentiation gives (5) using $k(QPQ)QP=QP k(PQP)$ on the occupied space. Eigenvalues at endpoints have zero first derivative and quadratic departure, also seen from the squared singular values of the inside and outside orbital maps.

The key is $T^\dagger T=S(1-S)$. Consequently $M$ admits uniform approximation in operator norm, for **all** projection pairs, by $T p(S)$ with polynomials $p$. The error is at most
$$
\sup_{0<s<1}\sqrt{s(1-s)}\,|k(s)-p(s)|.
$$
This tends to zero for a suitable sequence, by first clamping the logarithm and then approximating the continuous clamped function uniformly. This also defines $M$ for the continuum projections with singular endpoints. Polynomial expressions converge strongly by Section 2. Thus $M_L\to M$ strongly with uniformly bounded norms, and (5) passes to the limit for any converging packet pair, including the transformed ones. Equation (4) makes the difference between this and the decoded matter derivative vanish. Linearity over the reals permits finite sums of such tangents.

## 4. Evaluation in any observer frame

We give the half-space calculation to identify the limiting observable and fix constants. First take $a=0$. After partial Fourier transformation in the transverse coordinates and a spin rotation depending only on transverse momentum, the fibers have
$$
h=p\sigma_3+\mu\sigma_1,\qquad p=p_1,\quad \mu=|\mathbf p_\perp|>0 .
$$
The excluded fiber has measure zero. Put $p=\mu\sinh s$ and use the unitary rapidity coordinate with the square root of $dp/ds$. Normalized negative and positive spinors are respectively
$$
v_s=\frac{(-e^{-s/2}, e^{s/2})^t}{\sqrt{2\cosh s}},\qquad
u_s=\frac{(e^{s/2},e^{-s/2})^t}{\sqrt{2\cosh s}} .
$$
The half-line projector has momentum kernel $\tfrac12\delta(p-q)-\tfrac{i}{2\pi}\operatorname{pv}(p-q)^{-1}$ from the Fourier transform of the step function. Taking the two spinor overlaps with the Jacobians gives
$$
S(s,t)=\tfrac12\delta(s-t)-\frac{i}{4\pi}\operatorname{pv}\frac1{\sinh((s-t)/2)},\qquad
T(s,t)=\frac{i}{4\pi\cosh((s+t)/2)} .
$$
For the negative-negative overlap the numerator before division by $p-q$ is $\mu\cosh((s+t)/2)$, and for positive-negative it is $-\mu\sinh((s-t)/2)$. This cancels the latter singularity.

In the rapidity Fourier convention $e^{-i\kappa s}$ the multiplier of $S$ is $(1-\tanh(\pi\kappa))/2$. For example, expand $1/\sinh(s/2)=2\sum_{j\ge0}e^{-(j+1/2)s}$ on the positive semiaxis and integrate against $\sin(\kappa s)$. The sum $\sum_{j\ge0}2\kappa/((j+1/2)^2+\kappa^2)=\pi\tanh(\pi\kappa)$ is the logarithmic derivative of the Euler product for $\cosh(\pi\kappa)$, obtained from the sine product by doubling. Thus $k(S)=2\pi(-i\partial_s)$ on smooth compact negative-energy data.

The symmetric boost generator $K=(x^1 h+h x^1)/2$ on negative energy is precisely $-i\partial_s$. In momentum space $K=ih\partial_p+i\sigma_3/2$. Differentiating the eigenspinor equation cancels the off-diagonal term, and the rapidity Jacobian cancels the diagonal half-derivative of the energy. Equivalently the negative-energy boost shifts packet arguments by $+\eta$ and the positive-energy boost by $-\eta$. Translation gives, on smooth packets, the identity
$$
\langle u,M_a v\rangle
=2\pi\langle u,1_{x^1>a}\,\tfrac12\{x^1-a,h\}v\rangle .
\tag{6}
$$
Initially one may take momentum supports away from the transverse origin. For smooth compact momentum data away from $\mathbf p=0$ the identity extends by transverse cutoffs, since the right side differentiates only in longitudinal momentum before the spatial projection. The left side is bounded as in Section 3. No assertion of boundedness for the full boost generator is required.

For precision about the stress convention, let $u,v$ now denote the two Weyl solutions, set $\sigma^\mu=(I,\boldsymbol\sigma)$ and $D^\mu=(\partial_t,-\nabla)$. Define the linearized, vacuum-subtracted stress by the polarized symmetric free-field expression
$$
\dot T^{\mu\nu}
=2\operatorname{Re}\frac i4
\big(u^\dagger\sigma^\mu\overleftrightarrow D^\nu v
    +u^\dagger\sigma^\nu\overleftrightarrow D^\mu v\big),
$$
where the derivative on the left factor is subtracted. The Weyl equation and wave equation give $\partial_\mu\dot T^{\mu\nu}=0$. The spin transformation in Section 2 gives the vector law for $u^\dagger\sigma^\mu v$, so this is a Lorentz tensor. Its $00$ component is the real part of $u^\dagger hv+(hu)^\dagger v$. Integration by parts in (6) has zero boundary weight and gives (2) after (1) and (5). Transformed packets are precisely Cauchy data in the transformed coordinates, using the inverse transformation for passive changes of observer. The formula therefore holds for every fixed future timelike unit normal, and translations and rotations let the observer place the plane anywhere. One uses the same family of parallel physical cuts in the observer's coordinates.

**A boost test.** Integrating by parts in $T k(S)$ gives the rapidity kernel of $M_a$ from negative to positive energy,
$$
\frac14\operatorname{sech}((s+t)/2)\tanh((s+t)/2)
\,e^{-ia\mu(\sinh s-\sinh t)} .
$$
The two opposite rapidity translations leave the prefactor unchanged. For $a\ne0$ the phase changes to first order, with phase-angle derivative of magnitude $|a|\mu(\cosh s+\cosh t)$. Choose small smooth packet supports around a common nonzero transverse momentum and $s+t\ne0$. A relative phase of the packets makes the real part of the derivative nonzero, by continuity of the kernel on these supports. One can make the unboosted response nonzero too by avoiding the two exceptional quadratures. For $a=0$ the aligned boost preserves the wedge and its response, as it should.

## 5. A consistency check across frames

For a useful subclass one can check that the integrated area variations agree across frames with **one** smooth linearized metric. Take finite sums of the above smooth compact momentum packets, avoiding zero momentum. Require that every positive and negative sheet momentum pair appearing in a bilinear has timelike difference bounded away from the light cone. This includes the preceding boost test with sufficiently small supports. At common nonzero transverse momentum the two group velocities differ, so the difference of the opposite-sheet null four-momenta is strictly timelike.

Then $\dot T$ is a spacetime Schwartz tensor. Indeed its Fourier transform is a pushforward of smooth compact data under $(\mathbf p,\mathbf q)\mapsto(|\mathbf p|+|\mathbf q|,\mathbf p-\mathbf q)$ and the reflected map. The differential has full rank unless $\hat{\mathbf p}=-\hat{\mathbf q}$, which was excluded. In local submersion coordinates the pushforward has smooth compact density. With signature $(-+++)$ choose the Schwartz tensor $h_{\mu\nu}^{\rm met}$ by trace reversal and
$$
\Box\bar h_{\mu\nu}^{\rm met}=-16\pi G\,\dot T_{\mu\nu},
\qquad \Box=-\partial_t^2+\nabla^2 .
$$
Division by the wave symbol is regular on this support. Conservation gives harmonic gauge. This auxiliary solution tests compatibility and is never used to define the encoding.

In any inertial frame the $00$ equation gives
$\partial_i\partial_j h^{\rm met}_{ij}-\nabla^2 h^{\rm met}_{ii}=16\pi G\,\dot T_{00}$
with spatial indices summed, by the linearized Einstein tensor identity. Integrate over the transverse plane. Transverse derivatives vanish by decay, leaving
$$
\dot{\mathcal A}''(a)=-8\pi G\int_{x^1=a}\dot T_{00}\,d^2x_\perp,\qquad
\dot{\mathcal A}(a)=\tfrac12\int_{x^1=a}(h^{\rm met}_{22}+h^{\rm met}_{33})\,d^2x_\perp .
$$
Integrating twice from $+\infty$ shows $\dot{\mathcal A}/(4G)$ equals (2) in every frame. Conversely if a decaying smooth metric gives those integrated responses, the same differentiation implies vanishing plane integrals of the normal-normal equation residual for every plane on that slice. Fourier transformation in the offset gives the spatial Fourier transform along each normal line, so the residual vanishes. Varying the timelike normal then gives the tensor equation by polarization.

The comparison is in area per $4G$, or equivalently in metric perturbation per unit coupling. The regulator calibration has $G_{\rm reg}\to0$. Individual link responses in (3) share the plane signal equally and are not local samples of this auxiliary metric. Establishing local reconstruction, a regulator-independent finite neighborhood of nonlinear perturbations and microscopic emergence of the assumed free dynamics would require additional arguments.
