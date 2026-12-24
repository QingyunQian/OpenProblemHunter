# No positive lower bound on the exact-to-Hartree–Fock kinetic ratio

**Theorem.** For two electrons with ordinary Coulomb repulsion there is a sequence of smooth radial confining scalar potentials for which

```math
T_{\rm exact}\ \text{stays bounded},\qquad
 T_{\rm HF}\to\infty .
```

The exact state is a singlet. Each global Hartree–Fock (HF) occupied projector, even allowing complex spin orbitals, is unique and doubly occupies a spatial orbital. Each potential agrees with the same positive quadratic outside a compact set. In particular the infimum of the ratio is zero, and even a single sufficiently late member gives strict negativity in the question.

**Priority and scope.** F. D. Fei already reported a disproof of the sign using four-center Coulomb systems. I do not claim priority for the negative sign. The result here is a quantitative separation for smooth spherical external potentials. It uses an oscillation in a shell and does not impose uniform derivative bounds on the potentials. It makes no claim about small kinetic ratios for molecular potentials. The mechanism is that a small density difference can be very large in relative terms far out in the tail.

## 1. A seed with a strict separation of decay exponents

Use oscillator coordinates in three space dimensions, and first consider

```math
h=-\Delta/2+|x|^2/2,\quad e_0=3/2,\quad
 g(x)=\pi^{-3/4}e^{-|x|^2/2},\qquad
 H=h_x+h_y+\lambda W,\quad W=1/|x-y|.
```

The fixed positive number $`\lambda`$ will be chosen sufficiently small, then kept fixed. Denote the lowest spatial eigenvalue by $`E`$ and the normalized positive spatial ground state by $`\Psi`$. The operator has compact resolvent and positivity improving heat flow (the potential is confining with a repulsive Coulomb singularity). For example the Feynman–Kac weight is positive almost surely between almost every pair of endpoints, since the expectation of the time integral of the Coulomb singularity on a bridge is finite by the integrable endpoint bound proportional to $`[t(T-t)]^{-1/2}`$. Thus the spatial ground state is simple, symmetric and realizes the fermionic ground energy with the spin singlet. This argument applies also with each fixed smooth bounded perturbation below.

The global HF minimizer is closed shell for small coupling, as proved in Section 3. Its normalized real positive orbital $`f`$ solves

```math
(h+\lambda U_f)f=\mu f,\qquad
 U_b(x)=\int\frac{|b(y)|^2}{|x-y|}\,dy .
```

We claim

```math
E-e_0 <\mu .                                  \tag{1}
```

All perturbation statements here are at the unmodulated oscillator. The Coulomb term is infinitesimally operator bounded relative to the oscillator by Hardy's inequality in the relative coordinate and interpolation. Thus the simple isolated eigenvalue admits the ordinary convergent expansion near zero. Write $`Q=1-|g\rangle\langle g|`$, $`J=\langle g,U_g g\rangle`$, and let

```math
b=Q(U_g g),\quad b_2=(Q\otimes Q)W(g\otimes g),\qquad
 S=\langle b,(h-e_0)^{-1}b\rangle,\quad
 D=\langle b_2,(h_x+h_y-2e_0)^{-1}b_2\rangle .
```

Inverses are on the indicated excited spaces. Splitting the reduced resolvent into the two single-excitation spaces and the double-excitation space gives

```math
E=2e_0+\lambda J-\lambda^2(2S+D)+O(\lambda^3).
```

The HF orbital is smooth in $`\lambda`$ near zero in form norm by the strictly positive chart Hessian of Section 3 and the implicit function theorem. Its first derivative at zero is $`v=-(h-e_0)^{-1} b`$ by the orbital equation. Hence

```math
\langle f,h f\rangle=e_0+\lambda^2 S+O(\lambda^3),\qquad
 \langle f,U_f f\rangle=J-4\lambda S+O(\lambda^2),
```

using normalization in the first identity and the four equal linear terms in the second. Consequently $`\mu=e_0+\lambda J-3\lambda^2 S+O(\lambda^3)`$.

Here are elementary estimates that decide the sign without truncating the Hilbert space. The radial Gaussian Coulomb potential is $`U_g(r)=\operatorname{erf}(r)/r`$ by spherical integration. We have

```math
J=\sqrt{2/\pi},\qquad
 \|U_g g\|^2=\frac4{\sqrt\pi}\int_0^\infty e^{-r^2}\operatorname{erf}(r)^2\,dr=2/3.
```

The first excited energy **in the even subspace** is $`e_0+2`$, giving $`S\le 1/3-1/\pi`$. For $`p_i(x)=\sqrt2 x_i g(x)`$, each of three orthonormal double excitations $`p_i\otimes p_i`$ has gap 2 and matrix element $`J/6`$ with $`W(g\otimes g)`$. Indeed in $`u=(x+y)/\sqrt2`$, $`v'=(x-y)/\sqrt2`$, the factor $`2x_i y_i`$ is $`u_i^2-(v'_i)^2`$. The Gaussian mean of the first term is $`1/2`$ and the mean of the second weighted by $`1/|v'|`$ and renormalized is $`1/3`$. Therefore

```math
D\ge 3(J/6)^2/2=1/(12\pi),\qquad
 S-D\le 1/3-13/(12\pi)<0.
```

This proves (1), since the leading difference $`E-e_0-\mu`$ is $`\lambda^2(S-D)`$.

## 2. The marginal is relatively small in a distant shell

Let $`u(x)=\|\Psi(x,\cdot)\|_{L^2_y}`$, so the two spatial densities are $`2u^2`$ and $`2f^2`$. The Hilbert-space norm inequality gives in the weak sense

```math
(h-(E-e_0))u\le 0 .                              \tag{2}
```

For detail, differentiate $`(\|\Psi(x,\cdot)\|^2+\delta^2)^{1/2}`$ twice in $`x`$. The sum of the squared derivative terms after subtracting the squared real inner products is nonnegative by Cauchy–Schwarz. Thus the Laplacian is bounded below by the real pairing with $`\Delta_x\Psi`$ divided by the regularized norm. Substitute the equation and $`h_y+\lambda W\ge e_0`$, then let $`\delta`$ decrease to zero on compact subsets. Operator-domain regularity from the relative bound above justifies the derivatives by local approximation. Both $`u`$ and $`f`$ are in the oscillator form domain.

Choose $`a<b'`$ with $`E-e_0< e_0+a < e_0+b'<\mu`$. For $`F_c(r)=r^c e^{-r^2/2}`$,

```math
h F_c/F_c=e_0+c-\frac{c(c+1)}{2r^2}.
```

Consequently $`F_a`$ is a supersolution of (2) in a sufficiently distant exterior domain, while $`F_{b'}`$ is a subsolution of the HF orbital equation there. Indeed $`U_f\to0`$ by radial symmetry and the unit mass bound $`U_f(r)\le1/r`$. The functions are radial by ground-state simplicity and uniqueness of the HF occupied space. The positive HF representative follows by taking the modulus in the restricted variational problem and applying the positive ground-state principle to its equation. The Hartree potential is bounded by the translated Hardy inequality.

On a sufficiently large sphere choose positive constants giving $`u\le C F_a`$ and $`f\ge c_0 F_{b'}`$. One may take radial Sobolev traces there. The inequalities extend to its exterior by testing the respective differences with their positive parts having zero boundary trace. Both exterior zeroth-order coefficients are positive and the positive parts lie in the form domain, so no boundary condition at infinity needs to be inferred from a formal asymptotic expansion. We conclude

```math
u^2/f^2\ \longrightarrow\ 0 .                       \tag{3}
```


## 3. An exact transform and uniform control of the unrestricted minimum

For a positive smooth radial multiplier $`m`$ equal to 1 off a compact set, bounded away from zero, set

```math
h_m=h+\frac{\Delta m}{2m}.
```

For every fixed such $`m`$, multiplication by $`m`$ is invertible on the form domain. Integration by parts gives the identity

```math
\langle m v,h_m m v\rangle
 =\int m^2\left(\frac12|\nabla v|^2+\frac12 |x|^2|v|^2\right)\,dx .       \tag{4}
```

Thus with two particles, the change $`\Psi_m=(m\otimes m)V_m`$ simply inserts the weight $`m(x)^2m(y)^2`$ in the norm and total energy forms of $`V_m`$, with **no derivatives of the weight**. The multiplication also preserves determinant structure in both directions. Only the total energy has this simplification. The separate kinetic energy keeps a gradient cost.

Here is a uniform argument for HF, since a restricted stationary point would not suffice. Use the complex one-particle spin space and its form norm $`\|z\|_{\mathcal F}^2=\langle z,(1+h)z\rangle`$. In transformed variables parametrize a two-orbital subspace near the unperturbed occupied space $`G=g\otimes\mathbb C^2`$ by the graph of $`Z:G\to G^\perp`$. Use the sum of squared form norms on its two columns as squared graph norm. Take the wedge of $`g\uparrow+Z(g\uparrow)`$ and $`g\downarrow+Z(g\downarrow)`$ and divide its weighted energy by its weighted squared norm. All derivatives below are in the real sense, allowing arbitrary complex variations.

At $`\lambda=0,m=1`$ the quotient is

```math
2e_0+\operatorname{Tr}[(I+Z^*Z)^{-1}Z^*(h-e_0)Z].
```

Its Hessian at zero is coercive in graph norm by the oscillator gap. It stays coercive, with a common positive constant, on a sufficiently small convex graph ball for all small $`\lambda\ge0`$ and $`\|m-1\|_\infty`$. To see the uniformity, the wedge is a degree-two polynomial with values in the two-body form space (use the product rule for each separated tensor). Weighted numerator and denominator are continuous polynomials on this space of columns. Their coefficients through second derivatives on bounded balls change by $`O(\lambda+\|m-1\|_\infty)`$ from the base values, using (4), Cauchy–Schwarz and the Coulomb form bound. The denominator is at least $`(\inf m)^4\det(I+Z^*Z)`$. This proves the assertion by continuity.

All global minima lie in this ball. For any competing subspace of weighted quotient at most the trial quotient at $`G`$, choose unweighted orthonormal columns $`z_1,z_2`$ in it. The Coulomb form is nonnegative and (4) bounds the unweighted noninteracting energy from above by the trial quotient times $`(\sup m/\inf m)^4`$. Thus

```math
\sum_i\langle z_i,(h-e_0)z_i\rangle=O(\lambda+\|m-1\|_\infty).
```

The gap bounds the squared form norms of both components perpendicular to $`G`$. The two projected columns in $`G`$ have Gram matrix close to identity. Inverting this two-by-two change of frame gives an arbitrarily small graph norm when the parameters are sufficiently small. Existence follows by compact embedding of the oscillator form space in $`L^2`$, applied to these orthonormal columns, and lower semicontinuity of the positive weighted forms. Strict convexity gives a unique minimizing subspace. At $`m=1`$ the coercive Hessian also gives the smooth branch used in Section 1, by solving the gradient equation in the form space using its Riesz isomorphism.

Invariance under every constant spin rotation forces this unique graph map to intertwine the spin action. Its image columns have a common spatial factor with the respective input spins, by irreducibility of the two-dimensional spin representation. Hence the minimum is restricted even among unrestricted determinants. The physical determinant is obtained by multiplying back by $`m`$, which does not act on spin. Rotation invariance and positivity give a radial orbital.

Fix $`\lambda>0`$ small enough for all the preceding requirements. As $`m\to1`$ uniformly, the transformed exact minimizers converge in two-body form norm to $`\Psi`$ and the transformed restricted orbital to $`f`$, with normalized weights and positive signs. For the exact case the two weighted positive forms differ from their unweighted versions by relative $`o(1)`$, so that the unweighted Rayleigh quotient tends to $`E`$. Use the spectral gap above the simple ground state to obtain form convergence. For HF the quotients converge uniformly on the common graph ball, and the uniform positive Hessian bounds the squared distance from the unperturbed minimizing graph by a constant times the excess in the unperturbed quotient. Normalizing the orbital in the weighted norm preserves convergence.

## 4. Convert the density ratio into a kinetic ratio

Fix a nonzero smooth real radial bump $`\chi`$ in a shell away from zero and a number $`A>0`$. Use

```math
m_j(x)=1+(A/j)\chi(|x|)\sin(j|x|).
```

For all sufficiently large integers $`j`$ these multipliers meet the preceding conditions. Their gradients are uniformly bounded for fixed $`\chi,A`$ and equal $`A\chi(r)\cos(jr)\widehat x+O(1/j)`$. For either the exact or the HF state the physical kinetic energy therefore has limit

```math
T_j\longrightarrow T_{\rm seed}
                           +\frac{A^2}{4}\int\chi^2\rho_{\rm seed}.    \tag{5}
```

Indeed, by strong form convergence one can replace the transformed vectors by the seed vector when differentiating the product of the two multipliers and the vector. The terms with a single cosine vanish by radial integration and the Riemann–Lebesgue lemma, since the undifferentiated times differentiated wave function is integrable. The squared cosine gives $`1/2`$ in the limit. The other $`1/2`$ is the kinetic prefactor. The density already counts both particles.

For each large integer $`M`$, choose a shell where $`u^2\le M^{-2} f^2`$ by (3), and a nonzero bump in it. Choose $`A`$ so the added HF term in (5) is $`M`$, possible by positivity of $`f`$. The added exact term is at most $`1/M`$. Now take **one finite** $`j`$ sufficiently large for both kinetic limits to have error below $`1/M`$, with the HF conditions also satisfied. In oscillator coordinates this gives

```math
T_{j,\rm exact}\le T_{\rm exact,seed}+2/M,\qquad
              T_{j,\rm HF}\ge T_{\rm HF,seed}+M-1/M.
```

No uniformity in the shell or in $`A`$ was used.

Finally, in physical coordinates $`x=\lambda y`$, take

```math
v(x)=\lambda^{-2}\left(\frac{|y|^2}{2}
                   +\frac{\Delta_y m_j(y)}{2m_j(y)}\right).
```

The physical Hamiltonian with unit Coulomb repulsion is unitarily equivalent to $`\lambda^{-2}`$ times the oscillator-coordinate Hamiltonian with coupling $`\lambda`$. Both kinetic energies scale by the same fixed positive factor. This proves the theorem with conventional kinetic and Coulomb coefficients.

The accompanying program checks key constants and differential identities. It does not approximate a many-electron ground state or replace the existence and comparison arguments.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
