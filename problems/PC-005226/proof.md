# The mixed trap response of the two level-two Laughlin states

[PC-5226](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5226) asks for a thermodynamic cubic coupling. I give an exact finite-size functional on the whole space of radial test profiles and a conditional way of passing to a planar coefficient. There are two distinct issues. Translation symmetry fixes the finite-volume response to affine orbital energies. It does not make the mixed level-two response identically zero. Extracting the thermodynamic coefficient also requires control of the edge limit.

## Two canonical states

Use Bargmann variables $z=(x+iy)/(\sqrt2\ell_B)$, one-particle norm squared $m!$ for $z^m$, and $V_l$ the sum of the orthogonal projectors of unordered pairs onto relative degree $l$. Set the contact coefficient to one. All energies of a projected quadratic trap are constant in each fixed total degree, so they drop out of the reduced resolvents below. Put
$$
D=\prod_{i<j}(z_i-z_j)^2,\quad L=N(N-1),\quad
p_j=\sum_i z_i^j,\quad B^\dagger=p_1/\sqrt N,\quad B=\sum_i\partial_i/\sqrt N.
$$
In degree $L$ the zero space of $V_0$ is spanned by $D$. In degree $L+2$ it is spanned by the orthogonal vectors
$$
C=p_1^2D,\qquad Q=(Np_2-p_1^2)D .
$$
Indeed each contact constraint requires vanishing at pair coincidence, and pair symmetry requires at least a double zero. Divisibility by the product leaves symmetric polynomials of degree zero or two. Also $BD=BQ=0$ and $[B,B^\dagger]=1$.

Use normalized real continuations $G_g,Q_g$ from $D,Q$ in their respective $B$-kernels for $V_0+gV_2$. They exist locally by simplicity there. Both pseudopotentials commute with the center-of-mass (COM) oscillators since every pair projector changes only its relative coordinate. Thus $C_g=(B^\dagger)^2G_g/\sqrt 2$ is an exact normalized continuation from $C$. This fixes the rotation of the low-energy doublet even if its two energies meet. The signs are fixed by the displayed polynomials.

With a **fixed** reference $R_N$ define
$$
U=\sum_m u_m \hat n_m,\qquad
u_m=\int_0^\infty e^{-t}\frac{t^m}{m!}\,u(\sqrt{2t}\ell_B-R_N)\,dt .
$$
In the frame transported by these states the order-$\epsilon$ Hamiltonian is the compression of $\epsilon U$. This is ordinary first-order block perturbation theory at each $g$. An off-diagonal element in this frame is not an eigenvalue shift of a nondegenerate state. Define
$$
\mathcal B_N[u]=\left.\partial_g\langle Q_g|U|C_g\rangle\right|_{g=0}.
$$
This quantity is linear in the bump and measures the $g\epsilon$ coefficient. It involves no division by a small splitting of the two edge states.

## Two identities valid at every size

First the exact Ward identity is
$$
\langle Q_g|U|C_g\rangle
=\frac{1}{\sqrt 2}\langle Q_g|[[U,B^\dagger],B^\dagger]|G_g\rangle,
\qquad
[[U,B^\dagger],B^\dagger]=
\frac{1}{N}\sum_{m\ge0}\sqrt{(m+1)(m+2)}
(u_{m+2}-2u_{m+1}+u_m)a_{m+2}^\dagger a_m .
\tag{1}
$$
Indeed $\langle Q_g|B^\dagger=0$ kills two terms of the double commutator, and the remaining one-body identity follows by applying the raising operator twice. Constant and quadratic radial traps therefore give zero at **every** $g$.

Second, write $P$ for the full kernel projection in degree $L+2$ and $R$ for the inverse of $V_0$ on its orthogonal complement, extended by zero. For $X=C,Q$ put
$$
T_X=-R V_2X .
$$
These are the derivatives of the real branches scaled to have their original norms. Differentiating the eigenvalue equation gives the complement component. The kernel component vanishes by fixed norm and distinct COM occupation. Equivalently
$$
\mathcal B_N[u]=\sum_{m=0}^{L+2} b_m u_m,\quad
b_m=\frac{\langle T_Q|\hat n_m|C\rangle+\langle Q|\hat n_m|T_C\rangle}
{\|C\|\,\|Q\|}.
\tag{2}
$$
The negative signs in both derivatives are needed. The COM branch supplies an independent smaller solve since $T_C=p_1^2 T_D$ with $T_D$ computed at degree $L$. Equations (1) and (2) imply $\sum b_m=\sum m b_m=0$.

## A sign proof without diagonalization

For $N=2$, both relative states are eigenvectors of the pair projectors, hence the derivative vanishes. For $N=3$ I claim
$$
 b_6<0,\qquad b_m=0\quad(m>6).
\tag{3}
$$
Use orthonormal coordinates $x=(z_1-z_2)/\sqrt2$, $y=(z_1+z_2-2z_3)/\sqrt6$, $w=p_1/\sqrt3$. Up to positive factors $D=F=x^2(3y^2-x^2)^2$, $C=w^2 F$, $Q=(x^2+y^2)F$. For $M=6,8$ define
$$
H_M=\big[y^M+(-y/2+\sqrt3x/2)^M+(-y/2-\sqrt3x/2)^M\big]/3 .
$$
In the relative symmetric sector of degree $M$, the contact projector for particles 1 and 2 extracts the $y^M$ term. Summing its three conjugates shows that the range of $V_0$ is exactly the line of $H_M$, with positive eigenvalue $1+2(-1/2)^M$. Take $X_6=F$ and $X_8=(x^2+y^2)F$. The overlap $\langle H_M|V_2|X_M\rangle$ is strictly positive. Each pair contributes the same number, and the 12 term is the product of the two strictly positive coefficients of $x^2y^{M-2}$ times $2!(M-2)!$. Therefore $T_C$ is a strictly **negative** multiple of $w^2 H_6$, and $T_Q$ a strictly negative multiple of $H_8$.

Now project particle 3 onto orbital 6. In the remaining orthogonal variables $x$ and $(z_1+z_2)/\sqrt2$, both $C$ and $Q$ have just a positive multiple of $x^2$ as coefficient of $z_3^6$. Indeed only the terms $x^2 w^2 y^4$ and $x^2 y^6$, respectively, contribute. Higher powers of $z_3$ are absent. In each tangent the $x^2$ component of that coefficient is strictly negative by the preceding paragraph. Terms independent of $x$ in the tangents are orthogonal to it. Thus both contributions in (2) have negative sign for this particle and all three particles give the same answer. This proves (3).

In particular $e^{-t}\sum_m b_m t^m/m!$ is a nonzero analytic function. In **any** open annulus meeting the physical edge one can choose a smooth nonnegative bump of sufficiently small support giving nonzero mixed response. This existence statement does not say that every fixed bump has a nonzero response. Nor does a finite disk settle a possible asymptotic cancellation.

## A curvature formula and the thermodynamic step

The mixed response can be probed by **one angular transition density**, with no subtraction of nearby energy levels. Write $\rho_m(t)=e^{-t}t^m/m!$, $r=\sqrt{2t}\ell_B$, $s=r-R_N$. Define the signed radial measure $\mu_{N,g}$ by pushing forward
$$
\sum_{m\ge0}\sqrt{\rho_m(t)\rho_{m+2}(t)}
\langle Q_g|a_{m+2}^\dagger a_m|G_g\rangle\,dt
$$
to $s$. This is the radial transition profile with angular momentum two, including the radial integration measure. Let $\dot\mu_N$ denote its derivative at zero. For a smooth bump supported away from the disk origin one has exactly
$$
\boxed{\mathcal B_N[u]=\frac{\ell_B^2}{2\sqrt2 N}\int
\left(u''(s)-\frac{u'(s)}{R_N+s}\right)d\dot\mu_N(s).}
\tag{4}
$$
Indeed $\rho_{m+2}''=\rho_m-2\rho_{m+1}+\rho_{m+2}$ with derivatives in $t$. Integrating by parts twice moves these derivatives onto the bump. Now
$$
\sqrt{(m+1)(m+2)}\,\rho_{m+2}=t\sqrt{\rho_m\rho_{m+2}},\qquad
t\,\partial_t^2 u(s)=\frac{\ell_B^2}{2}(u''-u'/r).
$$
Substituting into (1) proves (4), including the sign of the radial correction. In particular $u=r^2$ has exactly zero curvature in this formula. The finite sum defining the measure uses the interacting eigenvectors and no approximation to their radial shape.

Here is a precise conditional consequence. Put $\mathcal L=2\pi R_N$, $\nu=1/2$, $R_N^2/N\to 2\ell_B^2/\nu$. Assume the following two matching conditions.

1. The measures $\dot\mu_N$ converge against compactly supported smooth tests to $\dot\mu$ and their total variations are uniformly bounded on compact sets. Only the support of the test bump matters for a fixed profile.
2. In the **physical** edge current convention $J(x)=\mathcal L^{-1}\sum j_n e^{2\pi i n x/\mathcal L}$, $[j_n,j_{-n}]=\nu n$, identify the COM doublet with $j_{-1}^2|0\rangle/(\sqrt2\nu)$ and $j_{-2}|0\rangle/\sqrt{2\nu}$ in the indicated order and signs. Require that at mixed order all other terms, including effects of the error of this identification, contribute $o(\mathcal L^{-2})$ to the off-diagonal matrix element. This is a matching assumption about matrix elements after differentiation, stronger than just convergence of the states.

The coefficient of $g\epsilon$ in $g_3$ is then
$$
\boxed{\frac{2\pi^2\ell_B^4}{3\sqrt2\,\nu^{5/2}}
\int u''(s)\,d\dot\mu(s).}
\tag{5}
$$
In fact in the fixed-charge vacuum the relevant cubic monomial is $3j_{-2}j_1^2/\mathcal L^2$. Its normalized matrix element is $6\nu^{3/2}/\mathcal L^2$. Translation-invariant quadratic terms are diagonal in that basis. Multiplying (4) by $\mathcal L^2/(6\nu^{3/2})$ gives (5). For a bump supported in $[-A,A]$ the discarded radial integral before multiplication by the constant is bounded by $\|u'\|_\infty|\dot\mu_N|([-A,A])/(R_N-A)$. This also shows precisely how an uncontrolled response could obstruct the passage to the limit.

Under these hypotheses universal vanishing for all test bumps in a given open interval is equivalent to $\dot\mu$ having affine density there, by the distributional equation $\partial_s^2\dot\mu=0$. If imposed on the whole line for a finite signed measure it requires $\dot\mu=0$. As a normalization check, for a rigid profile displacement with $\dot\mu(ds)=-\sqrt{2\nu}\,\partial_s\dot\rho(s)\,ds/\rho_0$ and $\rho_0=\nu/(2\pi\ell_B^2)$, (5) reduces to $-\int u''\,\partial_s\dot\rho\,ds/(6\rho_0^3)$, also obtained by translating the planar profile by $J/\rho_0$ and expanding the trap energy three times.

The hypotheses on the limiting transition susceptibility and physical current matching have not been derived from the bulk gap alone. Equations (1)–(4) and the strict sign (3) are finite-size results. Equation (5) is a reduction, leaving the thermodynamic susceptibility undetermined.

For context see the [translation constraints of Fern, Bondesan and Simon](https://arxiv.org/abs/1805.04108) and the [nonlinear trapped edge theory](https://arxiv.org/abs/2203.02539). The mixed term in (2) specifically involves the positive-contact-energy complement of the Laughlin zero modes.

## An exactly missing orbital for all $N$

In the computed vectors the entries at $m=5,7,9$ vanish for $N=3,4,5$, respectively. In fact
$$
b_{2N-1}=0,\qquad b_m=0\ \ (m>2N)
\tag{6}
$$
for every $N\ge2$. The argument does not use the values of the positive-energy eigenvalues or the form of $V_2$ beyond preservation of rotations and the COM oscillators.

Separate out the last variable $z=z_N$, write $p=\sum_{i<N}z_i$, $\partial'=\sum_{i<N}\partial_i$, and let $D'$ be the squared Vandermonde of the first $N-1$ variables. Since
$$
D=D'\left(z^{2N-2}-2p z^{2N-3}+\cdots\right),
$$
neither unperturbed state has powers beyond $2N$. At power $2N-1$ the coefficient of $C$ vanishes and the coefficient of $Q$ is $-2NpD'$. It remains to pair the latter with the same power in $T_C$.

Write $T_D=\sum_j t_j z^j$. Translation invariance gives $\partial't_j=-(j+1)t_{j+1}$. Thus
$$
[z^{2N-1}]T_C=t_{2N-3}+2p t_{2N-2}+p^2 t_{2N-1}.
$$
Apply $\partial'$ to this expression. The terms free of an explicit factor $p$ cancel since $-(2N-2)+2(N-1)=0$. The remaining terms are divisible by $p$ and hence orthogonal to $D'$ because $\partial'D'=0$ and $p^\dagger=\partial'$. This proves orthogonality of the displayed coefficient to $pD'$. Orbital projection on the last particle suffices by Bose symmetry. This proves (6) even though the tangents themselves can occupy higher orbitals.

## Reproducible finite profiles

The [exact program](verify.py) uses symmetric monomials specified by sorted powers. Their squared norms are orbit size times the product of factorials. To implement the pair projector on exponents $c,d$, write $z_i=Z+h,z_j=Z-h$, retain only the coefficient times $h^l$, then substitute $Z=(z_i+z_j)/2$, $h=(z_i-z_j)/2$. For $l=2$ the coefficient multiplying $Z^{c+d-2}h^2$ is $((c-d)^2-c-d)/2$. The program multiplies both projector matrices by the same power of two to obtain integers. It solves for the tangent with a bordered linear system, tests the entire residual, metric self-adjointness, the COM lift and (6), then compares every coefficient in (2) to a separate raising-by-two evaluation of (1).

For $N=3$ the vector in ascending orbital order through $m=6$ is
$$
\frac{20}{\sqrt{213082710782337}}\,
(25277,-75831,19431,25277,36969,0,-31123).
$$
The [output](trace/check.txt) gives each nonzero vector as a primitive signed integer row times the positive square root of the listed scale squared. Trailing zeros are suppressed. As a check on magnitude, for the diagnostic $u=t^2$ with orbital energies $(m+1)(m+2)$ one obtains

| $N$ | dimensions at $L,L+2$ | $\mathcal B_N[t^2]$ truncated toward zero |
|---|---|---|
| 2 | 2, 3 | 0 |
| 3 | 7, 10 | $-0.410400$ |
| 4 | 34, 47 | $-0.139809$ |
| 5 | 192, 255 | $-0.072761$ |

This quartic check is not an edge-localized bump. For the stipulated fixed profile one should integrate the actual radial function against the listed vectors using (2). No large-size extrapolation from the table is used.
