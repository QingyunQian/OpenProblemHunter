# Screening with two active crystal channels and a relaxing current

**Result in a specified model.** In the gauged high-density Ginzburg–Landau mean-field theory below, 2Cube45z has no negative transverse Meissner eigenvalue anywhere on its favored branch. CubeX has a negative mixed Cartan eigenvalue in the subinterval $-1\le\alpha<-0.84769444\ldots$ of its favored branch. The unstable polarization can be taken in the plane normal to the common $z$ axis. The location depends on a finite-gap current interaction. I give the coefficient test as well as the numerical example. The gradient couplings beyond leading order are model inputs. This is not a microscopic prediction for a contact NJL interaction.

## Mean-field model

Use a two-star envelope theory at zero temperature. The large common quark momentum is $\mu$, the stress $\delta=M_s^2/(8\mu)\ll\mu$ and the dimensionless stress label $\alpha=\log[\delta/(0.754\Delta_{\rm 2SC})]$ is restricted to $[-1,0.4]$. $\Delta_{\rm 2SC}$ is a fixed reference gap small on the hard scale. The beta-equilibrium chemical potentials are $\mu_f=\mu-Q_f\mu_e$ before the strange momentum shift $-M_s^2/(2\mu)$ and any color potentials. Thus the two active mismatches are opposite with magnitude $\delta$ at $\mu_e=2\delta$. Retain the $us$ and $ud$ color-antitriplet fields, indexed by $I=2,3$, with electric charge $+1/3$. The inactive $ds$ gap is zero.

For each candidate the microscopic gap ansatz is
$$
 \delta\sum_{I=2,3}\sum_{n\in{\cal N}_I}
 \phi_I(x)\, e^{2i q n\cdot(x-u_I(x))}
$$
with the flavor-antisymmetric tensor of each channel understood, $q=1.1997\delta$, and slow envelope $\phi_I=\sqrt{z_I}U e_I$. Here $U$ is a common color rotation in the antitriplet, $e_I$ are coordinate vectors, $z_I$ are dimensionless squared gaps and $u_I$ are displacements. Independent common phases of the two columns are included in $U$. The model retains these locked orientations and per-channel amplitudes. The two shapes are competing variational sectors. For CubeX take the corners $(\pm1,\pm1,\pm1)/\sqrt3$ split by equal versus opposite signs of the first two coordinates. For 2Cube45z take a whole cube and a second rotated $45^\circ$ about $z$. Write $P=|{\cal N}_I|$.

Measure the static grand potential density in units $\nu\delta^2$, with $\nu=2\mu^2/\pi^2$, and derivatives in units $\delta$. The non-gradient density relative to neutral unpaired matter is
$$
 f=2P\alpha z+\tfrac b2 z^2+\tfrac c3 z^3
 +(z_2-z_3)^2+\ell(z_2-z_3)
 -\tfrac12\ell^2-\tfrac12\sum_{a=1}^8\ell_a^2,
 \qquad z=(z_2+z_3)/2.
 \tag{1}
$$

Here $\ell=(\mu_e-2\delta)/\delta$ and $\ell_a=\mu_a/\delta$. This is a quadratic susceptibility truncation of the hard background, including electric neutrality, with no color tadpole. The coefficients of the susceptibility and odd mismatch coupling are part of the specification. At equal gap the radial potential is that of [Rajagopal and Sharma, Eqs. (74)–(79) and Table II](https://arxiv.org/pdf/hep-ph/0605316), using their printed coefficients as exact inputs.

| phase | $P$ | $b$ | $c$ |
|---|---:|---:|---:|
| CubeX | 4 | −15.001 | 37.76 |
| 2Cube45z | 8 | −185.101 | 1294 |

Here is the gradient completion. It specifies the finite-gap physics separately from the tabulated static potential. Let $D_i$ be the slow color and electromagnetic covariant derivative, with fields and momenta rescaled as above. In addition to canonical gauge kinetic terms include
$$
 \begin{split}
 f_{\rm grad}={}&
 \sum_{I,n\in{\cal N}_I}|n\cdot D\phi_I|^2
 +P\left[z R+\tfrac12 V_i V_i+\sqrt{2\chi}\,V_i j_i+R^2\right],\\
 R={}&\sum_{I,i}|D_i\phi_I|^2,\qquad
 j_i=\operatorname{Im}\sum_I\phi_I^\dagger D_i\phi_I,\qquad \chi=2/3 .
 \end{split} \tag{2}
$$

$V_i$ is a real neutral spatial current mean field with local positive inverse susceptibility. The first term is the radial curvature of the pair dispersion at a shell minimum, summed over the waves. Its coefficient fixes the gradient normalization in this model. The remaining terms represent isotropic density-dependent stiffness and relaxation of the shared current. They are allowed by gauge symmetry, parity and the crystal symmetries. The last term stabilizes large gradients, since $j^2\le2zR$ and $c>0$. Add decoupled positive elastic costs for the symmetric strains of $u_I$, e.g. $\sum_I z_I|\operatorname{sym}\nabla u_I|^2$. Opposite waves have opposite shifts under displacements, so the averaged leading current-strain cross term vanishes. The elastic modes have no bilinear mixing with the gauge probe in this model.

This specifies a gauged high-density effective model of the crystal, including a finite-gap interaction shared by all waves. The allowed sector competition is between the two shapes and unpaired matter, consistent with the two-channel truncation. “Favored” here compares their zero-current stationary potentials, prior to testing current stability. That comparison cannot by itself establish that a candidate is a true minimum in an enlarged ansatz.

## Neutral gaps and branch comparison

At zero probe and constant envelopes the current vanishes. Neutrality means stationarity in the chemical potentials. It gives $\ell_a=0$, $\ell=z_2-z_3$, so (1) acquires $+\frac32(z_2-z_3)^2$ as its entire imbalance cost. Therefore $z_2=z_3=z$ and the equal-gap extremum satisfies both independent gap equations. The minimizing nonzero branch, physical gap $\Delta=\delta\sqrt z$, and coexistence with zero gap obey
$$
 z=\frac{-b+\sqrt{b^2-8Pc\alpha}}{2c},\qquad
 \alpha_*=\frac{3b^2}{32Pc}.
$$
Use the nonzero branch for $\alpha\le\alpha_*$. These formulas follow by differentiating (1) and setting its stationary value to zero at coexistence. The radial curvature there and below is positive. Denote the two branches by $X,C$. Their respective $\alpha_*$ are $0.13967533$ and $0.31028769$ to the indicated precision.

On their common interval the derivative of the minimized difference $f_X-f_C$ is $8(z_X-2z_C)>0$. To see the sign, evaluate the $X$ gap polynomial at $2u$, $u=z_C$. It is
$$
 u[(2b_X-b_C/2)+(4c_X-c_C/2)u]<0
$$
because $u$ is at least $z_C(\alpha_{*X})>(2b_X-b_C/2)/(c_C/2-4c_X)$. Thus the larger $X$ root exceeds $2u$. The difference is negative at $-1$ and positive at $\alpha_{*X}$. Its unique zero is $\alpha_s=-0.207720785\ldots$. Up to ties the preferred shape is $X$ below $\alpha_s$, $C$ from $\alpha_s$ to $\alpha_{*C}$, then unpaired. On the respective preferred intervals $z_X$ ranges from $0.487539$ to $0.699955$ and $z_C$ from $0.107284$ to $0.159181$.

## Full static response

Use physical gauge fields below, in unitary gauge, and put
$$
 B_i=-g A_i^a(T^a)^*+\tfrac e3 A_i^\gamma I,\qquad
 \operatorname{tr}T^aT^b=\delta_{ab}/2
$$
with the usual fundamental Gell-Mann basis. Eliminating $V_i$ gives $-\chi j^2$ inside the brackets in (2). This is a Schur complement with the negative sign fixed by minimization. Gap and neutrality adjustments do not affect the gauge Hessian, since their mixed first derivatives with a single spatial field vanish by inversion. Derivatives of real amplitudes have zero real cross term with $i B_i e_I$.

Let $S_I=P^{-1}\sum_{n\in{\cal N}_I}nn^T$. In axes $(1,1,0)/\sqrt2,(1,-1,0)/\sqrt2,(0,0,1)$ the two $S_I$ are diagonal with triples $(2/3,0,1/3)$ and $(0,2/3,1/3)$ for $X$, and both $I_3/3$ for $C$. Write $a_i=(S_2)_{ii}+z$, $b_i=(S_3)_{ii}+z$. The physical quadratic energy for each principal direction, divided by $\nu Pz$, is
$$
 a_i |(B_i)_{12}|^2+b_i |(B_i)_{13}|^2+
 (a_i+b_i)|(B_i)_{23}|^2+
 \begin{pmatrix}d_2&d_3\end{pmatrix}
 M_i\binom{d_2}{d_3},\quad
 M_i=\begin{pmatrix}a_i&0\\0&b_i\end{pmatrix}
 -\chi z\begin{pmatrix}1&1\\1&1\end{pmatrix},
 \tag{3}
$$
where $(d_2,d_3)^T=L(A_i^3,A_i^8,A_i^\gamma)^T$ and
$$
 L=\begin{pmatrix}
 g/2&-g/(2\sqrt3)&e/3\\0&g/\sqrt3&e/3
 \end{pmatrix}.
$$

Thus the six off-diagonal mass-squared entries in pairs are $\nu Pzg^2(a_i,b_i,a_i+b_i)/2$, one number per pair. The mixed block is $2\nu Pz L^T M_i L$. Keeping a photon leaves the same exact rotated null direction $\ker L$ for every axis. Dropping the photon leaves an invertible two-column $L$ for $g\ne0$, so the gluon-only block already has the inertia of $M_i$. Explicitly for $M_i=\left(\begin{smallmatrix}r&t\\t&s\end{smallmatrix}\right)$ its gluon eigenvalues are $\nu Pzg^2[\operatorname{tr}N\pm\sqrt{(\operatorname{tr}N)^2-4\det N}]$ with
$$
 N=\begin{pmatrix}r/4&(-r+2t)/(4\sqrt3)\\(-r+2t)/(4\sqrt3)&(r+4s-4t)/12\end{pmatrix},\qquad
 \det N=(rs-t^2)/12 .
$$

For a general propagation direction $k$ of unit length let $H$ be the direct sum of the three physical Hessians just computed. The fixed-phase transverse form restricts $H$ to $k^\perp$ in space. To relax the eaten phases at nonzero small momentum, put $E=k\otimes I$ acting on the broken gauge directions and take on transverse probes
$$
 H_{\rm rel}=H-HE(E^THE)^{-1}E^TH.
$$
Indeed the column orientations span the eight broken directions and their gradients shift the longitudinal connection. The formula is the stationary elimination of those variables when nonsingular, and a minimum when the longitudinal block is positive. A common null photon can be omitted. In the positive semidefinite case the generalized inverse gives the continuous quadratic minimization at a singular block. In an unstable regime the uneliminated form (3) remains the Hessian, and a negative longitudinal direction would itself preclude a minimum. No angular averaging is used. For $k$ along the common $z$ axis the longitudinal and transverse blocks are decoupled and the longitudinal block on broken generators is positive throughout the example. Ordinary magnetic kinetic terms contribute only $O(|\mathbf k|^2)$.

The finite-gap sign follows from the exact criterion
$$
 M_i\succeq0\quad\Longleftrightarrow\quad
 \chi\le \frac{a_i b_i}{z(a_i+b_i)} .
$$
It is obtained by conjugating the rank-one update by the inverse square root of the positive diagonal part.

* For either cube of $C$ and for the common $z$ axis of $X$ it reads $z\le1$ at $\chi=2/3$. It holds strictly throughout both favored intervals.
* For the two other axes of $X$, $(a_i,b_i)=(z+2/3,z)$ or its reversal. The determinant is $z(2/9-z/3)$, so exactly one mixed eigenvalue per such direction is negative for $z>2/3$, zero at threshold and otherwise positive. Taking $k$ along the common axis exhibits both negative modes as physical transverse polarizations. Since $z_X$ decreases with $\alpha$, the threshold is $\alpha=-(2b_X/3+4c_X/9)/8=-0.84769444\ldots$.

When all blocks are positive on the broken directions, restriction or longitudinal minimization cannot introduce a negative eigenvalue. Thus the test covers every propagation direction on the stable branches. At threshold the additional zero is marginal in the static limit.

## Why the finite-gap qualification matters

The leading wave sum alone is blind to the missing principal direction in each rectangle. In this model the density-dependent term first lifts the degeneracy, but the common relaxing current eventually overturns the sign of a mixed mode. Even at the identical self-consistent gaps, taking $\chi=0$ gives no negative eigenvalue. A microscopic computation of these gradient coefficients is therefore important before applying the result to a different model. The [review](https://arxiv.org/pdf/1302.4264) discusses candidate crystals and their elasticity. The [earlier screening calculation](https://arxiv.org/pdf/hep-ph/0602180) and the radial table do not fix the additional current coefficient used here.

The [reproduction script](verify.py) constructs both direction sets, verifies their spatial eigenbases and the color pullback determinant, brackets the unique switch and tests 202 preferred stress values. The inequalities give the result between samples.
