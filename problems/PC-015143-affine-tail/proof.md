# PC-15143 · Affine correlations do not imply either limiting law

**Answer at the stated level of generality.** There are mechanically stable, statistically disordered two-dimensional harmonic particle networks with the fourfold $r^{-2}$ affine shear-modulus tail for which the transverse wave retains unit limiting envelope even on every time scale $t=\tau q^{-3}$ at fixed $\tau$. In the convention of the question this forces $\Gamma_T/q^3\to0$ whenever an acoustic envelope rate is assigned on the decay scale. An order-one loss on the shorter logarithmically enhanced scale is impossible as well. Thus there is a third possibility. Neither proposed law follows from the specified affine correlations.

The construction uses a quenched random geometry, ordinary positive particle masses and local many-particle forces. It is deliberately tuned. A requirement of a particular pair potential, preparation ensemble or nonzero generic scattering would be additional physical input. We make no inference here about the ultimate crossover in the particular simulated liquids of Gelin and collaborators.

## 1. A mechanical realization

Start with a disordered, shape-regular planar mesh of bounded scale. For example take a saturated hard-core random point set of separation 1 and covering radius at most 1, triangulate by Delaunay and cut each triangle into three quadrilaterals by the centroid and side midpoints. This can be done on arbitrarily large periodic samples. The circumradius bound and minimum separation bound all triangle angles away from zero. Each quadrilateral is an affine image of one of three fixed reference shapes. There is no underlying periodic stencil. Map a square onto each quadrilateral by bilinear interpolation. Place nodes at the tensor Legendre–Gauss–Lobatto points of degree $p=6$, identifying shared nodes. Assign each node $i$ mass $M_i$ equal to the assembled product quadrature weight times the positive mapping Jacobian (sum over incident cells). Masses, valences and element inverse Jacobians are bounded uniformly, with masses bounded away from zero.

Replace each node $X_i$ by four particles of mass $M_i/4$ at $X_i+a_{ij}$, with $a_{ij}$ a randomly oriented cross of radius $b>0$ (four successive quarter turns). Choose $b$ small compared to the minimal node spacing. Write $R$ for a quarter turn. For particle displacements $v_{ij}$ use the orthogonal decomposition

$$
v_{ij}=u_i+\theta_i R a_{ij}+e_{ij},\qquad
\sum_j e_{ij}=0,\quad \sum_j e_{ij}\cdot R a_{ij}=0 .
$$

The translation and angular masses are $M_i$ and $M_i b^2$. For a symmetric matrix $S$ the shape vector $(S a_{ij})_j$ belongs to the residual space and has mean squared length $b^2\|S\|_F^2/2$. This follows from $\sum_j a_{ij}a_{ij}^T=2b^2{\bf 1}$. Project $e$ orthogonally onto these three shape coordinates $S_i$ and their complement $e^\perp$. The change of variables uses particle displacements alone.

Interpolate $u,\theta$ with continuous tensor degree-six nodal polynomials in reference coordinates. Define the following **finite sum** of squares using the same element quadrature $Q_h$, including separate one-sided derivatives at shared nodes. With $\epsilon=(\nabla u+\nabla u^T)/2$ and $w=(\partial_x u_y-\partial_y u_x)/2$ use

$$
U_a= Q_h\left[\tfrac\lambda2(\mathrm{div}\,u)^2+\mu\|\epsilon\|_F^2+
\tfrac\kappa2(\theta-w)^2\right],\qquad \lambda,\mu,\kappa>0 .
$$

Add the on-group energy

$$
U_s=\frac12\sum_i M_i\left[
(\mathrm{tr}\, S_i)^2+d_i^T K_i d_i+\tfrac14\sum_j|e^\perp_{ij}|^2\right],
\qquad d=(S_{xx}-S_{yy},2S_{xy}).
$$

Here $K_i$ are uniformly positive bounded random two-by-two matrices specified below. All interactions have bounded range and involve a bounded number of particles. The mesh defines the actual forces of the model, with fixed microscopic length, without a continuum or refinement limit.

For stability, if the energy vanishes then shapes vanish and the symmetric gradient vanishes at all quadrature nodes. Multiplying each physical derivative by the bilinear-map Jacobian determinant gives a tensor polynomial of degree at most $p$ in each coordinate. For example the reference $\xi$ derivative has degree at most $(p-1,p)$ and its cofactor is linear in $\xi$. Thus zero sampled strain means zero strain throughout the cell. The resulting rigid motions agree on shared edges, and $\theta=w$ at every node. Only a global rigid motion remains, with just translations on a fixed torus. Each linear form squared in this construction kills infinitesimal rigid motions. If nonlinear frame indifference is desired, represent that form on its finite cluster as a linear combination of first variations of squared pair distances. The complete graph on a spanning planar cluster has only rigid infinitesimal motions (fix a noncollinear triangle, then its distances fix each other point). Squaring the same combination of changes of squared distances realizes the harmonic form at a stress-free minimum. A smooth cutoff equal to one near the reference distances preserves this Hessian.

## 2. Affine measurement

An imposed affine gradient $H$ gives $u_i=HX_i$, $\theta_i=(H_{yx}-H_{xy})/2$, $S_i=\mathrm{sym}\,H$, $e^\perp=0$. Bilinear geometry is interpolated exactly. Under engineering shear $H_{xy}=\gamma$ the local affine shear modulus per quadrature volume is therefore $\mu+(K_i)_{22}$. The second term is measured before internal relaxation. It disappears entirely from $U_a$ and from the translation and angular equations, for every realization.

Here is one isotropic choice giving the requisite angular tail. Independently of the mesh take a centered real stationary Gaussian triple $(X,Y_1,Y_2)$ in the plane with spectral density at polar wavevector $(k,\phi)$

$$
e^{-k^2}\begin{pmatrix}
1&\eta\cos4\phi&\eta\sin4\phi\\
\eta\cos4\phi&1&0\\
\eta\sin4\phi&0&1
\end{pmatrix},\qquad 0<|\eta|<1 .
$$

Its eigenvalues apart from the Gaussian factor are $1,1\pm|\eta|$. Sample it at the group centers. Let $x=\tanh X$, $y=Y/\sqrt{1+|Y|^2}$, and set

$$
K=3{\bf 1}+\delta\left[x{\bf 1}+
\begin{pmatrix}y_1&y_2\\y_2&-y_1\end{pmatrix}\right],\qquad 0<\delta<1 .
$$

The traceless part transforms at four times the physical rotation angle because $d$ rotates at twice that angle. The pure shear coefficient has fluctuating part $\delta(x-y_1)$. The cross covariance of $X(0),Y_1(\mathbf r)$ is

$$
\frac{\eta\cos4\vartheta}{2\pi}\int_0^\infty k e^{-k^2}J_4(kr)dk
=\frac{\eta\cos4\vartheta}{2\pi}\left(\frac4{r^2}+O(r^{-4})\right).
$$

Indeed expansion of $J_4$ and Gaussian integration give $r^4\,{}_1F_1(3;5;-r^2/4)/384$. The Euler integral of the hypergeometric factor is $12\int_0^1 e^{-r^2t/4}t^2(1-t)dt$, giving the displayed leading term. Same-type bare correlations decay as a Gaussian. The bounded maps preserve the nonzero leading cross term. Differentiating the two-point Gaussian average at zero cross covariance yields the product of the expected derivatives, positive for $\tanh$ and for the diagonal of the radial map, with off-diagonal derivatives averaging to zero. The remaining error is quadratic in the cross covariances by bounded second derivatives. Thus the Born shear covariance has a nonzero $\cos(4\vartheta)/r^2$ term of selectable sign, including after fixed-size spatial averaging. This is the fourfold tail used in [the correlated-elasticity formulation](https://arxiv.org/pdf/1906.00372). Varying $\eta$ switches that tail on or off with identical acoustic equations.

## 3. Why this amorphous network has no order-one loss at Rayleigh times

A uniform bound on the **discrete** residual suffices. Let $D$ be the mass-normalized Hessian, using the mass norm in displacement coordinates. As an auxiliary calculation evaluate the constant-coefficient continuum Euler equations of the density in $U_a$ with inertial density $(1,b^2)$. For wavevector $q n$, transverse polarization $Rn$, in the translation and $b\theta$ coordinates the symbol is

$$
\begin{pmatrix}
(\mu+\kappa/4)q^2&i\kappa q/(2b)\\
-i\kappa q/(2b)&\kappa/b^2
\end{pmatrix}.
$$

The lower eigenvalue is $\omega(q)^2=\mu q^2+O(q^4)$ and $\theta=O(q)$ at unit translation. Sample this eigenvector times $\exp(i q n\cdot X_i)$ at the nodes, with zero shape displacement, and normalize to obtain $z_q$.

**Residual lemma.** $\|(D-\omega^2)z_q\|\le C q^5$, with $C$ independent of volume and direction.

To see this, take each scalar translation or angular nodal test function on its bounded star. For the exact auxiliary plane wave the continuum weak equation on this star has zero residual by integration by parts. Compare the discrete weak equation. Replace the wave on that star by its Taylor polynomial of total spatial degree four about the test node. The error in values and first derivatives is $O(q^5)$, also after nodal interpolation by bounded geometry and fixed degree. The polynomial itself is reproduced because the map is bilinear. Its physical derivatives have degree at most three. Products of these trial fields with undifferentiated tests and the Jacobian have reference degree at most $4+p+1=11$ in either variable. A differentiated test times the Jacobian has degree at most $p$ by the cofactor argument. Thus all terms including angular and mass terms are integrated exactly by the product rule of precision $2p-1=11$. This proves the per-node error bound before normalization. Squaring, summing and normalizing cancels the number of nodes. Shape equations vanish identically. This proves the lemma.

The normalized physical transverse plane wave $v_q$ on the **particles**, with phases at $X_i+a_{ij}$, differs from $z_q$ by $O(q)$ in mass norm since $b$ is fixed and the angular amplitude is $O(q)$. For periodic compatible wavevectors the spectral theorem then gives

$$
\begin{aligned}
\|(\sqrt D-\omega)z_q\|&\le Cq^5/\omega\le C' q^4,\\
\left|\langle v_q,e^{-it\sqrt D}v_q\rangle-e^{-it\omega}\right|
&\le C'' q+C'|t|q^4 .
\end{aligned}
$$

The real part is the usual velocity signal for an initial velocity wave. The absolute complex amplitude removes carrier oscillations. Equivalently the $z_q$ spectral mass outside a window of half-width $a q^3$ is at most $C q^2/a^2$ for every fixed $a>0$. The $O(q)$ change of test vector leaves convergence of that mass to zero intact.

All bounds survive the thermodynamic limit first, using compatible increasing tori or wave packets with negligible boundary fraction at fixed $q,t$. On $0\le t\le T q^{-3}$ the envelope tends uniformly to one for every fixed $T$. Any first fixed fractional loss consequently occurs at $q^3t\to\infty$ if it occurs at all. In particular an exponential envelope with $\Gamma_T/q^3\to A>0$ would instead give $e^{-A\tau/2}$ at $t=\tau q^{-3}$. A logarithmic enhancement would already give a fixed loss at order $q^{-3}/\log(q_0/q)$. Both contradict the bound. There is no need to assume the signal remains exponential at arbitrarily late times.

## 4. Scope and checks

A complementary reason for the failure of inference is that the angular and shape variables are genuine particle motions. At uniform affine strain they contribute differently from a wave whose internal shapes can relax. The same $K_i$ construction can be applied to any stable center network with a local rotation estimator exact on rigid motions and a positive angular locking energy. Holding the center and angular network fixed, changing only $K$ affects a physical long-wave velocity projection by at most $O(q^2)$ uniformly in time, since its shape weight is $O(q^2)$ and the blocks are orthogonal. This independence is exact even if the center network itself scatters. The polynomial construction above is what additionally controls the limiting rate.

The distinction is consistent with the emphasis on nonaffine motion in [Szamel and Flenner](https://arxiv.org/abs/2107.14254) and the comparison with local heterogeneous elasticity in [Phys. Rev. Lett. 123, 055501](https://doi.org/10.1103/PhysRevLett.123.055501). Those results are not used as estimates of the linewidth here.

[The numerical check](verify.py) assembles the forces on a nonperiodic patch of 1,734 elements with 19,230 tested interior nodes. The RMS residual drops from $3.08\,10^{-5}$ at $q=1.6$ to $1.48\,10^{-11}$ at $q=0.2$. It also tests affine decomposition and the radial integral. These diagnostics illustrate the construction. The limiting statement follows from the uniform residual lemma.
