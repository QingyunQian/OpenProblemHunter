# PC-14887 · A common density-one restriction theorem for Hilbert Maaß cusp forms

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A common density-one sequence for Hilbert Maaß restriction dissipation](https://openrsi.foundation/openrsi-physics/commons/p/PC-014887/)

**Full solution**

Yes. There exists a single set of conductor density one on which even the uncentered diagonal periods tend to zero for every bounded continuous test. The proof combines a cuspidal spectral filter with a two-time restriction argument and control of the absolute mass in the cusp.

No Hecke assumption. The conclusion is simultaneous weak convergence of the signed or complex restrictions. No convergence in total variation is claimed. The symbolic checks concern auxiliary identities only. The analytical argument requires expert review.

## 1. The result and the two quantifiers

Yes. In fact, writing $r_j(z)=\phi_j(z,z)$, there is a set of indices of conductor density one on which
$$
                     \int_Y H r_j\,dA\ \longrightarrow\ 0
                   \quad\text{for every } H\in C_b(Y).
$$
Taking $H=1$ also gives the centered assertion. There is no Hecke or reality requirement on the basis.

An estimate for each fixed test by itself need not give the assertion. The additional steps here are *boundedness in density with a fixed bound* for compact restrictions and tightness of their absolute values. For the first step I use the two commuting propagators to turn each of two separated angular pieces of restriction into a graph operator. The graph bound becomes independent of the angular cutoff after averaging the principal symbol on the joint energy surface. No cancellation between the two pieces is required.

Use $S=\sqrt T$ and write $\mathcal I_S=\{j:C_j\le S^2\}$, $n_S=|\mathcal I_S|$. All means below are over **indices**, including multiplicities. The positive Laplacians are $P_i$, $i=1,2$. Take $t_i\ge0$ for principal parameters and $t_i\in i[0,1/2]$ otherwise. Write $X$ and $Y$ as in the question, with product hyperbolic volume and hyperbolic area respectively. The effective group is taken modulo its central kernel. All unspecified constants can depend on this fixed quotient.

## 2. Local spectral estimates and the denominator

I give details because a usual full-dimensional Weyl estimate in a ball is too large for these conductors. Only a **lower** count $n_S\gg S^3$ is needed. The corresponding local upper estimates do not require a global remainder for the counting function.

### 2.1. Positive majorants

Use the elementary spherical transform on the upper half-plane. An even Schwartz multiplier of compact Fourier support has bounded propagation distance, by the wave equation for $P-1/4$. The radial kernel for a multiplier $b(t)$ is
$$
 \frac{1}{4\pi}\int_{\mathbb R} b(t)\varphi_t(d)\,t\tanh(\pi t)\,dt ,
 \qquad
 \varphi_t(d)=\int_0^{2\pi}(\cosh d-\sinh d\cos u)^{-1/2-it}\frac{du}{2\pi}.
$$
The sign of $t$ in this formula is immaterial. In particular on bounded distance intervals
$|\varphi_t(d)|\le C(1+|t|d)^{-1/2}$ by one-dimensional stationary phase at $0,\pi$ after dividing the phase by $d$, with the limiting phase used at zero. We use products of these formulas and periodize by the lattice. Equivalently use the two Busemann plane waves integrated over the ideal boundary with visual measure. In a local frame their phase differentials at a point run through the unit circle with uniform angular measure and the product of the two conjugate amplitudes gives that measure. These are the standard spherical inversion and plane-wave formulas. They follow also by moving the point to the center of the disk and averaging the Poisson kernel to the power $1/2+it$.

For a unit cell of parameters, let $m,n\ge1$ be the one-plus-integer parts of the real parameters, putting imaginary ones in cell 1. Choose real even Schwartz $b$ of compact Fourier support nonnegative on the real axis, bounded below on $[-2,2]$ and positive on $i[-1/2,1/2]$. For example square the Fourier transform of an even nonnegative bump of sufficiently small support. Take the square of $b(t-(m-1))+b(t+(m-1))$ in each variable, with a constant multiplier. They majorize the cells and are nonnegative also at exceptional parameters since the two summands there are conjugates. Their square roots before taking absolute values are themselves real on the spectral axes. By applying the corresponding smooth kernels to point masses and using Bessel's inequality, the cuspidal cell sum is dominated as a positive kernel by the periodized product. This argument includes any subset of a basis. It applies to any tested kernel, including tests by derivatives, restrictions or compactly supported pseudodifferential operators.

On any compact set the majorant has diagonal $O(mn)$ by finite propagation and proper discontinuity. Each summand between two points is bounded by
$$
      C mn(1+m d_1)^{-1/2}(1+n d_2)^{-1/2},                        \tag{1}
$$
where the $d_i$ are the factor distances to the indicated translate. The Schwartz tails give the same bound for the frequency integrals. All these statements also hold for translates centered at arbitrary large real frequencies.

### 2.2. A cuspidal lower bound by a unit filter

For clarity we bypass estimates of the continuous spectral contribution. The narrow class condition gives one cusp, at infinity. In its horizontal constant term use $s_i=\log y_i$. A nontrivial unit gives a period $(D,-D)$, $D>0$, for example $D=2\log|\sigma_1(\varepsilon)|$ for a unit expanding at the first place. Horizontal averaging is over the lattice of translations from $\mathcal O_E$. Multiplication by $\exp(-(s_1+s_2)/2)$ preserves the period and conjugates the two constant-term operators $P_i-1/4$ to $-\partial_{s_i}^2$. Indeed $P_i$ there is $-\partial_{s_i}^2+\partial_{s_i}$. Taking constant terms commutes with each cosine propagator by the wave equation, horizontal periodicity and local uniqueness. The average is defined at every positive height on the parabolic cover.

For an integer $k$ large, take the two *unsquared* bumps above centered at $k$ and multiply their product by
$$
 W(t_1,t_2)=\sin^2(D(t_1-t_2)/2)\sin^2(D(t_1+t_2)/2).
$$
Call the resulting real, separately even multiplier $b_k$. The filter is a finite cosine polynomial (a constant times $(\cos Dt_1-\cos Dt_2)^2$). On the conjugated constant term the two cosine translations by $D$ are identical by the period. Thus the operator has zero constant term on compactly supported inputs. Its range is cuspidal by closure. This is an explicit rank-two version of eliminating noncuspidal data by convolution. The standard discrete cuspidal decomposition, or simply the given complete joint cusp basis on this range, now yields the *equality* of the diagonal kernel of $b_k^2$ with $\sum_j b_k(t_{1,j},t_{2,j})^2|\phi_j|^2$. One may apply Parseval directly to the smooth compactly supported row of the kernel of $b_k$.

Integrate on a compact ball of positive volume with trivial stabilizers. The identity term is $\gg k^2$ since the integral of $W^2$ on the translated unit square is bounded below uniformly. The difference factor is fixed in translated coordinates and the sum factor ranges over a compact family of phases with strictly positive integral for every phase. Nonidentity terms give $o(k^2)$ by (1), with the constant propagation enlarged for the fixed trigonometric polynomial. At least one displacement stays nonzero almost everywhere for each such translate.

Tails outside $|t_i-k|\le B$ in both variables cost at most $o_{B\to\infty}(1) k^2$ uniformly for $k$ large, by summing the Schwartz weights against the compact cell bound. Here and below outside a box means at least one coordinate is outside. The imaginary strip is harmless since $W$ is bounded there and the bumps decay on horizontal strips. Thus for one fixed $B$ the unweighted number of forms in that box is $\gg k^2$, using unit global norm and boundedness of the multiplier. Take disjoint boxes centered at $k$ in $[cS,2cS]$, with $c>0$ sufficiently small depending on $B$ to lie below the conductor cutoff. This proves
$$
                            n_S\gg S^3.                                \tag{2}
$$

### 2.3. Which cells actually matter

Put $M=\max(m,n)$, $l=\min(m,n)$. The cells meeting the conductor set obey
$$
               M(1+M-l)\le C S.
$$
Indeed signs of the two real parameters can be chosen positive, and imaginary parameters are bounded. Consequently $\sum mn=O(S^3)$ by summing at most $C S/M$ terms of size at most $M^2$ for each $M\le CS$. The sum over $l<\epsilon S$ is $O(\epsilon^2 S^3+S^2)$, since then $M\le 2\epsilon S+O(\sqrt S)$. In the complementary band $m,n\ge\epsilon S$ the cell difference is bounded by a constant depending only on $\epsilon$. We use these estimates with the local bound, without claiming a global count for the discarded indices.

## 3. Two local consequences of the majorants

First, for every fixed bounded compactly supported $g$ on $Y$,
$$
        n_S^{-1}\sum_{\mathcal I_S}\left|\int_Y g r_j\,dA\right|^2=o(1).
                                                                       \tag{3}
$$
Indeed apply the positive-kernel majorants to the diagonal distribution with weight $g$. Discarding cells with $l<\epsilon S$ costs $O_g(\epsilon^2)+o(1)$. In every other cell (1) divided by $mn$ tends to zero for almost every pair in the two compact patches of integration. For any fixed translate, coincidence of the points in both factors has measure zero. There are only finitely many relevant translates. The estimate is uniform in these high cells by dominated convergence, so (2) and the cell sum give (3) on letting $\epsilon$ decrease.

Second, we record the local version with angular cutoffs. In a fixed chart let $h=S^{-1}$ and $A_h$ be a properly supported semiclassical order-zero operator of compact phase support with smooth principal symbol $a$. On the high band $m,n\ge\epsilon S$ the pointwise majorant for the sum of $|A_h\phi_j(x)|^2$ in a cell is bounded, at a regular point of the chart, by
$$
 C mn \int_{\mathbb S^1\times\mathbb S^1}
 |a(x,hm\theta_1,hn\theta_2)|^2\,d\theta_1d\theta_2+o(mn).             \tag{4}
$$
Use normalized angles in orthonormal frames. The error is uniform on regular compact patches. Here $C$ is independent of derivatives of $a$, with errors taken for fixed cutoffs. To justify (4), insert the local operator on both sides of the kernel. For the identity term apply it to each plane wave. The local oscillatory integral gives the principal symbol at the differential of the phase times the wave, with error $O_a(h)$ on the fixed compact frequency range after rescaling. Replacing $ht_i$ by the signed cell center costs $O_a(h)$ after integrating because the bumps have bounded first absolute moments about their centers. Tails outside a larger compact rescaled range decay to every power by the Schwartz bounds and the local polynomial derivative bounds on the waves. Nonidentity terms are $o(mn)$ by stationary phase on at least one angle where points are distinct, now with smooth amplitude. This also follows by applying the operators in local lifts before integration over the ideal boundary. A uniform $O_a(mn)$ suffices for dominated convergence across chart boundaries.

We may work on a torsion-free finite cover of $X$ for propagation and microlocal measures. Lift the eigenfunctions, dividing by the square root of the degree for global normalization. For an upper bound use the full positive kernel on that cover since the lifted family is orthonormal there. Alternatively work on regular patches and use orbifold charts for the interior measures. In what follows a normalized lift changes comparison constants by a fixed degree only. Smooth compact patches of the diagonal can be lifted locally. The regular part of the diagonal has full area, since any noncentral stabilizer has a null fixed set there.

## 4. Restriction averaged over independent propagation times

We prove that there is a single $B<\infty$ such that for **each** compact set $K$ in the regular part of $Y$ mapping to regular points,
$$
  \frac1{n_S}\#\{j\in\mathcal I_S:\|r_j\|_{L^2(K)}>B\}\longrightarrow0 .      \tag{5}
$$
The bound will not depend on $K$. This is stronger than bounding the mean square by a constant.

### 4.1. Limits of large subfamilies

Fix $\epsilon>0$ small. Take *any* subfamilies of the high band with cardinality at least $\delta n_S$ along a sequence, $\delta>0$ fixed. Average their normalized microlocal distributions using $h=1/S$. Subsequential local weak limits $\mu$ are positive measures of total mass at most one by the usual semiclassical compactness argument (test compact symbols, use positivity up to $o(1)$ and exhaust phase space). Write $r_i=|\xi_i|$ here for the two cotangent radii. Joint ellipticity localizes to the compact radial band with $r_i\ge\epsilon/2$, $r_i\le C$ and $r_1=r_2$ in the limit. In fact $|m-n|=O_\epsilon(1)$ there. Commuting a compact test with $h^2 P_i/2$ proves invariance under each individual geodesic Hamiltonian flow. Both commute and are complete.

These measures are absolutely continuous with respect to the product of spatial volume, angular measure and $dr$ on $r_1=r_2=r$. To see this apply (4) to a compact test square and integrate over the spatial chart. Each of the $O_\epsilon(1)$ cells per $m$ costs at most $C S^2$ times its angular integral. Division by at least $\delta n_S$ and the Riemann sum in $hm$ give the claimed domination, with a constant allowed to depend on $\epsilon,\delta$. Only bounded support charts are necessary. A countable exhaustion gives absolute continuity on the whole cover.

On each positive-radius fiber the geodesic action is ergodic for Haar measure, by Moore ergodicity on the irreducible Hilbert modular quotient of $\mathrm{PSL}_2(\mathbb R)^2$, also after finite index. The unit cotangent pair is precisely the corresponding frame quotient. Thus disintegration and invariance give
$$
               \mu=\int \mathcal L_r\,d\sigma(r),\qquad \|\sigma\|\le1,    \tag{6}
$$
where $\mathcal L_r$ is **normalized** volume times uniform angles at these radii. For instance disintegrate first for rational times of both flows and then use continuity on test functions. Escape of mass is permitted. The dependence on $\delta$ has disappeared.

### 4.2. The two graphs

Take smooth restriction weights $w$ in regular diagonal coordinate patches, and a smooth frequency cutoff equal to one on the high band and supported away from zero in each radius. Split directions with a smooth partition into positive determinant, negative determinant, and $|\sin(\theta_1-\theta_2)|\le 2\eta$. Use good pieces supported where that absolute sine is at least $\eta$. The determinant uses the identifications from the diagonal embedding. Write $A_+,A_-,A_0$ for these three localized operators applied just before restriction $R$. They can sum to the identity microlocally near the required energies and base points, with smoothing errors there on the eigenfunctions. In detail choose a spatial cutoff equal to one on the patch, quantize a partition summing exactly to a common full frequency cutoff and use the elliptic parametrix outside it for the joint eigenvalue equations. The errors are $O(h^\infty)$ in every fixed local Sobolev norm, hence also after restriction.

For one good piece with symbol $a$ introduce
$$
 Bu(s,z)=b(s)w(z)\,R A\,
       e^{-ih(s_1P_1+s_2P_2)/2}u(z),\qquad
      \int_{\mathbb R^2}|b(s)|^2\,ds=1 .
$$
Here $b$ is smooth with sufficiently small compact time support, and the restriction acts after propagation. On joint eigenfunctions $\|B\phi\|=\|wRA\phi\|$. For short times use the local Schrödinger parametrix in a slightly larger patch with energy localization. Equivalently construct the parametrix backwards from the compactly microsupported output operator $A$ by the two commuting Hamilton flows. All relevant trajectories stay in a compact chart for small times. A cutoff outside these trajectories costs $O(h^\infty)$ in operator norm with arbitrary fixed local derivatives by the transport equations and Duhamel's formula. Thus the restriction step does not require a global parametrix at the cusp.

The canonical relation, parametrized by $s,z,\xi_1,\xi_2$ at the propagated point, has output covector
$$
    \left(-|\xi_1|^2/2,-|\xi_2|^2/2,\xi_1+\xi_2\right)
$$
at $(s,z)$, and input covector obtained by flowing the pair at $(z,z)$ backwards by the two times. The Jacobian in the two momenta of the displayed map has absolute value $J=|\det(\xi_1,\xi_2)|$. For given radii and sum the two possible ordered pairs are distinguished by the determinant sign. On one good piece projection to the output cotangent space is therefore injective and nonsingular. This is why we split the signs before squaring.

It follows by graph composition that $B^*B$ is a compactly microsupported order-zero pseudodifferential operator modulo an $o(1)$ norm error. Its principal symbol $p_B$ has the following useful integral identity at **every** pair of positive radii in the cutoff:
$$
 \int p_B\,d\mathcal L_{r_1,r_2}
 =\frac{1}{\operatorname{vol}(X_{\rm cover})}
   \int |b(s)|^2 |w(z)|^2
        |a((z,z),r_1\theta_1,r_2\theta_2)|^2
           \,ds\,dA(z)\,d\theta_1d\theta_2 .                         \tag{7}
$$
Here the left side uses the normalized product-angular Liouville fiber, allowing unequal radii.

For precision about the measure in this computation, the two propagators have unit principal half-density in Liouville coordinates. Restriction evaluates their base variables at $(z,z)$ with the output density $ds\,dA(z)$. At time zero the phase in local orthonormal coordinates has input derivative $-(\xi_1,\xi_2)$ and output derivative as displayed. In the graph norm square the mixed determinant therefore divides the squared amplitude by $J$. At nonzero times propagation transports the same half-density canonically. Explicitly, if $S(s,x,\zeta)$ is the propagator generating phase in input frequency $\zeta$, its amplitude squared has the transport Jacobian $|\det\partial_x\partial_\zeta S|$. The mixed Hessian after putting $x=(z,z)$ has determinant of absolute value $J|\det\partial_x\partial_\zeta S|$ by Hamilton–Jacobi. The factors cancel by stationary phase in the adjoint composition. The backward flow map from $(s,z,\xi_1,\xi_2)$ to input phase space in turn has density Jacobian $J$ relative to $ds\,dA(z)\,d^2\xi_1 d^2\xi_2$. Indeed at time zero the two velocity columns supplement the two diagonal tangent columns, and at other times Liouville volume is preserved. Thus the factor $1/J$ integrates out. If needed sum over input sheets by a partition, since the projection to the output is one-to-one. The radii are conserved, so disintegrating the identity in polar coordinates gives (7), pointwise by continuity. The same calculation is valid in hyperbolic frames with Riemannian densities. The two occurrences of $J$ are essential near parallel directions.

### 4.3. Proof of (5)

Use a finite family of such weights with sum of squares at least one on $K$ and at most one everywhere, supported on regular compact patches. Take a sufficiently small normalized time window separately on each patch. By (6)–(7), for each fixed angular separation the limiting mean of the sum of squared weighted norms for the two good pieces over *any* positive-density high subfamily is bounded by an absolute constant $B_0$ times $\operatorname{area}(Y)$. One can take $B_0=2/\operatorname{vol}(X)$ using the degree correction for lifts. Only the compact exhaustion is varying, not this bound. In particular the set on which that sum exceeds $B_0\operatorname{area}(Y)+1$ has density zero. Otherwise take that very subfamily and extract a limit, contradicting the bound.

For the bad angular piece (4) on the diagonal gives mean squared norm at most $O_{K,\epsilon}(\eta)+o(1)$ after summing the cells and using (2). The low band has mean squared restriction norm at most $O_K(\epsilon^2)+o(1)$ from §2.3. Apply the triangle inequality for the list of weighted restrictions. A fixed $B>\sqrt{2(B_0\operatorname{area}(Y)+1)}+2$ suffices by first letting $S$ tend to infinity, then $\eta$ to zero and finally $\epsilon$ to zero. This proves (5).

## 5. Absolute mass near infinity

There is a further issue because the tests need not vanish near infinity. For some fixed $Y_0$ and $L>Y_0$ I claim
$$
 \limsup_{S\to\infty}\frac1{n_S}\sum_{\mathcal I_S}
        \int_{y>L}|r_j|\,dA \ \ll\ L^{-1}.                              \tag{8}
$$

At $(z,z)$ with $z=x+iy$ in the standard cusp, the only translates in (1) for sufficiently large $y$ are upper triangular. Indeed comparability of the two translated heights with $y$ implies that both embeddings of the lower left entry have size $O(1/y)$, which for a nonzero integer of $E$ contradicts the norm bound. The diagonal entries are units in a bounded region of both embeddings and thus have finitely many possibilities. For each, the horizontal displacements $a_1,a_2$ lie in a shifted fixed full lattice. They have size $O(y)$ and the distances are at least $c|a_i|/y$. Every translated unit square contains a uniformly bounded number of lattice points. Summing the two decreasing weights by unit intervals and comparing with integrals gives
$$
 \sum_{|a_i|\ll y}\prod_{i=1,2}(1+m_i|a_i|/y)^{-1/2}
       \ll (1+y/\sqrt m)(1+y/\sqrt n),\qquad (m_1,m_2)=(m,n).
$$
The bound is uniform in the shifts. After multiplying by $mn$, sum using §2.3. For fixed $M$ one uses at most $O(S/M)$ cells, each costing
$O(M^2+y M^{3/2}+y^2 M)$. Thus the pointwise sum of squares is
$O(S^3+y S^{5/2}+y^2 S^2)$. By (2) and Cauchy–Schwarz the mean absolute value is $O(1+y/\sqrt S)$. Its integral for $L<y\le S^4$ is $O(1/L+\log(S)/\sqrt S)$.

For the remaining tail we give the needed individual bound. Use the horizontal torus of translations and log-height variables $s_i=\log(y_i/y)$ on a fixed small rectangle about zero. This region with its slightly enlarged rectangle has uniformly bounded overlap on the quotient. The same lower left entry argument applies to any pair of points of the region, and only boundedly many unit powers identify their heights. For $|\alpha|=m$ and $|\beta|\le2$ we have
$$
 \|\partial_x^\alpha\partial_s^\beta\phi_j\|_{L^2(dx_1dx_2\,ds_1ds_2)}
       \ll_m y^{1-m}(1+S)^{m+|\beta|} .                                \tag{9}
$$
Here the $x$ derivatives are in the two embedded horizontal coordinates. Each costs a factor $1/y_i$ times an orthonormal derivative, and converting the volume costs a factor $O(y)$ in the norm. To see the uniform invariant derivative estimates, the eigenvalue for $P_1+P_2$ is $O((1+S)^2)$. Interior elliptic estimates on concentric balls of fixed radii on the universal cover bound the squared norm of derivatives of order $k$ in the smaller ball by $O_k((1+S)^{2k})$ times the squared norm on the larger one. This follows by the energy estimate for first derivatives followed by interior elliptic regularity and induction. Integrate in the centers over a fundamental domain and unfold. On each side the norm on the quotient is multiplied by the corresponding fixed ball volume, including all multiplicities in the lifted balls. This proves the global bounds even when the injectivity radius shrinks. The invariant frame and its connection coefficients are uniformly controlled, giving (9).

For each height the zero horizontal Fourier mode vanishes by cuspidality. Apply the two-dimensional $H^2$ point evaluation bound in $s$ to each nonzero Fourier coefficient, then Cauchy–Schwarz with weights $|\xi|^m$ in the dual lattice. Since $\sum_{\xi\ne0}|\xi|^{-2m}<\infty$ for $m>1$, Parseval and (9) give
$$
           |r_j(x+iy)|\ll_m y^{1-m}(1+S)^{m+2}.
$$
Taking $m=4$ gives an $o(1)$ integral beyond $S^4$, uniformly in the indices under consideration. This completes (8).

## 6. One set for all tests

Take increasing regular compact sets $K_i$ exhausting $Y$ up to the exceptional null set, cutting off the cusp and small neighborhoods of the exceptional points. In the compact part there are only finitely many stabilizer elements to consider on finitely many lifts, by proper discontinuity, and high in the cusp there are no nontrivial stabilizers by the preceding triangular description. On a fixed compact patch the mean of $|r_j|^2$ is uniformly bounded by (1)–(2) and §2.3, also at orbifold points. Hence the sets can be chosen so that
$$
 e_i=\limsup_{S\to\infty}\frac1{n_S}\sum_{\mathcal I_S}
                 \int_{Y\setminus K_i}|r_j|\,dA \longrightarrow 0,
$$
by (8) and the compact bound.

For each fixed $i$ and $d>0$, outside a set of conductor density zero,
$$
 \int_{Y\setminus K_i}|r_j|\,dA\le B\sqrt{\operatorname{area}(Y\setminus K_i)}+d.      \tag{10}
$$
Indeed for fixed $\ell>i$ use (5) and Cauchy–Schwarz on $K_\ell\setminus K_i$. The upper density of exceptions to (10) is then at most $e_\ell/d$ by Markov's inequality on the remaining tail. Let $\ell$ tend to infinity. This upgrade is needed because a small positive upper density for each fixed tail would not suffice.

List the exceptional sets in (5), (10) for $d=1/k$, and (3) for a countable uniformly dense family in $C_0(Y)$ drawn from $C_c(Y)$, with thresholds $1/k$ for the absolute integrals. Every set has density zero. Choose increasing conductor cutoffs tending to infinity such that at every cutoff from the $m$th one on, the union of the first $m$ sets has proportion at most $2^{-m}$. In the band from the $m$th cutoff up to the next, remove the first $m$ sets. At a cutoff inside this band all removed indices so far lie in their union, up to a fixed finite prefix. The retained set has density one and eventually avoids each listed set.

Along it (5) on one compact and (10) give bounded total variation of $r_j\,dA$ for large conductor. Uniform approximation now gives convergence to zero against every $C_0$ test. Also (10) gives vanishing limiting absolute tails as $i\to\infty$. For an arbitrary bounded continuous $H$, multiply by a continuous compact cutoff between zero and one equal to one on $K_i$. The discarded integral has limsup bounded by $\|H\|_\infty B\sqrt{\operatorname{area}(Y\setminus K_i)}$. Sending $i$ to infinity proves §1 with the same index set throughout.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014887/)

[Humphries and Thorner, Theorem 2.4 and §5](https://arxiv.org/pdf/2403.14591) give the fixed smooth test context for Hecke forms. The estimates here are derived independently for joint Laplace eigenfunctions.

[Lindenstrauss and Venkatesh](https://arxiv.org/pdf/math/0503724) provide the spectral filtering motivation. [Kelmer](https://arxiv.org/pdf/0708.0296) gives background on joint quantum ergodicity in products of hyperbolic planes. The proof above uses the classical Moore ergodicity theorem and supplies its own microlocal domination and restriction argument.

[Hyperbolic spherical transform, §2.4](https://pure.manchester.ac.uk/ws/portalfiles/portal/60707267/qe_hyperbolic.pdf) · [Hilbert modular surfaces and cusps](https://people.clas.ufl.edu/jeremybooher/files/hilbert_modular_surfaces.pdf) · [Nonnenmacher, Sjöstrand and Zworski on semiclassical Fourier integral operators](https://math.berkeley.edu/~zworski/nsz1f.pdf).
