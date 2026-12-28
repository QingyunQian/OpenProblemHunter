# A uniform rate for critical return divisors with arbitrary preperiods

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Statement

In PC-15001 one may take
$$
r(n,m)=\frac1{\log\log(n+e^{\,e})},\qquad k=2
$$
where the $e$ in this display is Euler's number. In fact, for each compact test support one gets $O((\log(n+2))^{-a})$ for some family-dependent $a>0$, uniformly for $0\le m<n$. The proof covers the question's hypothesis (H). A final argument also allows one to dispense with it. The proof makes quantitative the inverse-island argument of [PC-15000, Section 1–3](https://github.com/QingyunQian/OpenProblemHunter/blob/6785b2187e268d5d929985baae7b3fd309eee7be/problems/PC-015000-solution/islands.md). The estimates below do not assume a convergence rate for any class of return divisors.

Write $p=n-m$, $D=d^3$, $b=D-1$ and use $e$ henceforth for the generic exceptional count. We may discard finitely many small $n$ by increasing the test constant. Put $L=\log n$, and use $dd^c\log|z|=\delta_0$ in dimension one. All estimates are local on relatively compact coordinate charts with room to enlarge them. Constants and positive powers denoted $a$ may change. The selected rate works for every such power.

## Potentials

For $e=0$ put
$$
u=\frac{\log [F_n,F_m]}{d^n+d^m},
$$
where brackets denote chordal distance. For $e=1$ work in moving polynomial coordinates, and use
$$
u=d^{-n}\big(\log|F_n-F_m|-\log^+|F_n|\big).
$$
Indeed the generically unique exceptional point is a totally ramified fixed point, hence a simple root of the fixed-point equation. Near a special parameter all candidate exceptional fixed points continue as simple fixed points. Total ramification is analytic and a finite union of proper analytic sets cannot cover a neighborhood, so one branch persists. The mark cannot meet it as that would exhaust all critical multiplicities in a small disk and force persistent coincidence. The polynomial coordinates are thus available throughout the chart. Changes between them are affine, changing $u$ by $O(d^{-n})$ on compact overlaps, in the sense of the difference of the regular parts.

Write $S$ for the normalized divisor in the question, replacing its denominator by $d^n$ when $e=1$ for now. On each chart
$$
dd^c u=S-T+dd^c O(d^{-n}),\qquad T=T_c,\qquad u\le C d^{-n}.
\tag{1}
$$
More precisely $u+G_n$ is plurisubharmonic with curvature $S$, where $G_n=G+O(d^{-n})$ and $dd^cG=T$. This follows by Poincaré–Lelong and the telescoping lift formula. For a homogeneous holomorphic lift $P_\lambda$ of $f_\lambda$, the correction $\log\|P_\lambda Z\|-d\log\|Z\|$ is smooth and bounded on compact parameter sets times the sphere for $\|Z\|=1$. Thus the normalized log norms converge with error $O(d^{-j})$ at iterate $j$. The weighted sum for $e=0$ has the asserted error even for small $m$. For $e=1$ use the affine polynomial lift with last coordinate one. An escape radius beyond which $|f(z)|\ge 2|z|$ gives the upper bound in (1).

The lift limit is jointly Hölder on compact sets in the parameter and the initial phase variable in local coordinates. Indeed the orbit of the skew product has Lipschitz constant at most $C^j$ there, so in the telescoping series take a Hölder exponent $\beta>0$ with $C^\beta<d$. In particular $G$ is Hölder. Write $\mu_\lambda$ for the limit of $d^{-j}(f_\lambda^j)^*\omega$ on the sphere. Its local potentials enjoy the same uniform Hölder bounds, and
$$
\mu_\lambda(B(z,r))\le C r^\beta,\qquad
|(\mu_\lambda-\mu_{\lambda'})(\phi)|\le C|\lambda-\lambda'|^\beta\|\phi\|_{C^2}.
\tag{2}
$$
Test with a disk cutoff and subtract the center value of the potential for the first inequality. The second follows by integration by parts. Smooth area pullbacks of the mark at time $j$ have local mass $O(d^j)$, also uniformly on parallel complex line disks with a fixed collar, by the bounded potentials.

## A quantitative inverse-target estimate

We need uniformity as a map approaches a locus with extra exceptional points. On a small chart there is a bounded holomorphic function $g\not\equiv0$, $|g|\le1$, with the following property. In each fiber $f_\lambda^3(z)=a$ of degree $D$, the diameter of the set of roots is at least $c|g(\lambda)|^C$. In the polynomial case only bounded affine targets in a fixed sufficiently large escape disk are considered.

Here are details. The degree-$D$ homogeneous binary forms giving fibers span a pencil. The condition that some form in the pencil be a pure $D$-th power is algebraic by projective elimination. Such a fiber implies local degree $d$ at three successive points. There are at most two totally ramified points by Riemann–Hurwitz, so this forces an exceptional cycle. For polynomials use instead the condition that the monic degree-$D$ polynomial obtained by dividing $f^3$ by its leading coefficient has the form $(z-z_0)^D+c_0$. This is algebraic by reading $z_0$ from the next coefficient and requires a finite exceptional cycle. Thus in each case some polynomial defining the bad coefficient locus is generically nonzero. Take it as $g$ after scaling. If the fiber has small diameter $r$, replacing all its linear factors by one of them changes its coefficient vector by $O(r)$ after consistent normalization. In the rational case the fiber $b_1P_1+b_2P_2$ can be taken with $|b_1|^2+|b_2|^2=1$ and its norm is bounded above and below by compactness. Adjust the two forms by $\bar b_i$ times that change. The pencil now has the bad property and still defines a degree-$D$ map for small $r$. In the polynomial case replace the roots of the finite fiber, adding back the constant. The Lipschitz bound for the defining polynomial gives the assertion.

Set
$$
\gamma=-\frac{\log(1-d^{-3})}{12\log d}>0,\quad
\delta=\exp(-L^{\gamma/4}),\qquad k_0=3\lfloor(\log_d L)/12\rfloor.
$$
For $|g|\ge\delta$, every relevant target $a$, and $k\ge k_0$ divisible by three,
$$
\left|d^{-k}(f_\lambda^k)^*\delta_a(\phi)-\mu_\lambda(\phi)\right|
\le C L^{-\gamma/2}\|\phi\|_{C^2}.
\tag{3}
$$
To verify it, a spherical disk of radius $r$ centered at $z$ maps under $f^3$ onto a set containing the disk about $f^3(z)$ of radius $c\delta^C r^b$ for small $r$. Take an intermediate circle with radius in $[r/2,r]$ staying at distance $c_D r$ from all $D$ roots over the center image, by deleting short radial intervals. At least one root is also at distance $\gtrsim\delta^C$ from points of this circle in the sense that the maximum of the distances has this bound by the diameter estimate. Factorization of the homogeneous form gives the stated lower bound on the image distance on the circle. Proper covering of the smaller target disk follows by the argument principle. The comparison constants are uniform since products of normalized linear forms have coefficient norm bounded above and below for fixed degree. In polynomial coordinates this argument is used with bounded centers along the orbit. If an orbit center leaves a large escape disk before time $k$, its final image already stays a fixed distance from any allowed target.

Iteration shows that in every disk of radius $\rho$ there is a point where
$$
v=d^{-k}\log[f_\lambda^k(z),a]\ge
-C (b/D)^{k/3}\big(1+|\log\delta|+|\log\rho|\big).
$$
Indeed the final image contains a disk with at least this logarithmic radius before normalization. Since $v\le0$ and adding a pullback potential differing by $O(d^{-k})$ from a uniformly Hölder potential makes $v$ subharmonic, the submean inequality on a disk of radius $3\rho$ about this point bounds the average of $-v$ over the original disk by the right-hand magnitude plus $C(\rho^\beta+d^{-k})$. Cover the sphere with bounded overlap and take $\rho=L^{-C_1}$ with $C_1\beta>\gamma$. This gives the $L^1$ bound $O(L^{-\gamma/2})$ since $(b/D)^{k_0/3}=O(L^{-\gamma})$. Integration by parts gives (3).

The discarded set has small trace mass:
$$
\int_{\{|g|\le 2\delta\}} T\wedge\omega_{\rm flat}^{s-1}\le C L^{-\gamma/4}
\tag{4}
$$
on inner compacts in complex dimension $s$. Indeed $-\log|g|$ is integrable against this measure. One justification is to regularize $\log|g|$ by $\tfrac12\log(|g|^2+\epsilon)$ and integrate by parts against a compact cutoff times that function. Its local $L^1$ norm is uniformly bounded, as is the mass of its positive Laplacian by testing with a larger cutoff. Its gradient has uniformly bounded local $L^1$ norm by the local Newton potential decomposition (the gradient kernel is locally integrable and the harmonic remainder has an interior estimate). The bounded continuous potential of $T$ now gives the required bound, and monotone convergence finishes.

## Two freezing scales

We prove for every nonnegative smooth test function in a fixed inner chart
$$
\int \psi(S-T)\wedge\omega_{\rm flat}^{s-1}\ge -C L^{-a}\|\psi\|_{C^1}
\tag{5}
$$
for some $a>0$ independent of $m$. The following choices allow freezing even in the presence of multiple roots. Put $h=\lfloor(\log_d n)/4\rfloor$.

* If $p\ge h$, set $k=k_0$, $j=n-k$, $M=d^k$. On inverse sheets of $F_j$ the equation is $f_{\lambda(z)}^k(z)=F_m(\lambda(z))$. Freeze the parameter and the target at a point of the sheet. Here $d^k\le L^{1/4}$ and $d^{m-j}=O(n^{-1/4}L^{1/4})$.
* If $p<h$, take $l=3\lfloor(\log_d n)/12\rfloor$, $k=l+p$, $j=n-k$. The equation on the sheet is $f_{\lambda(z)}^k(z)=f_{\lambda(z)}^l(z)$. Freeze only the parameter. Here $d^k\le\sqrt n$. Let $M=d^k+d^l$ for $e=0$, $M=d^k$ for $e=1$. The frozen root divisor is the pullback by $f^l$ of the entire fixed-point divisor of $f^p$ (finite part for polynomials), with multiplicities.

In both cases the frozen root probability (division by $M$) satisfies (3), in the second case by averaging over fixed points. Polynomial targets in the first case are bounded whenever $z=F_j$ is bounded since $m\le j$ and there is a common escape radius. Finite periodic targets in the second are uniformly bounded. The ratio $d^j M$ to the chosen normalization is one except in the first case with $e=0$, where the relative loss is $O(d^{-h})$.

## Quantitative islands and root retention

We give the counting details of (5). In a coordinate direction slice by parallel complex lines. One-dimensional normalized spherical pullbacks $T_j=d^{-j}F_j^*\omega$ and the restrictions of $T$ have uniformly bounded masses on inner charts. Exceptional slices on which a return identity holds can be ignored by Fubini. Ordinary slicing here follows by restricting the logarithmic potentials and integrating by parts, hence gives equation multiplicities. We integrate estimates over transverse parameters. Summing the coordinate directions gives the trace.

Tile a compact inner rectangle on each slice with squares of mesh
$\eta=\exp(-3L^{\gamma/4})$, allowing a collar. Ignore squares meeting $|g|<\delta$. By the derivative bound for $g$ these lie in $|g|<2\delta$, controlled after integration by (4). The mesh translation may be chosen separately for each slice so the sum of boundary image lengths of $F_j$ is $O(\eta^{-1}d^{j/2})$ by Fubini, Cauchy–Schwarz and the area bound. The same averaging gives zero boundary $T_j$ mass. Treat constant $F_j$ on a slice as contributing zero $T_j$ there. All errors below are uniform and may be integrated using the resulting slice inequality without having to select the meshes measurably.

Fix a retained square $V$ and its center map. On the target sphere use a grid of mesh $r=L^{-\sigma}$ for a small fixed $\sigma>0$. One can use subdivisions of the six faces of a cube radially projected to the sphere, with a common rotation. There are $q=O(r^{-2})$ faces. Remove strips of width comparable to $r^2$ along the edges. Choose the rotation so the discarded mass of the center equilibrium measure is $O(r)$, by averaging over rotations using the strip area. Use nested shrunken faces, separated by constant multiples of $r^2$, so the outer shrunken face $U_i$ contains an inner smooth cutoff $0\le\phi_i\le1$ of $C^2$ norm $O(r^{-4})$, the sum of the cutoff integrals is at least $1-Cr$, and each integral is $O(r^\beta)$ by (2). The strip estimate applies to the widest shrinkage. In the polynomial case discard also the faces meeting a fixed small disk about infinity, chosen so all these faces miss the common disk containing the Julia sets. Such a disk exists by uniform polynomial escape. Remaining faces are in a bounded affine set. One may keep the discarded labels in the island count with weight zero.

It follows from (2)–(3) that every frozen divisor with parameter on this square assigns at least $M w_i$ roots to the support of $\phi_i$, where
$$
w_i=\max\{0,\mu_{\rm center}(\phi_i)-C r^{-4}(L^{-\gamma/2}+\eta^\beta)\}.
$$
Taking $0<\sigma<\gamma/20$ ensures $\sum w_i\ge1-C L^{-a}$ and $\max w_i=O(L^{-a})$.

Write $A_V=\int_V F_j^*\omega$, $B_V$ for the boundary image length and $N_i$ for the number of relatively compact univalent sheets onto $U_i$. We use
$$
\sum_i(A_V-N_i)_+\le4 A_V+C r^{-C}(1+B_V).
\tag{6}
$$
Here is a proof with the error dependence. Any smooth probability density of polynomially bounded supremum in $r^{-1}$ has pullback integral on $V$ differing from $A_V$ by $O(r^{-C}B_V)$, by Stokes using the sphere Green kernel gradient to produce a bounded primitive of the zero-mass difference. An interior bump therefore bounds the total degree of all compact components over each $U_i$ by $A_V+O(r^{-C} B_V)$. Perturb the original grid by random rotations within a ball of radius $c r^2$, keeping each $U_i$ in its assigned face. The perturbation density and the projected vertex densities are bounded by a power of $r^{-1}$. Thus each vertex has expected preimage count $A_V+O(r^{-C}B_V)$. The expected boundary crossings are $O(r^{-C}B_V)$ by the rotation area formula for arcs (the crossing Jacobian is bounded by the product of the speeds). Almost surely edges miss critical values and meet the boundary transversely. In the pulled-back graph, counting degrees and using Euler's formula on the target gives expected edges minus vertices at least $(q-2)A_V-O(r^{-C}B_V)$. The number of bounded complementary regions in the plane is at least this difference. Such regions lie in the square and map properly to target faces, supplying at least one compact component over the corresponding shrunken face. Thus the total degree excess above one is at most $2A_V+O(r^{-C}B_V)$. Discard nonunivalent components and use the individual degree upper bounds to obtain (6).

On these sheets denote the inverse by $\lambda(z)$, with fixed transverse coordinates. In the first freezing regime discard sheets where the parameter or $F_m\circ\lambda$ oscillates by more than $\epsilon_1=\exp(-L^{2/3})$ on the intermediate shrunken face. In the second discard for parameter oscillation alone, using $\epsilon_2=\exp(-n^{3/4})$. For clarity, summed over all squares on one slice, the numbers discarded are at most
$$
C r^{-C}\epsilon_1^{-2}(1+d^m),\qquad C r^{-C}\epsilon_2^{-2},
$$
respectively. Indeed the sheets have disjoint parameter interiors, with summed parameter areas bounded and summed target areas for $F_m$ at most $C d^m$. On disks of radius comparable to $r^2$ a holomorphic map to the sphere with small image area counted with multiplicity has interior oscillation at most $C$ times its square root. Take a surrounding circle of such small length by the area estimate. Outside a ball containing that circle image the covering number is constant and must vanish by small area. A connected chain of polynomially many disks gives the stated bound. Both discard counts divided by $d^j$ are smaller than any inverse power of $L$.

To check root retention, in a bounded coordinate centered on each face choose a contour enclosing the cutoff support within the intermediate face, at distance at least $c r^2/(M+1)$ from every frozen root. Use parallel rectangular boundaries in the cube chart, excluding the forbidden intervals of shrinkage. The homogeneous determinant of the frozen equation has degree at most $2d^k$. Its supremum on unit vectors is at least $\exp(-C d^k)$: the two sphere maps in the equation have different degrees, hence are antipodal somewhere (otherwise shortest-geodesic interpolation gives a homotopy), and their lift norms are at least $\exp(-C d^k)$ by telescoping. A constant target uses a unit lift. Factoring into unit linear forms therefore gives on the contour a chordal separation at least
$$
\exp\big(-C d^k\log((d^k+1)/r)\big).
$$
Here one also divides by lift norms bounded above by $\exp(Cd^k)$, and any root at infinity is counted in the factorization. The moving maps differ from the frozen ones by at most $C^{k+1}\epsilon_i$ in spherical distance by the chain rule on a compact family. This is smaller than the separation in both regimes. To apply the argument principle, move the inverse parameter linearly to the frozen one in the square, and in the first case move the target to its frozen value by linear interpolation in a small sphere chart. This gives a homotopy through holomorphic pairs without boundary coincidences and preserves the coincidence number, using local homogeneous lifts on the disk. Thus every retained sheet counts at least $M w_i$ zeros with equation multiplicities.

Summing (6) with these weights gives at least $(1-C L^{-a})A_V M$ zeros up to the discarded sheets times $M$ and an error $C M r^{-C}(1+B_V)$. The latter errors summed over squares and normalized are bounded by
$C r^{-C}(\eta^{-2}d^{-j}+\eta^{-1}d^{-j/2})$.
Weight by the infimum of $\psi$ on each square, losing $O(\eta)\|\psi\|_{C^1}$ against the bounded normalized area. To remove the omitted squares use a smooth cutoff of $|g|^2/\delta^2$ supported where $|g|\le3\delta$. Replacing $T_j$ there by $T$ costs $O(d^{-j}\delta^{-C})$ by integration by parts, then apply (4). Replacing $T_j$ by $T$ against $\psi$ costs $O(d^{-j/2})\|\psi\|_{C^1}$ by first mollifying at scale $d^{-j/2}$. These estimates after integration over slices prove (5).

## From the one-sided estimate to the rate

In real dimension $N=2s$, convolve $u$ in a smaller chart with a smooth nonnegative radial unit mollifier of radius $\rho=L^{-a/(2(N+1))}$ using the exponent of (5). Equations (1) and (5) imply
$$
\Delta u_\rho\ge -C L^{-a}\rho^{-N-1}-C d^{-n}\rho^{-2}\ge -C L^{-a/2}.
$$
The submean inequality for $u+G_n$ gives $u_\rho\ge u-C(\rho^\beta+d^{-n})$. In particular if at an interior point $u\ge-O(L^{-a'})$ for any fixed $a'>0$, the upper bound in (1) and the ordinary ball submean inequality for $u_\rho+C L^{-a/2}|x|^2$ imply
$\int |u_\rho|\le C L^{-a''}$ on a fixed ball about the point, for some $a''>0$. The same is true of $u$ on a slightly smaller ball by positivity of convolution applied to $C d^{-n}-u$. This is valid uniformly for a point varying in a fixed smaller concentric ball.

First suppose the mark tends to an attracting cycle at some parameter. This gives an open set of such parameters. Select there a parameter of generic exceptional count outside the countably many return relations. For an attracting cycle of period $l$ the return local degree $b_0$ is strictly less than $d^l$ unless the cycle is exceptional. In the polynomial escaping case the affine expression in (1) is $O(d^{-n})$ at this parameter by growth beyond the escape radius. Otherwise the negative logarithm of distance to the limiting point along each phase is $O(1+n)$ for $b_0=1$ and $O(b_0^{n/l})$ for $b_0>1$, by the first nonzero Taylor coefficient of the contracting return. Two late visits in the same phase have separation at least a fixed fraction of the earlier distance by strict contraction there. Different phases, or a fixed earlier visit off the cycle, present no small separation. Thus $u$ at this point is exponentially small in $n$, uniformly in $m$.

There is a separate way to initialize the estimate whenever $T\ne0$, independent of the interpretation of attraction in (H). Choose a fixed small ball with a positive test of $T$ on a strictly smaller ball. On that smaller ball $[F_n,F_m]$ cannot be uniformly below $1/2$ for all points of any sufficiently late pair $n,m$. Otherwise the short-geodesic homotopy expresses $F_n^*\omega-F_m^*\omega$ as a differential of a one-form of norm at most $C(|DF_n|+|DF_m|)$. This follows by integrating contraction with the path velocity along the homotopy, whose endpoint derivatives are bounded away from antipodal pairs. After division by $d^n$, testing costs $O(d^{-n/2})$ by the local area bound. But the pullback estimates give $(1-d^{-p})T+dd^c O(d^{-n})$, contradicting the positive test. Use the moving polynomial coordinates if needed. A point with chordal separation at least $1/2$ gives $u\ge-Cd^{-n}$ in either convention.

If $T=0$ throughout and there is no attracting parameter, use [Dujardin–Favre, Theorem 4](https://arxiv.org/pdf/math/0601612). The mark is passive throughout. Either there are no relations or the preperiodic parameters form a proper closed analytic set with entry into a persistent irrational linearization domain. In the latter case each divisorial component has bounded equation weights independently of both times. Indeed at a generic point take the minimal entry time $j_0$ and period $q_0$ on the component, avoiding the countable union of proper relation loci. In a coordinate centered at the moving periodic point, $F_{j_0}$ vanishes transversely to a finite positive order $w$ (in the sense of order along the divisor). The return multiplier $\lambda_0$ is irrationally neutral. Every later relation involves visits in the same phase, and the leading terms of their difference are multiplied by a nonzero phase derivative and a factor $\lambda_0^i-\lambda_0^j$ with distinct exponents. Thus the order is still $w$. The analytic support has locally finitely many components, giving $O(d^{-n})$ directly in this case.

In either initialized case propagate the ball estimate through overlapping charts. In a fixed open overlap the integral bound supplies a point with the same order of smallness, perhaps depending on $n,m$. The polynomial coordinate error on overlaps is harmless. A finite chain along paths and a finite cover of the prescribed compact give $\|u\|_{L^1}\le C L^{-a_*}$ there with $a_*>0$. Applying (1) against a $C^2$ test form now proves the claimed rate, restoring the factor $d^n/(d^n+1)$ for $e=1$. All constants are independent of the preperiod. $\square$
