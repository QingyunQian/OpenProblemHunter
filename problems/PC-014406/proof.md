# A gap obstruction for a bulk density crystal to Pfaffian ramp

I address the **extended-system alternative** in PC-14406. A genuine density crystal cannot be connected by a uniformly gapped local bulk path of bounded length to a locally indistinguishable Pfaffian ground sector. Below is a quantitative version for the repulsive magnetic Bose–Hubbard model at fixed filling, **without a site cutoff**. It also says exactly why this argument cannot be applied to a Tao–Thouless pattern already vanishing on widening cylinders.

## Bulk statement

Probe a bulk path on tori of linear size $L$ and bounded aspect ratio. Take compatible multiples of the magnetic cell, flux $1/6$, and $N=|\Lambda|/6$. Allow hopping in either direction, Peierls phases and bounded site potentials. The proof uses only the following bounds, so permits inhomogeneous paths as well. For $0\le s\le1$ let
$$
H=\sum h_{ij}a_i^\dagger a_j+\tfrac12\sum_i U_i n_i(n_i-1)
$$
have fixed-range Hermitian $h$, uniformly bounded entries, $0<u\le U_i\le C$, and bounded first derivatives of all coefficients. Piecewise smooth paths of bounded integrated maximum derivative are equivalent by reparametrization. All distances refer to a common two-dimensional local lattice. The argument also works for other fixed positive densities.

Let $P$ be the projection onto the lowest fixed $r$ states in this particle sector, $r=3$ for the usual bosonic Moore–Read torus sector. Use the gap $\Delta=E_{r+1}-E_r$, not an intra-sector splitting. For a region $B$ write
$$
d(P,B)=\sup_{\|O_B\|\le1}\inf_z\|P O_B P-zP\|.
$$
Suppose initially a fixed ball has $d\ge c_0>0$ and finally $d=o(1)$ uniformly on balls of radius $\epsilon L$ for some fixed small $\epsilon>0$. Then for **every** $a<1/4$, $a>0$, for all sufficiently large sizes,
$$
 \min_s\Delta(s)<L^{-a} \tag{1}
$$
in fixed energy units. A radius $L^\beta$ instead gives every $a<\beta/4$. A change of the rank of an isolated ground band already precludes gapped continuation of that band.

The endpoint tests are the operational difference between broken translation symmetry and intrinsic topological degeneracy. The translated 2020 and 0202 roots are locally distinguishable on a thin strip. For a nonvanishing physical density contrast it suffices to use a bounded truncation of density, as proved below. The final test is the usual local code property of a topological liquid. I use it as the specification of the target, without assuming a proof that the isotropic microscopic Hamiltonian realizes it.

## Uniform low-energy estimates

Write $V=|\Lambda|$ and $e(k)$ for ground energy at number $k$. Constants below are independent of the path parameter and volume. The same bounds apply after deleting one site. For $k\le C_0 V$ a dispersed occupation trial vector gives $e(k)\le C k$ and the one-body term is bounded below by $-C k$. Hence in a ground state $\sum\langle n_i^2\rangle\le C k$. Moreover
$$ e(k+1)\le e(k)+C,\qquad e(k-1)\le e(k)+C \quad(k>0). $$
Indeed use all the trial vectors $a_i^\dagger\psi$ and divide the sum of their energy excesses by $V+k$. The commutator sum is $\langle d\Gamma(h)\rangle+\mathrm{tr}\,h+\sum U_i\langle(n_i+1)n_i\rangle$. For removal the denominator is $k$ and the numerator is $-\langle d\Gamma(h)\rangle-\sum U_i\langle n_i(n_i-1)\rangle$. Creation at zero holds directly.

The first $r$ eigenvalues lie within a fixed constant of $e(N)$. Choose a site whose total expected occupation on itself and its hopping neighbors in a ground state is bounded by a constant, by averaging. Deleting its incident hopping terms costs at most a constant in expectation by Cauchy–Schwarz. In the resulting block decomposition labeled by $n_i=m$, the rest energy is at least $e(N)-Cm$, since a rest state extends with an empty site and addition costs at most $C$ per particle. Including its on-site term gives a block lower bound $e(N)+u m^2/2-C'm$. Thus some bounded $m$ has block ground energy at most $e(N)+C''$ (choose the bound larger than the mean excess). Use the rest ground states at $N-m-j$ with $m+j$ bosons on the removed site, $0\le j<r$. Removal costs at most $C$ per step. On this orthonormal span all diagonal energies are at most $e(N)+O_r(1)$. In the original Hamiltonian the compressed excess over $e(N)$ is positive, so its maximum is at most its trace, $O_r(1)$. This proves the assertion by min–max.

For **any** site the same block lower bound holds. Its incident hopping terms can be bounded below by $-\delta\sum_{j\sim i}n_j-C_\delta n_i$, but that would lose control on the rest. Instead separate the full Hamiltonian on the event $n_i\ge l$ by a different estimate. On the rest, lower each neighboring site potential by a fixed small amount. The change in rest ground energy must be controlled locally. The following direct argument avoids using a bound on that change.

Take a normalized eigenvector of the low band and let $p_i(l)=\Pr(n_i\ge l)$, $p(l)=\max_i p_i(l)$. Test its eigen-equation against $\Pi_i\psi$, where $\Pi_i=1_{n_i\ge l}$. The **deleted** Hamiltonian commutes with $\Pi_i$ and its block lower bound gives
$$
c\langle n_i^2\Pi_i\rangle\le
|\langle\Pi_i\psi,H_{\rm incident}\psi\rangle|,\qquad l\ge l_0.
$$
Each hopping term on the right is at most
$\langle(n_i+1)\Pi_i\rangle^{1/2}\langle(n_j+1)1_{n_i\ge l-1}\rangle^{1/2}$ by moving the operator at $i$ to the bra. In the first factor use $n_i+1\le 2n_i^2/l$ on the event. In the second split the neighbor at $l$. Squaring and using bounded degree yields
$$
 l^3 p(l)\le C\left[(l+1)p(l-1)+\sum_{k\ge l}p(k)\right].
$$
Maximize $e^l p(l)$ over $0\le l\le N$. At a maximizing index $p(l-1)\le e p(l)$ if $l>0$ and the tail sum is at most $p(l)/(1-e^{-1})$. Thus the maximizer is bounded and $p(l)\le C e^{-l}$. This controls unbounded density tests as well, by summing tails. Superpositions in the band cost at most a factor $r$ by Cauchy–Schwarz.

## Compression and transport

Suppose contrariwise that the gap is everywhere at least $g=L^{-a}$. Compress to at most $M=\lceil(\log L)^2\rceil$ particles per site. The preceding bound and a union bound give leakage in norm smaller than every inverse power of $L$. In the number sector $\|H\|=O(N^2+N)$, so projecting each of the first $r$ vectors changes its eigen-equation by a superpolynomially small residual, uniformly. Min–max on their projected span bounds the increase in each of the first $r$ eigenvalues by this accuracy, and the next cannot decrease. The compressed gap is at least $g/2$. Projecting the residuals onto energies above the band and dividing by the separation shows that the two rank-$r$ projections differ in norm by less than any inverse power. We embed compressed local operators by zero on discarded **local** levels and use identity elsewhere. Local tests compress to the truncated tensor product. These operations and the small projection error preserve both endpoint criteria.

Here are details of the length estimate for spectral transport. They are included because a locality bound for an untruncated spin model with constants independent of the boson cutoff would not suffice. Use truncated local Hamiltonians on the full tensor product for real-time propagation. Both interaction norms per term are at most $J=C(1+M)^2$ for $H,H'$. They preserve number. No gap in other number sectors is needed.

For each term of $H'$ integrate its Heisenberg evolution against a real odd filter with Fourier transform (convention $e^{i\omega t}$)
$$ \widehat F(\omega)=-i(1-e^{-\sigma^2\omega^2/2})/\omega,
\qquad \sigma=g^{-1}\log L . $$
For example $F(t)=-\mathrm{sgn}(t)\operatorname{erfc}(|t|/(\sqrt2\sigma))/2$. Its $L^1$ norm is $O(\sigma)$. For the sum $D$ of filtered terms, the off-band matrix elements of $-i[D,P]$ agree with $P'$ up to an error bounded by $C_r\|H'\|e^{-\sigma^2g^2/8}/g$, now writing $P$ for the compressed projector. This follows column by column in an instantaneous eigenbasis from the energy denominator formula, with no internal gap. Number conservation removes the other sectors. Integrating the error in the unitary frame gives superpolynomially accurate transport.

Cut time at $\sigma\log L$ and replace each real-time evolution by evolution inside a ball of radius $R=C J\sigma\log L$ around its term. The Gaussian tail and the finite-range Lieb–Robinson estimate give superpolynomially small total error, even summed over $O(L^2)$ terms. Explicitly the commutator path series has bounded branching at each bond and tail bounded by a polynomial times $\exp(CJ|t|-cR)$ at the boundary. Duhamel comparison integrates that boundary commutator. The resulting generator has one bounded number of terms per center, radius $R$, norm per term at most $C J\sigma$. All terms remain number preserving.

For evolution in path time of length one, commutator paths of these new balls have at most $C R^2$ choices at each overlap. To reach distance $\ell$ requires at least $\ell/(2R)-O(1)$ steps. Summing the ordered-integral series gives a bound with polynomial prefactor times
$$ \exp(C R^2 J\sigma-c\ell/R). $$
For instance insert a factor $e^m$ in the $m$th series term and compensate by the exponential of minus the minimum path length. This bound also controls the error of localizing the transported observable by averaging over on-site unitaries outside the ball, summing at most $V$ errors. It is dimension independent. At $\ell=\epsilon L$ the bound goes to zero since $R^3J\sigma=L^{4a}$ times at most powers of $\log L$. The transported initial test therefore remains supported, up to $o(1)$, inside a correctable final ball. Its distance to scalars on the transported band is unchanged under simultaneous unitary transport of test and projector. This contradicts the endpoint inequalities and proves (1).

## Which limits are excluded?

This rules out a bounded-length, uniformly gapped local bulk interpolation starting from genuine crystal order and ending in the Pfaffian phase. It allows completely general intermediate states. It does not assert that a change of cylinder circumference is a bounded-length path on a fixed graph. If the small-circumference orbital is already winding around a growing system, if density contrast disappears in the two-dimensional limit, or if new sites or seam bonds are moved over macroscopic distances, the endpoint or metric hypotheses must be checked anew. In particular a fixed thin cylinder need not cross a thermodynamic transition. No claim about a minimum time at small particle number or a thermodynamic proof of the Pfaffian endpoint follows. These distinctions are essential to applying the bulk obstruction to [the proposed preparation](README.md#sources).

## Check on the zero-transverse-hopping starting point

There is an additional obstruction even without assuming initial CDW contrast for the literal uniform decoupled-row start. Take $L_x$ a multiple of six and $L_y>3$, uniform chemical potential and on-site repulsion, rows periodic with no longitudinal twist. Use the Landau gauge putting flux phases on the absent transverse links. Each row has its own conserved integer charge. If a minimizing allocation is nonuniform, permuting rows already gives at least $L_y$ orthogonal ground states. Otherwise each row has $L_x/6$ bosons and admits a real translation-invariant ground vector (positivity of the hopping ground vector, with the conventional minus sign). Apply $\exp(2\pi i\sum_x x n_x/L_x)$ in just one row. This shifts its translation eigenvalue by a nontrivial sixth root. The expectation change is at most $2|t_x|(L_x/6)(1-\cos(2\pi/L_x))$ since the current vanishes and the one-body hopping norm is at most $2|t_x|$ per particle. Twists in different rows and the original product have distinct row translation labels. The Hamiltonian preserves each label, so the same energy bound holds on their span. Min–max gives $E_4-E_3=O(1/L_x)$. Hence simply turning on hopping from zero on these extended tori cannot start with a uniformly separated three-state band. This is an endpoint obstruction, distinct from the phase distinction for an ordered start.
