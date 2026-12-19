# Rank selection for a gap-dominated molecular CC class

## Statement

We use the explicit-class option in [PC-1730](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1730). Here is a sufficient condition on the Hamiltonian alone. It allows nonzero double excitations, interactions between fragments, dense integrals and growing electron number. The condition becomes more restrictive with size. The result does not imply a polynomial bound for every system called single-reference in chemistry.

Use $L\ge2$ spin orbitals in an orthonormal basis, a fixed electron-number sector, a reference determinant $|0\rangle$ and $r=\min(N,L-N)$. The cases $r=0$ are trivial. Write the physical one- plus two-body Hamiltonian as

$$ H=E_* I + F+V,\qquad
 F=\sum_p f_p n_p-\sum_{i\ {\rm occupied}} f_i I . $$

Use an occupied–virtual gap lower bound $\Delta>0$ for the diagonal orbital energies, so an excitation of rank $j$ has diagonal energy $D_\mu\ge j\Delta$. No self-consistency of the diagonal split is required. Write $V$ as a sum of normal ordered number-preserving monomials of body order at most two and let $B$ bound the sum of their absolute coefficients. Require

$$ 0\le B\le \Delta/(256 L). $$

The split and bounds are supplied, with all energies bounded in magnitude by a fixed polynomial in $L$ and $\Delta^{-1}$ polynomially bounded. One can alternatively sum coefficient upper bounds and check the displayed inequality. Use finite rational input or ordinary polynomial-time precision access with certified bounds, including to the split. Complexity includes the input bit length. The FCI comparison uses exactly this same finite basis.

**Theorem.** For absolute tolerance $\epsilon>0$, choose the least integer $m\ge1$ with $64B L^{-m}\le\epsilon$ and put $k=\min(r,2m)$. The unmodified rank-$k$ projected coupled-cluster equations have a stable reference-connected solution. Its energy and the energy after $m$ exact simultaneous updates from zero both approximate FCI to within $\epsilon/2$. Computing the energy to total error $\epsilon$ costs polynomial time in $L$ and $\max(1,1/\epsilon)$, including controlled iteration error. The result uses a rank propagation property of the actual CC equations.

## Uniform contraction at every rank

Let $X_\mu$ be the signed excitation monomial taking the reference to determinant $\mu$ with positive coefficient. These even strings commute because they annihilate only occupied and create only virtual orbitals, so repeated labels across two strings give zero and disjoint strings commute. For a vector of amplitudes $t$ put $T=\sum t_\mu X_\mu$. Use the vector 1-norm and its induced determinant matrix norm. Every monomial is a signed partial permutation, so $\|T\|\le\|t\|_1$ and $\|V\|\le B$. In particular no norm factor equal to the FCI dimension is needed.

Since $[F,X_\mu]=D_\mu X_\mu$, the similarity transform of $F$ is just $F+[F,T]$. With $P_k$ extracting excited coordinates through rank $k$, the fixed-point map and energy are

$$ G_k(t)=-D^{-1}P_k e^{-T}V e^T|0\rangle,\qquad
 E(t)=E_*+\langle0|V e^T|0\rangle . $$

These are the standard residual equations rearranged, with the left exponential dropping out of the reference row. On the closed unit ball, $\|G_k(t)\|_1\le e^2 B/\Delta$. Integrating the derivative of each exponential along the straight segment gives Lipschitz constants at most $2e^2 B/\Delta\le1/L$ for the map and $eB$ for the energy. Consequently there is a unique fixed point in this ball at every rank, and the error of the $m$th iterate in amplitude norm is at most $L^{-m}$. This also bounds the effects of additive update errors by a geometric series. The same estimates hold along $V\mapsto sV$ for $0\le s\le1$.

At full rank the residual equations imply the exact eigenvalue equation on multiplying by $e^T$. The energy is within $eB$ of $E_*$. The Hermitian perturbation norm is at most $B$ by the triangle inequality for the spectral norm. By the variational principle all but the lowest eigenvalue are at least $E_*+\Delta-B$. Thus the solution selects the nondegenerate ground state. Its reference coefficient is one in intermediate normalization and its remaining vector has 2-norm at most $\exp(e^2B/\Delta)-1$ by the amplitude bound. This proves reference dominance from the hypotheses.

## Why the chosen rank suffices

A rank-$j$ output of $G$ depends only on amplitudes of ranks at most $j+2$. Indeed $e^T$ only raises rank or preserves it through its identity term. The middle operator lowers rank by at most two and $e^{-T}$ cannot lower it. The energy similarly sees only ranks at most two. In simultaneous updates from zero the full and rank-$k$ iterates agree through rank $k$ after one update, through $k-2$ after two, and through $k-2(m-1)$ after $m$. If $k=r$ they agree everywhere. Otherwise the last range includes rank two. Their **energies coincide at step $m$**. The full iteration error in energy is at most $eB L^{-m}$, and comparison of both fixed points through this common iterate gives at most $2eB L^{-m}$. This includes the case $B=0$.

For numerical solution one can also require a prescribed residual tolerance. For instance the 1-norm of the projected CC residual after $m$ steps is at most $\max_\mu D_\mu(1+1/L)L^{-m}$ at the chosen rank. Additional iterations at the same rank can reduce this arbitrarily.

## Cost and precision

To evaluate one update keep only determinants through rank $\min(r,k+2)$. Form the right exponential by its terminating series on these coordinates, multiply by the monomials in $V$ retaining outputs through rank $k$, and form the left exponential there. The rank argument proves exactness of these operations. At most $\sum_{j\le k+2}L^{2j}$ determinants are needed. Simple nested loops over determinants, excitations and integrals suffice. The per-step cost is $L^{O(k+1)}$ with absolute constants. Since $L^m\le L\max(1,64B/\epsilon)$, even the dense cost is polynomial jointly in size and inverse tolerance.

For rational input one may do each update exactly from dyadics and round once. Let $\epsilon_0=\min(1,\epsilon)$ and allow total amplitude rounding error per update at most $\eta=\epsilon_0/[256(1+B)]$. Rounding each coordinate to within $\eta$ divided by the retained amplitude count suffices. The rounded iterates stay in the unit ball by the strict image bound. Their distance to exact iterates is at most $2\eta$, costing at most $2eB\eta$ in energy. Round the final scalar to within $\epsilon_0/16$. Within a step one can use a common denominator for the input coefficients, dyadic powers through degree $2L$ and two factors of $L!$ for the exponentials, followed by individual diagonal divisions. Bit lengths are polynomial because degree, log term counts and input denominator bit sums are polynomial. Rounding between steps prevents iterated denominator growth.

For precision-access input retain a safety margin by approximating the coefficients before iteration. For example, approximate $F$ so each excited diagonal changes by at most $\delta\Delta$, approximate $V$ in coefficient sum error by at most $\delta\Delta$, and $E_*$ within $\epsilon_0/64$, with $\delta=\epsilon_0/[10^5(1+B+\Delta)]$. This requires only polynomially many bits by summing errors over the polynomial list. On the unit ball the change in the map at a fixed argument is at most $e^2\delta(1+B/\Delta)/(1-\delta)<10\delta$ by the reciprocal difference formula. The energy evaluation changes by at most $e\delta\Delta+\epsilon_0/64$. The original contraction now bounds the total amplitude discrepancy by $2(\eta+10\delta)$. The ball is still invariant and the combined energy error is below $\epsilon$. Only the input bounds, never a computed FCI energy, enter rank selection.

## A nonzero Coulomb family

Take $n$ helium nuclei at $(4i,0,0)$, $1\le i\le n$, and $2n$ electrons. At each center include both spins of an s orbital proportional to $(1-|x|^2)_+^3$ and a p orbital proportional to $x_3(1-|x|^2)_+^3$ in local coordinates, normalized and rescaled to radius $a=n^{-4}$. Thus $L=4n$. Fill the s orbitals. Take $F$ from the kinetic operator, which is diagonal by parity and disjoint support. In the unit ball the p kinetic energy exceeds the s kinetic energy. Indeed for $f=(1-r^2)^3$, integration by parts gives $\int|\nabla(x_3 f)|^2=\int x_3^2|\nabla f|^2$. The ratio $|\nabla f|^2/f^2=36r^2/(1-r^2)^2$ is strictly increasing, so weighting the radial average by $r^2/3$ strictly raises it. The gap is a positive constant times $a^{-2}$.

Use $E_*$ for reference kinetic energy and nuclear repulsion, and put electron–nuclear and electron–electron terms in $V$. Each nonzero one-body integral uses one center and a sum over nuclei. Each nonzero two-body integral uses two orbital products, each product on one center. There are $O(n^2)$ terms counting nuclear summands. Each has magnitude $O(a^{-1})$ by local scaling or separation. Thus $B/\Delta=O(n^2 a)=O(n^{-2})$, meeting the criterion eventually. These are finite-basis Coulomb Hamiltonians. Their tight basis is chosen for the theorem and no claim of accuracy relative to the continuum ground state is made.

On-site promotion of both opposite spins to p has a strictly positive double-excitation integral, the Coulomb quadratic form of the nonzero s–p transition density (equivalently integrate its squared electrostatic field). There are also intersite doubles exciting one electron on each of two centers. The transition density has only angular momentum one with nonzero dipole in the third direction. The exterior potential is exactly dipolar, and integration against the second transition density picks out the linear harmonic coefficient about the second center. For separation along the first direction the resulting dipole interaction is nonzero. Exchange between disjoint centers vanishes. Thus even the reference connects to correlated intersite determinants. Integral precision access in this example follows by finite spherical harmonic expansion of each product through degree two, radial polynomial integration inside each ball and exterior multipoles for disjoint balls. All scales are polynomial.

## Scope and references

[Lee et al., arXiv:2208.02199](https://arxiv.org/abs/2208.02199) motivate the joint cost question. [Hassan et al.](https://doi.org/10.1007/s00211-023-01371-x) analyze full CC equations. [Bravyi, DiVincenzo and Loss](https://arxiv.org/abs/0707.1894) provide related polynomial simulation results for weakly interacting spins. The estimate above is for the energy of actual rank-truncated fermionic CC roots and their iterates. It does not presume a fitted convergence law or a size-independent interaction-to-gap ratio. Removing the inverse-size smallness while retaining a polynomial dense-rank cost remains open here.
