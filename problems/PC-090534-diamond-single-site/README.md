# A uniform variational gap for all one-site insertions on the diamond AKLT torus

Let $\Omega$ be the normalized periodic spin-two valence-bond vector of [PC-90534](https://github.com/OpenRSI-Foundation/physics-commons/issues/3838). There exists $`c>0`$ independent of $L\ge3$ such that

$$
 \langle\psi,H_L\psi\rangle\ge c\|\psi\|^2,\qquad
 \psi=\sum_x O_x\Omega,\quad \operatorname{Tr} O_x=0,
$$

for **arbitrary complex one-site matrices**, varying freely with the site. This includes all four irreducible tensor ranks and all lattice momenta. The space has dimension $`24(2L^3)-3`$. Its only coefficient null modes are the three uniform spin rotations. In particular a variational sequence with Rayleigh quotient tending to zero cannot consist of such superpositions.

We use the coherent-state representation and trail suppression of [Chandler](https://doi.org/10.5281/zenodo.24700024), extending the marked-trail estimate to higher harmonics. The other ingredients are a uniform faithful two-site restriction, two edge tests per higher tensor rank, and a gradient estimate removing the spin-one zero mode. See also the [diamond gap work table](https://othermindset.com/api/work/aklt-gaps?format=text&item=diamond-s2) for context. The theorem is a restriction of the quadratic form, not a lower bound on the unrestricted spectral gap.

## 1. Uniform edge support

Use spinor polynomials of degree four per vertex. With $`[u,v]=u_0v_1-u_1v_0`$, the two-site spin-four kernel is exactly the multiples of $`[u,v]`$. Indeed setting the two spinors equal projects onto the fully symmetric component, and vanishing there implies vanishing for proportional spinors by homogeneity, hence bracket divisibility. Distinct edge brackets are relatively prime as irreducible, nonassociate polynomials. The product of all brackets has full degree at every site, proving uniqueness and the singlet property on the torus.

For any edge $xy$ write $`P=P^{(4)}_{xy}`$, $Q=I-P$. Its reduced state obeys

$$
 \rho_{xy}\ge c_1 Q
$$

for an absolute $`c_1>0`$. To see this, consider only the seven edges incident to the two endpoints. Their six exterior neighbors are distinct by bipartiteness and simplicity. Every nonzero vector in the common kernel on these eight sites is

$$
 [x,y]\prod_{j=1}^3[x,u_j]\prod_{j=1}^3[y,v_j]\,R(u,v),
$$

since the central degrees are exhausted. Evaluating the six exterior spinors gives a spanning family on the central pair for the range of $Q$. In fact $R\ne0$ on a dense set, and the two products of three linear forms independently span the two spaces of cubics. A functional annihilating the evaluations must annihilate the products also on the zero set of $R$ by continuity. Thus the central reduced matrix is faithful on $Q$ for every unit vector in this fixed kernel. Compactness of its unit sphere gives a common minimum eigenvalue there. Mixtures inherit it, and the global state's restriction is supported in this kernel by frustration freeness.

## 2. Energy of the insertion

Use a Hilbert–Schmidt orthonormal tensor basis $`T_{\ell m}`$ of single-site traceless operators, $\ell=1,2,3,4$ and $-\ell\le m\le\ell$, and let $`f_{\ell m}(x)`$ be the coefficients. Only the endpoints of an edge contribute after applying its projector. By Section 1 its contribution is at least

$$
 c_1\|P(O_x+O_y)Q\|_{\rm HS}^2
$$

where the two terms act on the corresponding sites. Rotation invariance splits this quadratic form by rank and makes it scalar on magnetic components. Exchange symmetry splits each rank into its sum and difference. At rank one the sum is a total generator and drops out. All other coefficients are strictly positive, as the following explicit test shows.

Use the highest tensor $`(S^+)^\ell`$ and the highest vector of pair spin $4-r$,

$$
 v_r=[x,y]^r x_0^{4-r}y_0^{4-r}.
$$

For $r=\ell$ applying $`(S_x^+)^\ell`$ gives a nonzero multiple of $`x_0^4y_0^4`$ from the term with all down powers at $x$. The other endpoint gives the same amplitude times $`(-1)^r`$. For $\ell\ge2$ repeat with $r=\ell-1$ and apply total lowering once to $`v_r`$ before testing. The bracket is invariant and the all-down-at-$`x`$ term now has coefficient $`(-1)^r(4-r)`$ before raising. The sign relation is again $`(-1)^r`$, now opposite. Both test inputs are in $Q$. These tests give a size-independent positive lower bound times

$$
 \sum_m\sum_{xy\ {\rm edge}} |f_{1m}(x)-f_{1m}(y)|^2
 +\sum_{\ell=2}^4\sum_{m,x}|f_{\ell m}(x)|^2. \tag{1}
$$

## 3. Uniform decay of the coefficient Gram kernels

The spin-two coherent POVM has density $`5|n\rangle\langle n|`$ against probability area on the sphere. Its integral against a spherical harmonic of degree $\ell\le4$ gives, up to a fixed nonzero normalization, the corresponding tensor operator. Indeed the coherent symbols span the matrix space by independence of the spinor monomials in the coherent diagonal, and the symbols have degree at most four in the direction by the symmetric four-spinor realization. Covariance and the multiplicity-one decomposition then give the assertion for the adjoint integral map. Thus for distinct sites our Gram entries are fixed multiples of two harmonic insertions in the classical sphere weight $`\prod_{xy}(1+n_x\cdot n_y)`$ after reversing one sublattice. Possible signs do not affect absolute bounds.

For clarity write out the higher-mark extension of the trail argument. Each harmonic is a symmetric traceless tensor contracted with $\ell$ coordinate slots. Expand the bond product and pair coordinate indices at each site. The uniform sphere moment for $2p$ slots sums the pairings with coefficient $`1/(3\cdot5\cdots(2p+1))`$, by rotation invariance and the moment of one coordinate. Odd moments vanish. A path pairing two slots of the same marked tensor contracts a trace and vanishes. Thus every surviving term joins the two sites by $\ell$ pairwise edge-disjoint trails, together with unmarked loops. Following the labeled slots at the first site determines the ordered trails, with at most $\ell!$ endpoint permutations.

Erase these trails. The remaining paired loop configuration is a term of the positive partition sum. Erasing a pairing at a vertex costs a ratio of at most $1/3$ between the original and residual moment factors. A trail of length $j$ uses $j+1$ pairings including its endpoints. Colors on the open trails contract just the two fixed tensors, bounded by a constant depending only on the rank. Given the ordered trails, endpoint matching and remaining paired graph, the original pairings are determined. Hence the absolute normalized correlation is bounded by a constant times

$$
 \left(\sum_{j\ge d(x,y)} N_j(x)3^{-j}\right)^\ell ,
$$

where $`N_j(x)`$ counts **all** edge-simple trails from $x$. We dropped the joint disjointness constraint only after taking absolute bounds.

Label the four bond types by their primitive shifts. After a step of type $a$, each continuation $b,c,a,b,c,a$ for distinct $a,b,c$ reuses the preceding edge by alternating the shifts. Thus in every block of six further steps at most $3^6-6$ of the nonbacktracking words are available, also on tori where there may be additional coincidences. This is the trail saving from Chandler. Consequently $`N_j(x)\le C 3^j q^j`$ with $`q=(723/729)^{1/6}<1`$. All Gram entries decay at least as $`C' q^{d(x,y)}`$, including the bounded diagonal by adjusting the constant.

## 4. The norm near the rotational zero mode

Graph balls have cardinality at most $`2(2j+1)^3`$ at radius $j$, uniformly on the tori by lifting walks. Schur summation therefore bounds the norm squared of the rank-two through rank-four contributions by a constant times their part of (1). For rank one choose three Cartesian spin components. Their real symmetric Gram kernels $`K(x,y)`$ have zero row sums since total spin kills the singlet. For one component,

$$
 f^*K f=-\tfrac12\sum_{x,y} K(x,y)|f(x)-f(y)|^2 .
$$

Bound the absolute kernel by the exponential estimate and telescope each difference on a shortest path, paying its length by Cauchy–Schwarz. For any fixed edge the number of ordered pairs at distance $j$ whose chosen path uses it is at most $`C(j+1)^6`$, since both endpoints are in balls of radius $j$ about that edge. The sum of $`C(j+1)^7 q^j`$ is finite. Hence this norm squared is bounded by a constant times the rank-one Dirichlet sum in (1). Combining the finitely many components proves the theorem, including the kernel and dimension statement by connectedness.

Run `python3 check.py` for all integer highest-weight tests and the four exhaustive six-step continuation counts. The argument gives no invariance of the variational subspace under $`H_L`$. Excitations with multiple insertions remain outside the result.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
