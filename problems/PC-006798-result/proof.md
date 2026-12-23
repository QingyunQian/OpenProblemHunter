# A Laughlin fusion obstruction to Gaussian decay in charge-preserving matching distance

The Gaussian-decay question with several allowed U(1) charges. The global projected-kernel question is separate and remains open here.

At filling $`1/3`$ use four charge-$`1/3`$ holes and one charge-$`2/3`$ hole. There are configurations of minimum separation at least $`d`$ and charge-preserving matching distance $`r\gg d`$ with overlap modulus at least $`c d^{10/3}\exp(-3d^2/2)`$ in magnetic-length units, in the fixed insertion normalization, and at least $`c'\exp(-3d^2/2)`$ for unit vectors. Thus a uniform Gaussian in $`r`$ is impossible. The bound uses only positive bulk density in the thermodynamic limit and finite-volume holomorphic identities.

## Setup and a uniform bound at fixed separations

Set $`\ell_B=1`$. Use the standard holomorphic Laughlin block for $`N`$ electrons. A hole of strength $`a`$ contributes $`\prod_i(z_i-\eta)^a`$ and Gaussian $`\exp(-a|\eta|^2/12)`$. Include $`\prod_{u<v}(\eta_u-\eta_v)^{a_u a_v/3}`$ and the electronic Laughlin polynomial of exponent three with the electron Gaussians. Branch choices only change phases. Choose the common scalar for total strength six so that two strength-three probes at $`A,B`$ give a vector $`V(A,B)`$ of squared norm $`\rho_2(A,B)`$, the ordered pair density of the normalized $`(N+2)`$-electron Laughlin state. Explicitly this is the normalized electron wavefunction with two arguments fixed, multiplied by $`\sqrt{(N+2)(N+1)}`$. The electron insertion is an algebraic device. All holes used for the comparison have strength one or two.

For any split into two clusters each of total strength three, write $`I`$ for the product of **within-cluster** pair factors. The norm of the block $`\Psi`$ satisfies

```math
\|\Psi\|^2\le |I|^2\prod_{u\in A,v\in B}\rho_2(\eta_u,\eta_v)^{a_u a_v/9}\le |I|^2(2\pi)^{-2}.\tag{1}
```

Here $`A,B`$ in a membership condition denote clusters. In fact after removing $`|I|^2`$, the squared integrand is the weighted geometric mean of the squared integrands for two electron insertions, with weights $`a_u a_v/9`$ summing to one. This holds for every electron factor, intercluster factor and Gaussian. Integrate by Hölder. The density bound follows from the fermionic annihilation operator at a point in the lowest Landau level having norm at most $`(2\pi)^{-1/2}`$: the squared evaluation norm is the diagonal projection kernel $`1/(2\pi)`$ by summing the normalized Gaussian monomials. Apply two annihilations.

## Swapping the splittings

Take $`R=|A-B|>10d`$ and $`\omega=e^{2\pi i/3}`$. The first configuration has
* at $`A`$, strengths $`(1,2)`$ at offsets $`(2z,-z)`$,
* at $`B`$, strengths $`(1,1,1)`$ at offsets $`(z,\omega z,\omega^2 z)`$.

The second configuration interchanges the two splitting patterns, with independent parameter $`w`$. Take $`|z|=|w|=d\ge1`$. All separations within each list exceed $`d`$. Its unique strength-two hole must travel at least $`R-2d`$ between lists, regardless of the other matches.

Divide the first block by its internal factor $`I(z)`$ and remove the relative Gaussian by multiplying by $`\exp(3|z|^2/4)`$. The weighted offsets sum to zero in each cluster and the total weighted square displacement is $`9|z|^2`$, giving precisely this correction. The resulting vector $`U(z)`$ extends holomorphically through zero inside a neighborhood of the closed disk: internal powers were removed and cross factors have no zeros there. Likewise obtain $`W(w)`$. At the origins both vectors equal $`V(A,B)`$ up to phases, since all electron powers add and the total cross exponent is three.

By independent circle averages the mean of $`\langle U(z),W(w)\rangle`$ equals the inner product at the origins. Some angle pair therefore has modulus at least $`\rho_2(A,B)`$. Restoring factors yields

```math
|\langle\Psi_1,\Psi_2\rangle|\ge |I|^2 e^{-3d^2/2}\rho_2(A,B),\qquad |I|=(3d)^{2/3}\sqrt3 d.\tag{2}
```

Dividing by both norms using (1) gives the unit-vector lower bound $`(2\pi)^2 e^{-3d^2/2}\rho_2(A,B)`$. In particular for unit vectors the polynomial prefactor in (2) is dropped. A coordinate-independent bulk normalization to unit norm at a fixed well-separated reference retains the lower bound (2) up to a positive constant by (1) at that reference.

## Bulk quantifiers

There are arbitrarily distant bulk pairs with $`\rho_2`$ bounded below by a positive constant. Indeed in a homogeneous bulk of density $`\rho>0`$, the expected number of ordered distinct pairs in a disk of area $`S`$ is at least $`\rho^2 S^2-\rho S`$ by nonnegative number variance. Pairs at distance at most $`R_0`$ contribute at most $`S\pi R_0^2/(2\pi)^2`$. First fix any $`R_0`$, then take a sufficiently large disk in the bulk. The same proof works before the limit using mean density at least $`\rho/2`$ in that disk and arbitrarily large systems. This uses the positive filling hypothesis, not a quantitative decay estimate. One can therefore take $`R_0`$ arbitrarily large for each fixed large $`d`$, or let $`d`$ itself grow with $`R_0/d\to\infty`$.

These finite-volume estimates suffice against a system-size uniform assertion. For limits taken first the circle argument also passes to a bulk kernel when it exists: with centers and radius fixed, (1) bounds the divided overlap uniformly on the circles, so its double integral converges by dominated convergence in the holomorphic gauge. Equivalently take convergent subsequences on compact disks by the same local bound, with the origin phases aligned. The density estimate applies to the bulk pair function.

Thus the obstruction is to decay in $`r`$ alone. Even exponentially screened diagonal norms do not remove it. The residual overlap can be very small as $`d`$ grows, so this argument leaves room for the approximate reproduction property formulated with an error in $`d`$.

## Context and sources

Section X of Bonderson, Gurarie and Nayak motivates the question. I address the card's specific bottleneck distance between individual charges. In the example the net charge in each of two distant clusters agrees exactly, so this does not contradict a confinement estimate based on uncompensated charge in each region.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6798) · [arXiv 1008.5194](https://arxiv.org/abs/1008.5194)
