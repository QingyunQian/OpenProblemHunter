# Independent quadratic homoclinic bifurcations in every multidegree

**Answer.** Yes. Write $`\ell`$ for the number of factors, $`d_i\ge2`$ for their degrees, $`d=\prod_i d_i`$, and take the full ordered monic centered coefficient family

```math
x_i=P_i(x_{i-1})+a_i x_{i-2},\qquad
 P_i(X)=X^{d_i}+\sum_{j=0}^{d_i-2} c_{ij}X^j .
```

One step of the map in the question is a full block of $`\ell`$ steps here. The parameters have complex dimension $`m=\sum_i d_i`$ and $`J=\prod_i(-a_i)`$ is the Jacobian. We work with $`0<|J|<d^{-2}`$. Near every bifurcation there are $`m`$ quadratic tangencies on distinct homoclinic orbits with linearly independent defining differentials. The normalization is the one in Cantat and Dujardin [CD, Section 1]. All arguments are in coefficient coordinates.

A key point is that along a positive-dimensional intersection of tangency hypersurfaces we can **change the saddle**. We first give a generic algebraic result that works uniformly for such intersections, even when the individual factor Jacobians vary.

## 1. Large sets of periodic marks

Fix a large integer $`n`$. The cyclic equations for fixed points of the $`n`$th iterate have $`n\ell`$ variables, with subscripts read modulo $`n\ell`$. They are finite over the coefficients even on allowing $`a_i=0`$. Indeed each $`x_{i-1}^{d_i}`$ reduces to terms of strictly smaller total degree. Thus the quotient is spanned over the base by the $`d^n`$ monomials with individual exponents below the respective bounds. At the monomial parameter $`o`$ where all $`a_i,c_{ij}`$ are zero there are exactly $`d^n`$ simple solutions. With $`x_0=\zeta`$ the equations reduce to $`\zeta^{d^n}=\zeta`$ and successive powers. At each nonzero solution the multipliers of the $`n`$th iterate are $`d^n,0`$.

We will use a Zariski open set on which the $`d^n`$ solutions are simple, their two eigenvalues are distinct and $`J\ne0`$. Here are details justifying genericity also for the eigenvalues. The simple solutions continue around $`o`$, so the generic degree is $`d^n`$. For distinct eigenvalues at the zero solution one can keep $`a_i=0`$ and perturb by constant terms to prescribe a small nonzero periodic sequence of length $`\ell`$, using $`c_{i0}=x_i-x_{i-1}^{d_i}`$. Its return then has nonzero trace and zero determinant, with the other solutions still simple and their eigenvalues distinct. Perturbing into $`J\ne0`$ preserves simplicity and separation. The exceptional conditions are algebraic by finiteness. Over a smaller nonempty Zariski open, ordered lists of a fixed number of different solutions with both eigenvalues ordered form a finite étale cover. Every connected component covers the base.

**Differentials at $`o`$.** For each $`\zeta^{d^n-1}=1`$ let $`\lambda_\zeta`$ denote the eigenvalue branch that equals $`d^n`$ there. Define $`D_i=d_1\cdots d_i`$ with $`D_0=1`$. At $`o`$ the logarithmic derivatives with respect to individual coefficients are sums of the form

```math
b\sum_{t=0}^{n-1}\zeta^{-q d^t}
```

with the following pairs $`(b,q)`$,

```math
\begin{array}{c|c|c}
 &b&q\\ \hline
 c_{ij}& j/d_i-1 &(d_i-j)D_{i-1}\\
 a_i,\ i\ge2 &1/(d_{i-1}d_i)-1&D_i-D_{i-2}\\
 a_1 &1/(d_\ell d_1)-1&d d_1-D_{\ell-1}.
 \end{array} \tag{1}
```

To verify this, follow a tangent eigenvector for the nonzero branch around the cycle in coordinates $`v_i=\delta x_i/x_i`$, where $`\delta`$ means tangent variation in phase space. At $`o`$ we have $`v_i=d_i v_{i-1}`$ everywhere. For nearby parameters extend the tangent sequence with its Floquet multiplier across the ends. The product of the successive ratios $`v_i/v_{i-1}`$ is $`\lambda_\zeta`$. Exactly,

```math
\frac{v_i}{d_i v_{i-1}}
 =1+\sum_j (j/d_i-1)c_{ij}\frac{x_{i-1}^j}{x_i}
 +a_i\frac{x_{i-2}}{x_i}
 \left(\frac{v_{i-2}}{d_i v_{i-1}}-1\right).
```

Consequently the first differentials need only the unperturbed coordinates on the right. For $`a_1`$ use the previous block's starting coordinate to obtain the last frequency in (1). The sum is cyclic, so this shift does not matter.

The $`q`$'s are distinct modulo multiplication by powers of $`d`$. The frequencies of the coefficients at stage $`i`$ lie in $`(D_{i-1},D_i]`$ and are divisible by $`D_{i-1}`$. The extra frequency for $`i\ge2`$ is in this interval and is not divisible by $`D_{i-1}`$. Replace $`q=d`$ by $`1`$ by cyclicity. The wraparound frequency is larger than $`d`$ and not divisible by $`d`$. This proves the assertion, also for one factor.

## 2. A real rank obstruction

There is an $`\epsilon>0`$ depending only on the multidegree such that for all sufficiently large $`n`$, on **every** subset of the nonzero marks omitting at most an $`\epsilon`$ fraction, the map

```math
V\in\mathbb C^m\longmapsto
 \left(\operatorname{Im}\, d\log\lambda_\zeta(o)[V]\right)_\zeta
 \tag{2}
```

is injective over the reals.

Here is a proof with the necessary uniformity. Write $`Z=\sum_q B_q\sum_{t<n}\zeta^{-q d^t}`$ and normalize $`\sum_q |B_q|^2=1`$. Use uniform measure on the $`(d^n-1)`$st roots. For large $`n`$,

```math
\mathbb E|Z|^2=n,\qquad \mathbb E Z^2=0,\qquad \mathbb E|Z|^4\le C n^2 .
```

For either quadratic moment, a two-term congruence can be rotated by multiplying by a power of $`d`$ modulo $`d^n-1`$ so that the exponents lie between $`0`$ and $`n/2`$. The congruence is then ordinary equality with signs. Only identical frequencies and indices with opposite signs can cancel. For the fourth moment it suffices by the triangle inequality in $`L^4`$ to take one $`q`$. Rotate across the largest cyclic gap among the four indices, putting all in $`[0,3n/4]`$. Again the signed congruence is an equality. The identity $`d^a+d^b=d^c+d^e`$ forces equality of the two unordered pairs, by base-$`d`$ expansion, including the single carry when $`d=2`$ and two indices coincide. Undoing rotation preserves equality of pairs. This gives at most $`2n^2`$ quadruples for each single frequency. Constants are uniform because the list is fixed.

Now $`\mathbb E(\operatorname{Im} Z)^2=n/2`$, and the deleted part contributes at most $`C^{1/2}\sqrt{\epsilon}\, n`$ by Cauchy–Schwarz. Choose $`\epsilon`$ small enough. All $`b`$ in (1) are nonzero, which proves (2). The injectivity is open for these local branches at fixed $`n`$, simultaneously for the finitely many allowed subsets.

## 3. Constant ratios cannot persist on a parameter disk in generic position

For each sufficiently large fixed $`n`$ there is a proper algebraic exceptional set $`E_n`$ in coefficient space with the following property. At a point outside $`E_n`$ choose any $`L\ge(1-\epsilon/2)d^n`$ distinct marked fixed points of the $`n`$th iterate that are saddles. They may include different points of the same cycle. On every nonconstant immersed holomorphic disk through that point, some marked ratio

```math
-\log|u_i|/\log|s_i|
```

is nonconstant as a germ. Here the labels are the expanding and contracting eigenvalues of the $`n`$th iterate. They give the same ratios as prime returns.

For the proof take one irreducible component of the ordered cover in Section 1 and the algebraic map $`\Phi`$ to the torus with coordinates $`J`$ and **both** eigenvalues of each marked point. Its differential has generic complex rank $`m`$. Indeed take a point of the component over coefficients sufficiently near $`o`$. Discard a possible mark approaching the zero solution. For each remaining mark use the eigenvalue approaching $`d^n`$, whichever of the two labels this is. The retained subset meets the bound in (2) for large $`n`$. Thus even the imaginary parts of these logarithmic differentials are jointly injective as a real map. This proves generic rank and also gives a nonempty open region where no nonzero vector projects to purely real logarithmic velocities for all retained coordinates.

Let $`Y`$ be the Zariski closure of the image in the torus. Outside a proper algebraic subset of $`Y`$ there is no line germ

```math
y\exp(z h)\subset Y,\qquad h\in\mathbb R^{1+2L},\quad h_J=1 ,
 \tag{3}
```

where the exponential and multiplication are coordinatewise. To see this, take finite Laurent polynomial generators for the ideal of $`Y`$. For each generator partition its monomials by equal values of the scalar product of their exponents with $`h`$. Vanishing on the line is equivalent to vanishing at $`y`$ of every block sum, by independence of distinct exponentials. There are only finitely many possible systems of partitions. Retain those realized by at least one real $`h`$ with $`h_J=1`$. If the common block equations of any such system held identically on $`Y`$, the same $`h`$ would work at every point. At a point of the open region just constructed, also chosen to map into the smooth locus of $`Y`$, $`d\Phi`$ maps onto the tangent space by the rank and dimension calculation. Lifting the tangent of (3) gives a nonzero vector all of whose logarithmic velocities are real, contradicting (2). Thus each retained system cuts out a proper algebraic subset, proving the claim.

Exclude the rank drop locus and the preimage of these subsets on each cover component. Their projections are contained in proper algebraic subsets by finite dimension and finiteness of the cover. Taking the union over the finitely many components and $`L`$, and including the original exceptional locus, gives $`E_n`$.

Suppose now that on a disk all marked ratios were constant. Since $`u_i s_i=J^n`$ and $`|J|<1`$, each $`\log|u_i|`$ and $`\log|s_i|`$ is a constant real multiple of $`\log|J|`$. Taking local holomorphic logarithms gives the same relations up to imaginary additive constants. If $`J`$ is constant on the disk we contradict rank $`m`$. Otherwise its logarithm has open image even at a critical point of the disk map. The multiplier image then contains a germ (3), again impossible. This proves the assertion.

## 4. Local tools for moving the conditions

A quadratic tangency with positive speed has a holomorphic equation $`T=0`$ with $`dT\ne0`$. Indeed write the difference of the two branches in a common graph coordinate, solve for its unique nearby critical point, and take the critical value. This also shows convergence of the equations and their first derivatives under locally uniform holomorphic approximation of the two graphs in space and parameter.

Here are the local return facts used for the induction. We give the quadratic argument explicitly. In a small chart at a phase of a saddle, take $`x`$ unstable and $`y`$ stable. The period map can be written

```math
(x,y)\mapsto (ux(1+xy A),sy(1+xy B)).
```

After straightening and linearizing the axes, if the normal factors on the opposite axes are $`u a(y),s b(x)`$, replace $`x`$ by $`x\prod_{j\ge0}a(s^j y)`$ and $`y`$ by $`y\prod_{j\ge1} b(u^{-j}x)^{-1}`$. The products of units converge, cancel the normal factors relative to $`u,s`$, and leave both axis parametrizations fixed. Prescribe the last $`x=X`$ and first $`y=Y`$ over $`N`$ local periods. The first $`x`$ and last $`y`$ are

```math
U_N=u^{-N}(X+o(1)),\qquad V_N=s^N(Y+o(1)). \tag{4}
```

Indeed the single-step map from $`(x_{j+1},y_j)`$ to $`(x_j,y_{j+1})`$ is a sup-norm contraction on a small bidisk, with constant $`\rho<1`$ by its diagonal derivative at the origin. Iterating the simultaneous updates with fixed ends produces the unique holomorphic string. Each output coordinate vanishes when the corresponding input coordinate is zero. Hence $`|x_j|\le \rho^{N-j}|X|`$, $`|y_j|\le \rho^j|Y|`$, and the sum of the relative errors is $`O(N\rho^N)`$. This proves (4) with holomorphic uniformity in space and parameters on smaller disks.

Any two distinct saddle cycles have transverse heteroclinic connections both ways, and there are transverse homoclinic returns for a saddle (see [DL], in particular the use of transverse connections in the proof of Theorem A′). For the latter fact one may also compose two transverse connections via (4). Near the saddle, the stable branch of a chosen connecting cycle through $`(\alpha,0)`$ is a graph $`x=L(y)`$, $`\alpha=L(0)\ne0`$. Its pullback by $`N`$ periods is $`x=u^{-N}(\alpha+o(1))`$ by solving $`X=L(V_N(X,Y))`$. Likewise the pushforward of the unstable graph through $`(0,\beta)`$ is $`y=s^N(\beta+o(1))`$, $`\beta\ne0`$. Thus the two branches of a given homoclinic contact can be approximated by those of another saddle in a full parameter neighborhood, using also the fixed finite iterates to the contact. This is the parameter version of the inclination argument. Transversality and (4) ensure uniform domains before taking these iterates.

For clarity we spell out two consequences at a quadratic contact of a saddle $`p`$. Let its finite excursion $`G`$ go from $`(a,0)`$ to $`(0,b)`$, $`ab\ne0`$, in the local chart of $`p`$. At a parameter of contact

```math
G_1(a+t,y)=ct^2+O(t^3)+D y+O(ty)+O(y^2),\quad cD\ne0.
```

When the contact persists on a submanifold choose $`a,b`$ holomorphically there by the critical point equation. The excursion starts and ends at the same chosen phase of the periodic orbit by choosing appropriate initial and final tails.

* **Avoiding an algebraic exceptional set.** At positive speed use coordinates $`(\xi,T)`$ with $`T`$ the critical value for $`G_1(\cdot,0)`$. Replacing the target stable axis by the above pulled-back stable graph of $`p`$ gives critical value $`T-u^{-N}(\alpha+o(1))`$ on $`T=0`$. Indeed the graph error is holomorphic uniformly in the curve coordinate, so the critical point displacement is $`O(|u|^{-N})`$ and its critical value correction beyond evaluation at the old critical point is $`O(|u|^{-2N})`$. The new equations converge with derivatives to $`T`$ on smaller neighborhoods. Thus the new tangency graphs $`T=T_N(\xi)`$ converge to zero on a common base disk and are nowhere zero there for large $`N`$. They cannot all lie in a fixed proper algebraic subset, since on each transverse line their values have infinitely many distinct terms accumulating at zero. They still have positive speed.
* **Adding a contact on a persistence manifold.** Suppose the ratio $`r=-\log|u|/\log|s|`$ varies there. Work along a parameter disk $`\lambda`$ where $`dr(0)\ne0`$. Replace the source axis by the pushed-forward unstable graph of $`p`$ after $`M`$ periods and the target axis by the pulled-back stable graph of $`p`$ after $`N`$ periods. The critical value for their intersection through $`G`$ is

```math
s^M(D\beta+o(1))-u^{-N}(\alpha+o(1)).
```

Indeed the displacement of the critical point is $`O(|s|^M+|u|^{-N})`$ and contributes a second-order error. Choose $`M`$ nearest to $`Nr(0)`$ and a subsequence with $`u(0)^N s(0)^M\to K\ne0`$, possible by boundedness of the moduli above and away from zero. On $`\lambda=z/N`$, multiply the critical value by $`u^N`$. It converges locally uniformly to

```math
D(0)\beta(0)K\exp(Hz)-\alpha(0),
 \qquad H=(\log u)'(0)+r(0)(\log s)'(0)\ne0.
```

Nonvanishing follows by taking the real differential and using $`dr(0)\ne0`$. The limit has a simple zero. The approximants therefore have simple zeros nearby. The second derivative in the curve variable stays nonzero, giving a quadratic tangency with positive speed **along the persistence manifold**. Its orbit is distinct from the primary one since the middle excursion starts near $`(a,0)`$ at nonzero height, and the original orbit meets a small such neighborhood only on the axis. These arguments are the quadratic, positive-speed form of the two-return construction for [PC-8384].

## 5. Starting and iterating

Take any neighborhood of a bifurcation parameter in the stipulated open regime. By [DL, Theorem A′] and [D, Corollary A.2 and the discussion immediately following it] it contains a positive-speed quadratic homoclinic tangency. This uses only the density and quadratic unfolding theorems. For an alternative justification of the nonpersistence input, if a contact persists on a full parameter open set, its saddle ratio cannot be constant there. Indeed for prime period $`b`$ constancy would give $`u=C J^{-\gamma}`$ locally for some $`\gamma>0`$. The eigenvalue of a marked orbit continues along generic coefficient paths by the finite algebraic description of Section 1 for $`n=b`$ (generic separation holds for every $`b`$). Continue from the open set toward $`o`$ avoiding the exceptional set and keeping $`J\ne0`$. The modulus would diverge, impossible since the cyclic solutions are bounded there, as is also clear from the monic recurrences at a largest coordinate. The varying ratio gives a nonpersistent contact by the finite-order version in [PC-8384], to which [D, Corollary A.2] applies. Equivalently one can use directly the stated density of positive-speed contacts in [D, Section 1]. No theorem about interior of the bifurcation locus is needed.

At this positive-speed point take $`n`$ so large that the preceding algebraic arguments apply and there are more than

```math
(1-\epsilon/2)d^n + mn
```

saddle marks at period $`n`$. This is possible by the saddle asymptotics of Bedford, Lyubich and Smillie as recalled in [CD, Section 2.1]. These are counts of points. Shrink the neighborhood so the selected saddle marks persist distinctly. Using the first consequence in Section 4, take a nearby positive-speed quadratic contact outside $`E_n`$. From now on work inside the open complement of $`E_n`$ with the indicated marks continuing.

Suppose $`1\le r<m`$ independent quadratic contacts have been obtained. Their common persistence manifold $`S`$ is smooth of dimension $`m-r`$. Remove all selected marks belonging to their saddle cycles. At most $`rn`$ marks are lost because a represented cycle has period dividing $`n`$. Section 3, applied on a disk in $`S`$, gives a remaining saddle $`q`$ with varying ratio there. Move slightly in $`S`$ so its differential along $`S`$ is nonzero. The previous contacts and rank persist.

Keep the first $`r-1`$ conditions and approximate the two branches of the last contact by branches of $`q`$ as in Section 4. By holomorphic convergence and the implicit function theorem the new $`r`$ equations have smooth intersection $`S'`$ arbitrarily close to $`S`$ in the graph and first derivative sense. Indeed on the first $`r-1`$ conditions the last defining function was a coordinate, and the new critical value converges to it with first derivatives. The $`q`$ ratio thus has nonzero differential along $`S'`$ near the chosen point. The new contact belongs to a saddle different from those of the retained contacts. Those retained remain distinct after shrinking, as can be seen by using disjoint small pieces away from their saddle orbits and uniform convergence of their tails.

Now $`q`$ has a persistent quadratic contact on $`S'`$. The second consequence in Section 4 adds a different quadratic contact of $`q`$, with a differential nonzero on $`T S'`$. Its ambient defining equation exists by quadratic contact, so its differential is independent of the preceding $`r`$. This gives $`r+1`$. All changes can be made inside the chosen open neighborhood. Induction proves the result. The final parameters belong to the bifurcation locus because weak stability forces homoclinic tangencies to persist [D, Appendix, citing DL]. The positive-speed conditions exclude this.

## References

[DL] R. Dujardin and M. Lyubich, [Stability and bifurcations for dissipative polynomial automorphisms of the plane](https://arxiv.org/abs/1305.2898).

[D] R. Dujardin, [Degenerate homoclinic bifurcations in complex dimension 2](https://arxiv.org/abs/2306.08160).

[CD] S. Cantat and R. Dujardin, [Multiplier rigidity for complex Hénon maps](https://arxiv.org/abs/2603.09445).

[PC-8384] Q. Qian, [Local return proof, Section 4](https://github.com/QingyunQian/OpenProblemHunter/blob/abd709f041d00ca3de57680039e964cb71c8e8ab/problems/PC-008384-solution/proof.md).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
