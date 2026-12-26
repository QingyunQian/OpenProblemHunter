# A four-color test and a reconnection count for the Majorana phase

Write $`n=n_1`$, $`n'=n'_1`$, $`s=s_1`$. "Primitive" means in $`\mu_8\setminus\mu_4`$. In [Ren et al.](https://arxiv.org/pdf/2310.19058), use the **original** Eq. (95), not the simplified Eq. (80). On the tetrahedron give vertex $`i`$ the color


```math
v_i=(n(0i),n'(0i))\in\mathbb F_2^2,\qquad v_0=0.
```


**The original phase is primitive exactly when the four colors are all different.** This is independent of the base vertex (changing it translates all colors), vertex ordering, arrow signs and choice of extension cocycle, for allowed data. For the projection geometry itself the equivalent test is an odd total number of elementary dimer reconnections in a closed projection sequence. The latter test also applies beyond this tetrahedron prescription. Below I derive both, give an ordered loop formulation, and specify what is invariant under changing the cochain convention.

## 1. Dynamics of the pairing diagram

On $`2m`$ Majoranas let the initial state be a normalized full matching state, a simultaneous eigenstate of its $`m`$ commuting bond operators $`i\gamma_a\gamma_b`$. Include trivial pairs and spectators. Use each elementary projector in the form

```math
\Pi_{ab}^{\sigma}=(1+\sigma i\gamma_a\gamma_b)/2,\qquad \sigma=\pm1 .
```

Omit positive scalar normalizations as in Eqs. (99)–(100). A fixed sign or power of $`i`$ cannot affect primitivity. Apply the word to the ket in time order, including the projection back onto the initial state at the end. Keep repeated occurrences. For nonzero overlap the following **unsigned** rules suffice.

* A single dangling Majorana changes a bond eigenvalue, leaving its endpoints paired.
* A projection onto a current pair costs zero reconnections. A contradictory sign would give zero amplitude.
* If the new bond is $`ab`$ and the current pairs are $`au,bv`$, replace them by $`ab,uv`$ and count one reconnection.

Indeed $`i\gamma_a\gamma_b`$ in the last case anticommutes with a current stabilizer, so it has expectation zero. Projection reduces the norm by exactly $`1/\sqrt2`$. The product of the two old stabilizers is conserved and fixes the eigenvalue on $`uv`$ once the new one on $`ab`$ is fixed. For a change between full matchings, each alternating component of $`2h`$ vertices costs $`h-1`$ reconnections: a new edge splits off one doubled edge and shortens the cycle until the last edge is forced.

Let $`R`$ be the total count and $`t`$ the number of elementary projectors before the final return projection. The overlap $`A`$ before restoring the positive normalizations satisfies

```math
|A|=2^{-R/2},\qquad 2^t A\in\mathbb Z[i].
```

The second assertion follows by expanding the projectors: a Majorana monomial either flips a matching stabilizer, giving zero, or contains complete pairs after reduction, giving a fourth root. Thus the squared norm of the Gaussian integer is $`2^{2t-R}`$. When the norm squared is divisible by four both coordinates are even. Dividing repeatedly by two leaves squared norm one or two according to the parity of $`R`$. The direction is therefore a fourth root for even $`R`$, a primitive eighth root for odd $`R`$. This proof needs no choice of relative phases for intermediate matching states.

## 2. Which odd loops survive the sum?

Here is a static version retaining the signs and the possibility of cancellation. Form the ordered **multigraph** of bond occurrences including one copy of the initial matching from $`|\psi\rangle\langle\psi|`$ in the trace. Let $`c`$ count its components. Put $`d_v`$ equal to the parity of fixed dangling insertions at vertex $`v`$. A choice of terms from the projectors is an edge vector $`x`$. Nonvanishing trace requires and suffices that $`\partial x=d`$, since the full Clifford trace vanishes on every reduced nonidentity monomial. This is ordinary trace on the full Fock space with the rank-one state projector included. Each component must have even total $`d`$. If feasible the choices are $`x_0+Z`$ with $`Z=\ker\partial`$.

Read the selected word from left to right, inserting the two labels of each selected edge in its written order, and keeping the fixed insertions in position. With $`I`$ the inversion count of this list in any fixed vertex order,

```math
q(x)=\sum_e \sigma_e x_e+2I(x)\pmod4,\qquad
A=2^{-t}\sum_{z\in Z} i^{q(x_0+z)}
```

up to a fixed fourth root. This uses $`\gamma_j^2=1`$ after sorting, and trace dimension $`2^m`$ cancels the initial matching denominators. Inversion parity is quadratic over $`\mathbb F_2`$ because each inversion involves at most two selected edges. Set $`h(z)=q(x_0+z)-q(x_0)`$ and

```math
B(z,w)=\tfrac12[h(z+w)-h(z)-h(w)]\pmod2 .
```

The division is of an even residue modulo four. This is a symmetric bilinear form: an odd linear coefficient in $`q`$ contributes the corresponding diagonal term under binary addition, while twice a binary quadratic gives its ordinary polarization. In particular $`B(z,z)=|z|\bmod 2`$. Arrow changes, fixed insertions and the choice of $`x_0`$ change at most the constant and twice-linear terms, so leave $`B`$ unchanged.

On the radical $`h`$ is additive with values 0 or 2. A value 2 cancels the sum by translation. Otherwise $`h`$ descends to the nonsingular quotient of dimension $`\rho=\operatorname{rank}B`$. Split off unit lines while there is a vector of self-pairing one, then split the alternating remainder into symplectic planes by ordinary orthogonal elimination. Each line contributes $`1\pm i`$, each plane contributes $`\pm2`$ by its four-term sum. This is the elementary quadratic Gauss sum behind the Brown invariant (compare [Taylor](https://arxiv.org/abs/2208.06319)). It gives the phase itself when combined with $`i^{q(x_0)}`$ and any fixed prefactor.

In particular a nonzero sum is primitive iff $`\rho`$ is odd. Its magnitude is $`2^{-t+\dim Z-\rho/2}`$. As $`\dim Z=t-m+c`$, comparison with Section 1 gives the exact identity

```math
R=2(m-c)+\rho .
```

A pool without odd cycles gives an alternating form, so cannot give a primitive phase. But odd cycles need not suffice in general. With initial pairs $`01,23`$ take the two inserted projectors on $`12,20`$. The cycle space has one odd generator and no radical. Two disjoint copies have two such generators and a fourth-root product. This last example concerns general projector words and need not itself occur in the specific stacking move.

## 3. Reduction to the decoration alone

For Eq. (95) we can now identify exactly which local color patterns have odd $`R`$ without assembling its large pairing graph. Use the explicit relation (D1)–(D2) of Ren et al. between the two evaluations. Write the increments on $`01,12,23`$ as $`(a,d),(b,e),(c,f)`$ and put $`\tau=s(01)`$. For a phase in turns $`\theta`$ define its parity $`p=8\theta\bmod2`$. Only the $`5/8`$ term of (83) contributes to simplified parity, giving $`p_{\rm simp}=\tau b f`$. A complex-fermion sign as in (78) is immaterial. In bits, $`\smile_1`$ of two degree-one cochains on an edge is their pointwise product. Hence $`16x_2`$ of (D1) on the first face is

```math
X(a,b,d,e)=15ae+2ade+2abe+14adbe .
```

Write $`\oplus`$ for binary addition lifted to a bit. Twice the change of parity, computed modulo four before dividing, is

```math
-X(a,b,d,e)+X(a,b\oplus c,d,e\oplus f)
-X(a\oplus b,c,d\oplus e,f)+(1-2\tau)X(b,c,e,f).
```

This is even. The first monomial of $`X`$ after this operation and division by two contributes $`abf+aef+\tau bf`$ modulo two. The others contribute $`(ae+bd)f`$, $`a(bf+ce)`$ and $`(ae+bd)cf+ad(bf+ce)`$ respectively. Adding simplified parity leaves

```math
\begin{aligned}
p_{\rm raw}
 &= bdf+ace+(ae+bd)cf+ad(bf+ce)\\
 &=(1+a+c)(1+d+f)(ae+bd)
 \quad\text{in the Boolean ring}.
\end{aligned}
```

Thus the first and last vector increments must agree, and the first two must be independent. Equivalently the accumulated colors are $`0,u,u+v,v`$ for a basis $`u,v`$. Conversely four distinct colors sum to zero, forcing equality of the outer increments and then independence. This proves the four-color rule and equates it to both pairing parities for this move. Exactly six of the 64 unrestricted local increment patterns pass. The rows $`010/101`$ in Appendix C examples 1 and 2 pass, while $`001/010`$ in example 3 fails. Global symmetry and admissibility can restrict which rows are available.

## 4. Local primitivity versus the antiunitary obstruction

The raw and simplified stacking factors are **gauge equivalent** by (D1). A pointwise primitive value need not be preserved: the gauge uses sixteenths. For example the first row above is primitive even at $`s=0`$, where the entire simplified rule is fourth-root valued. Conversely $`s(01)=b=f=1`$ gives primitive simplified phase even if the first increment vanishes. These statements are tests on cochain values.

There are two precise global questions. Use additive exponents, with $`\delta_s`$ acting by a sign for antiunitary elements. Write the simplified factor of (78) as $`\exp(2\pi i A/8)`$, so $`p=A\bmod2=s\smile n\smile n'`$ and $`\delta_s p=0`$ modulo two.

1. **Same physical representative class.** Reduction everywhere to fourth roots by a twisted $`U(1)`$ coboundary is possible iff $`[(-1)^p]=0`$ in $`H^3(G_b,U(1)_s)`$. Take fourth powers to see necessity. Conversely a trivializing two-cochain for that fourth power has pointwise fourth roots, whose coboundary effects the reduction. This test agrees for the raw factor because fourth powers of a coboundary are coboundaries.
2. **Same consistency equation alone.** Put $`F=(\delta_s A)/2\bmod4`$, using the injection $`j:\mathbb Z_4^s\to\mathbb Z_8^s`$, $`j(x)=2x`$. Then (112) has a fourth-root solution iff $`[F]=0`$ in $`H^4(G_b,\mathbb Z_4^s)`$: one needs $`\delta_s B=F`$. This is precisely the connecting class of $`p`$ for $`0\to\mathbb Z_4^s\to\mathbb Z_8^s\to\mathbb Z_2\to0`$. Equivalently $`p`$ must lift to an eighth-root **cocycle**, which can then be subtracted from $`A`$. Such subtraction may change the physical class. Adding the complex-fermion sign changes $`F`$ only by a coboundary.

For clarity about the role of symmetry, the reduction of this connecting class modulo two is $`s n n'(n+n')`$ in cohomology (juxtaposition denotes cup product here). Indeed the untwisted half-coboundary modulo two acts as a derivation by lifting a product and applying Leibniz, and sends a degree-one bit cocycle $`x`$ to $`x^2`$ by the carry in binary addition. The twist adds $`s p`$, canceling the $`s^2 n n'`$ term. For **unconstrained** independent degree-one inputs on $`(\mathbb Z_2)^3`$ the polynomial is nonzero in its mod-two polynomial cohomology ring. Thus no fourth-root replacement of this differential works universally on those formal inputs. This is not an example claiming that arbitrary inputs define two allowed phases. In fact (72) imposes $`[s n^2]=[\omega_2 n]`$ and its primed counterpart, killing this particular mod-two test on admissible data. One must use the full criterion, not infer an obstruction for every fixed pair from nonzero $`s`$ alone. A trivial decoration in one layer already disproves that inference.

Hence geometric oddness of the ordered pairing evaluation and necessity of eighth roots in a symmetry-dependent law address different questions. The cochain change explains how the former can be completely independent of $`s`$ while the simplified parity is entirely proportional to it.

[check.py](check.py) tests the decoration identity and compares Jordan–Wigner action with the affine trace sum, radical cancellation, rank and reconnection count on 2,000 small words. No extrapolation from those checks is needed.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
