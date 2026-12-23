# PC-13971 | Full symmetric monodromy for almost all parallel expansions of any connected matroid

**Theorem.** Fix any connected matroid $M$ of positive rank $r$ on $m$ elements. Write $M[a]$ for the matroid obtained by replacing each element $i$ by a parallel class of $a_i\ge1$ copies (parallelism already present is retained). There is a finite list of nonzero integer vectors $b$, depending only on $M$, such that

$$
 b\cdot a\ne0\quad\text{for every vector on the list}
 \quad\Longrightarrow\quad
 {\rm Gal}(T_{M[a]}(x,y)/K(y))=S_r
$$

for **every** characteristic-zero field $K$. No primitivity assumption on $a$ is needed. In particular the fraction possibly exceptional is $O_M(1/N)$ for uniformly chosen multiplicities in $[1,N]^m$, and also among positive compositions of total size $N$ for fixed $m\ge2$.

This is a density result for actual ordinary Tutte polynomials, including uniform-bond random-cluster models on graphs with parallel edges. It is relative to each fixed skeleton and counts multiplicity vectors. The diagonal vector $(1,\ldots,1)$ could lie in the exceptional union. Thus it leaves the general conjecture in [Goodall, Jouve and Sereni, Conjecture 1.1 and §4](https://arxiv.org/abs/2510.05658) open.

## From independent weights to one variable

Rank one is immediate. Otherwise there are no loops. In coordinates $z_i$ on the complex torus put

$$
 P(q,z)=\sum_{A\subseteq E}q^{r-r(A)}\prod_{i\in A}(z_i-1).
$$

This polynomial is monic in $q$. Summing all nonempty subsets of the copies at each used element gives the identity

$$
 (y-1)^r T_{M[a]}(x,y)
 =P((x-1)(y-1),(y^{a_i})_i).
$$

The affine change of root coordinate is invertible over the function field. By [Bohn, Cameron and Müller, Theorem 1](https://arxiv.org/pdf/1006.3869), the splitting field $L$ of $P$ over $F=\mathbb C(z_1,\ldots,z_m)$ has group $S_r$. Write $\Delta(z)$ for the discriminant in $q$.

## The power pullbacks

For each $i$ the valuation of $\Delta$ at $z_i=0$ is **zero**. Indeed choose a basis containing $i$ and set all nonbasis $z_j=1$. Then $P=\prod_{j\text{ in basis}}(q+z_j-1)$, separable at $z_i=0$ for generic remaining basis values.

For any positive integer $k$, adjoining all $z_i^{1/k}$ gives an abelian Galois extension of $F$. A nontrivial intersection with $L$ would give an abelian quotient of $S_r$, necessarily the sign quotient since transpositions are conjugate and generate. The sign field is $F(\sqrt{\Delta})$. For odd $k$ there is no quadratic subextension, and for even $k$ each quadratic subextension adjoins the square root of a product of a nonempty subset of the $z_i$, by the characters of $(\mathbb Z/k)^m$. Such a square class has odd valuation at some coordinate, which is impossible here. Thus the group remains $S_r$ after every coordinatewise power pullback.

To implement the cover without losing degree in specialization, take $W$ over the torus to parametrize **ordered** roots. Equate $P(q,z)$ with $\prod_{j=1}^r(q-u_j)$ coefficient by coefficient. Its algebra is free of rank $r!$ over the Laurent ring by successively adjoining a root of a monic polynomial, dividing out its linear factor and repeating. The generic algebra is a field because $S_r$ is transitive on all orderings. Injectivity into the generic algebra by freeness makes the entire algebra a domain. The same proof works after every power pullback $[k]$, by the preceding paragraph.

## Restriction and the common-divisor issue

Apply [Fuchs, Mantova and Zannier, Theorem 1.5](https://arxiv.org/pdf/1412.4548) twice, to $W$ and to $[2]^*W$ over the torus. These are finite dominant maps of degree $r!$, and their $[r!]$ pullbacks are irreducible by the result for $k=r!$ and $2r!$. We may take the excluded subvariety empty. Outside a finite union of proper algebraic subgroups, the inverse image of any connected subtorus not contained in that union is irreducible for both maps. Containment of a one-parameter subgroup in any one such proper subgroup implies $b\cdot a=0$ for some fixed nonzero integer character $b$ annihilating that subgroup. Also exclude the finitely many hyperplanes $(u-v)\cdot a=0$ for distinct exponent vectors in the support of $\Delta$. This ensures nonzero specialized discriminant.

First take a primitive vector $a'$. The map $z_i=t^{a'_i}$ identifies the parameter torus with its image by Bézout. Off the listed hyperplanes the two restricted ordered-root algebras are generically reduced by separability and irreducible by the theorem. They have full rank by freeness. Hence both $P(q,t^{a'})$ and $P(q,t^{2a'})$ have group $S_r$ over $\mathbb C(t)$, since transitivity on orderings requires all $r!$ permutations.

Now put $a=g a'$ with $a'$ primitive. The exceptional tests are homogeneous. The change from $a'$ to $a$ is the cyclic extension $\mathbb C(t)\subset\mathbb C(t^{1/g})$. Any group drop would again require intersection in the quadratic sign field. This would force $g$ even and the sign field equal to $\mathbb C(\sqrt t)$, the unique quadratic subextension. The conclusion for $2a'$ already rules this out. This second use of toric Bertini is important because image irreducibility alone for a primitive parametrization does not justify arbitrary covers of the parameter.

Finally, the ordered-root algebra over $\overline{\mathbb Q}(y)$ is a field since it is one after extension to $\mathbb C(y)$. Its variety over the algebraically closed constant field is geometrically integral (one may invert the discriminant). Hence the geometric group remains full over any algebraically closed characteristic-zero constant field. The arithmetic group over $K(y)$ contains this group and acts on the same $r$ roots. This proves the claim.

A single proper hyperplane contains at most $N^{m-1}$ vectors of the box by fixing all but one coordinate. On a positive fixed-sum slice it either misses the slice or fixes two coordinates once the other $m-2$ are given. There are $\binom{N-1}{m-1}$ vectors on that slice, proving both stated proportions.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
