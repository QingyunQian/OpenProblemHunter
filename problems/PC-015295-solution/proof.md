# A quadratic-table test for both Bridges–Samperton languages

The [subgroup-chain algorithm](uniform.md) further sharpens the comparison bound at the end of this proof to a linear number in the sizes of the extracted tables. It also counts phases uniformly when the pointed presentation varies.

## Criterion

Use the actual skeletal data in the supplied bases. The two tests below decide the conjunction of the three Cai–Chen conditions, unconditionally as an assertion about those conditions.

1. The simples must fuse by the table of a finite **abelian group** $`A`$, with multiplicity one for the unique output of every pair.
2. Evaluate each of the fixed local diagrams in the given gauge on its admissible labels. Remove determined labels, retaining the independent object labels as variables. For each resulting nonzero table $`f:A^r\to\mathbb C^\times`$ require

```math
D_hD_k f(x)=D_hD_k f(0)\qquad(x,h,k\in A^r),\qquad
D_h f(x)=f(x+h)/f(x).
\tag{1}
```

In other words, every third multiplicative difference is one. Include changes in repeated directions. A scalar is automatic.

This is a test on the presentation, using only finitely many diagrams of bounded size. There is no gauge search. The tables to test are specified below. In particular one should keep the actual normalization of theta nets and of bent vertices. Cancellations between different diagrams in a manifold evaluation need not occur in an arbitrary constraint network.

### Which tables

We use Bridges and Samperton, full version, Section 2 (in particular pp. 5–7 and 11–13). Use its Hom-basis convention, one index for each basis vector. Invalid tuples have weight zero, including invalid multiplicities. The extra symbol for global scalars is separate from the object and multiplicity sorts. The following instructions give independent coordinates. Reversing a dualized orientation replaces its label by its negative.

* For the spherical language, use the face weight $`\Phi^{-1}`$ on $`(a,b,a+b)`$ and each signed tetrahedron $`\Delta^\pm`$ on $`(a,b,c,a+b+c,a+b,b+c)`$, with each basis slot filled by its unique index. Also use the object unary $`d^2`$. The global-dimension weight is a scalar on its singleton.
* For the modular language, take each of $`F^\pm,G^\pm`$ on the two fusion trees with leaves $`a,b,c`$, internal labels $`a+b,b+c`$ and root $`a+b+c`$ (placing the internal labels in their indicated slots). For $`R^\pm`$ and either vertex spin take the two independent inputs, with the third label fixed by fusion. For bubble pop take the two inputs and both output labels equal to their sum. For tadpole trim the internal connecting label is the unit, the two external labels agree, and the loop label and that common external label are free. Include $`d,d^2`$ and the equality tensor restricted to its diagonal. The Gauss normalizations on their singleton are scalars.
* Equivalently, assign a variable to each independent label in the defining diagram, complete all edges by the group law and duality and use the corresponding matrix entry, with the indicated inverse when present. This also works for a convention with the duality graph $`(a,-a)`$ explicitly included.

These are intrinsic scalar computations from the pointed presentation. An associator is the supplied scalar 3-cocycle or its inverse according to direction, a crossing uses the supplied braiding or its inverse, and cups, caps, the pivotal map and basis vectors use their given scalars. Contract the fixed pictures with these rules. For instance, the modular test includes (1) on the associativity coefficients and braiding coefficients themselves. The spherical test uses the closed tetrahedral evaluations and reciprocal face evaluations. It does not require extracting a cocycle representative from an equivalence class.

Here is why the coordinate rule suffices. In the pointed case a tensor product of simples is simple. On compatible edges every change of association, braiding, basis change, bend and evaluation is a nonzero map between one-dimensional multiplicity spaces or an isomorphism between invertible simples. A closed labeled diagram of the stated kind is then a composite of nonzero scalars. In the bubble, the two external labels must both be the product of the two inputs. In the tadpole, the loop forces its outgoing label to be the unit, which in turn forces equality on the through strand. Thus there are no extra zeros on the listed free coordinates. Each support is the graph of homogeneous linear labels over the free ones, with constant auxiliary indices. This description includes the trivial group. A change between additive coordinate systems preserves (1).

## Necessity

For a generated constraint, all but the last free coordinate index rows. Row equivalence means that both rows are nonzero and proportional as complex vectors. The Mal'tsev condition provides a common operation $`m`$ preserving all generated supports and all these row-equivalence relations, with

```math
m(x,y,y)=x,\qquad m(y,y,x)=x.
```

We use the definitions for partial sums of products as in Liu and Meng, Section 2. In particular multiplying two copies on a shared column and summing internal variables are allowed. Projections of preserved **relations** are preserved, by applying $`m`$ to the witnesses.

### The forced group law

In the spherical language project the face support to its object labels, and in the modular language project the braiding support to its object labels. These give the fusion relation $`N_{ab}^c>0`$ up to the order of the inputs. For the face one uses a basis label paired with its dual, giving a nonzero theta normalization on every allowed triple. Equivalently one may project an admissible tetrahedral change of tree, taking the third leaf to be the unit. In the modular case invertibility of the braiding on a nonzero fusion space guarantees some nonzero entry. These are projections of supports, so cancellation is immaterial.

View the relation as rows indexed by $`(a,b)`$ and columns by $`c`$. If two rows share a column they have identical supports. Indeed applying $`m`$ to three corners of a rectangle produces the fourth. Every nonempty row meets a singleton row $`(\mathbf1,c)`$, hence has just one simple output. In particular $`X\otimes X^*`$ is a multiple of the unit and the coefficient is one by rigidity and simplicity. All simples are therefore invertible and fuse with multiplicity one.

The operation restricts to the object sort by projection. Preservation of the group multiplication graph says that $`m:A^3\to A`$ is a homomorphism. Its first and third factor restrictions are the identity by the two Mal'tsev laws. Their images commute, so $`A`$ is abelian. The middle restriction is negation. Consequently on simples

```math
m(u,v,w)=u-v+w.
```


### A row-product lemma

Suppose a generated array $`g(p,y)`$ has row index $`p\in A^r`$ and column $`y\in A`$, all entries there nonzero, and is zero on other columns. Form the generated array

```math
H(p,q,y)=g(p,y)g(q,y)
```

with separate internal variables in the two copies. On object rows, its row-equivalence relation contains zero and is closed under $`u-v+w`$, hence is a subgroup. It contains all diagonal pairs and

```math
((0,d),(d,0))
```

by symmetry of multiplication. Subtract $`((0,d),(0,d))`$ and add $`((p,q),(p,q))`$. Thus

```math
H(p+d,q-d,*)\ \text{is proportional to}\ H(p,q,*).
```

Taking $`q=d`$ and dividing entries shows that

```math
\frac{g(p+d,y)}{g(p,y)}\bigg/\frac{g(p+d,0)}{g(p,0)}
\tag{2}
```

is independent of $`p`$ for each $`d,y`$. The zeros and the shifts here are row indices in a relation. The argument never inserts a pinning constraint.

### Removing the weight of addition

For either language there is a weighted addition graph, obtained from the face or braiding by summing its unique multiplicity labels. Write its nonzero entry as $`a(t,y)`$ at $`(t,y,t+y)`$. The independent-coordinate table $`f`$ of any one of the local diagrams is generated by summing its determined slots. Each allowed input has exactly one extension.

Fix a coordinate $`i`$ and let $`e_i y`$ insert $`y`$ there and zero elsewhere. Generate

```math
g(p,y)=a(p_i,y)f(p+e_i y)
```

by sharing the output of the addition graph with the $`i`$-th input of the table and summing it. Apply (2) to this array and also to the graph summed over its output, with shift $`d_i`$ on its first input. Dividing the resulting **identities** cancels the possibly nonconstant factor from the addition graph. We obtain

```math
D_{e_i y}D_d f(p)\quad\text{independent of }p
```

for every $`i,y,d`$. Decomposing any shift as a sum of single-coordinate shifts and telescoping proves (1). In particular no availability of inverse constraints, unweighted addition or arbitrary pinnings has been assumed.

## Sufficiency

Call a function on a coset quadratic if it is nonvanishing there and satisfies (1) in translated coordinates. After dividing by its value at the origin of these coordinates, it has the form

```math
Q(0)=1,\qquad Q(u+v)=Q(u)Q(v)B(u,v)
```

with $`B`$ a symmetric bicharacter. Indeed $`B(u,v)=D_uD_v Q(0)`$ and splitting either shift gives multiplicativity by (1). Conversely this formula implies (1). All values of $`B`$ have modulus one by finiteness, and then $`|Q|`$ is a positive character of a finite group and hence one.

Before summation, any network either has incompatible sorts and vanishes, or fixes the sort of each used variable. A multiplicity or scalar variable on its singleton causes no choice. The remaining constraints have affine supports in powers of $`A`$, since all determined labels and the copying of variables are linear there. Intersections are empty or cosets. Products and affine pullbacks preserve quadraticity. Thus on its support the weight is a scalar times a quadratic as above. Variables omitted from every constraint contribute unrestricted coordinates or scalar factors and can be removed temporarily.

### Closure under fiber summation

Translate the support to a finite abelian group $`H`$ and use $`Q`$ as above, ignoring the common scalar. Let $`\pi`$ project to retained coordinates, $`E=\ker\pi`$ on $`H`$ and

```math
S(\pi x)=\sum_{e\in E} Q(x+e),\qquad
E^\perp=\{t\in H:B(t,E)=1\},\qquad K=E\cap E^\perp.
```

For $`t\in E^\perp`$,

```math
S(\pi x+\pi t)=Q(t)B(t,x)S(\pi x).
\tag{3}
```

In particular, if $`S(\pi x)\ne0`$, taking $`t\in K`$ forces $`Q(t)B(t,x)=1`$. Two nonzero sums at $`x,x'`$ therefore have $`B(x'-x,K)=1`$. The map $`E\to\widehat E`$ defined by $`B|_{E\times E}`$ has kernel $`K`$. Its image is exactly the characters trivial on $`K`$ by counting, since both have size $`|E|/|K|`$. So there is an $`e\in E`$ with $`x'-x-e\in E^\perp`$. This proves that the support, if nonempty, is a single coset of $`\pi(E^\perp)`$ by (3). The same formula shows that the second difference at shifts $`\pi t,\pi u`$, with $`t,u\in E^\perp`$, equals $`B(t,u)`$ independently of the basepoint. Thus all generated functions on their active sorts have affine support and quadratic weights, including for degenerate pairings.

### Joint purification

In the formulation of Cai and Chen, Block Orthogonality is required **after joint purification** for any finite tuple of generated functions. See [Liu and Meng, Appendix F.2.4, Definitions F.2.2–F.2.3](https://arxiv.org/pdf/2608.14845v2). Here it suffices to check the ordinary complex rows, for a reason specific to these tables.

For every generated function with nonempty support, any ratio of its nonzero values is a root of unity. Indeed, in the normalized quadratic description, if $`u`$ has order $`m`$ then

```math
1=Q(mu)=Q(u)^m B(u,u)^{m(m-1)/2}.
```

The bicharacter values are roots of unity. This argument applies **after** the fiber sums, regardless of their common scalar, and includes functions constant on their support. In any legal common generating set used for purification, two numbers whose ratio is torsion have equal exponent vectors by independence modulo torsion. Replacing the generators by primes thus rescales all nonzero values of each individual function by one common nonzero factor, leaving their ratios unchanged. Clearing denominators is a further common rescaling. Zeros are unchanged, and a zero function needs no argument. Consequently neither the magnitude partition nor proportionality nor vanishing of a block inner product changes under any such simultaneous purification.

### The three conditions directly

For a nonzero generated function write its support as a coset with direction $`L`$ in row and column coordinates. Two nonempty rows are supported on cosets of the same column subgroup

```math
C=\{c:(0,c)\in L\}.
```

They are disjoint or have the same support. All nonzero entries have one common magnitude. For equal supports, the row shift $`d`$ satisfies $`(d,0)\in L`$. As the column varies over the coset the ratio of the two rows is constant times the character $`c\mapsto B((d,0),(0,c))`$, using the bicharacter of the generated weight on $`L`$. A nontrivial character sums to zero. Therefore two overlapping rows are proportional or orthogonal on their single magnitude level. This proves Block Orthogonality.

In the coset of nonzero row indices, proportionality is precisely equality modulo the subgroup

```math
J=\{d:(d,0)\in L,\ B((d,0),(0,C))=1\}.
```

Thus supports and row-equivalence relations are preserved by $`u-v+w`$ on each object coordinate. On the other singleton sorts the Mal'tsev law is automatic. Extend to the entire domain by returning $`w`$ if $`u=v`$ and $`u`$ otherwise whenever the arguments are not all objects. Unused coordinates are unrestricted, so this one operation preserves every required relation. An unused last coordinate gives constant rows and just one nonzero class. The identically zero function has empty relations.

Finally the types of row prefixes are the sets of classes that can complete each prefix. The completions of a feasible prefix form a coset of the fixed subgroup of row directions zero on the prefix. Their images modulo $`J`$ are cosets of a common subgroup, so two types coincide or are disjoint. Unused coordinates do not affect the set of attainable classes. This proves Type Partition and completes the equivalence without an assumption separating complexity classes.

## Recognition cost

The input is a promised valid skeletal presentation with explicit fusion data and exactly encoded algebraic scalars. Test the table criterion first, by scanning the multiplicities and checking inverses and commutativity (associativity can also be checked on triples). Once it passes, no large matrices need be constructed. In the displayed coordinates $`r\le3`$, so testing (1) takes $`O(|A|^9)`$ scalar comparisons over the fixed list of tables, in addition to preprocessing. Cross-multiply the two second differences, using at most eight table entries per equality. Name changes of dual edges and repeated variables do not change the bound.

One can replace the full comparison loop by a much smaller one. Starting with the trivial subgroup, scan $`A`$ and add the next element outside the current subgroup, closing under addition of that element. This uses just the multiplication table. Each strict enlargement at least doubles the size, so at most $`\log_2|A|`$ choices suffice. Insert these generators separately in the $`r`$ coordinates, obtaining a generating list $`G`$ for $`A^r`$.

It suffices to test all $`x`$ and all unordered pairs $`h,k\in G`$, **including the diagonal**. The comparison is

```math
f(x+h+k)f(x)f(h)f(k)=f(x+h)f(x+k)f(h+k)f(0).
```

To prove sufficiency, fix a generator $`h`$. For every $`k\in G`$, translating $`D_hf`$ by $`k`$ multiplies it by a constant independent of $`x`$. Composing translations gives the same assertion for every $`k\in A^r`$, since in a finite group positive sums of generators also give inverses. Now fix such a $`k`$, use symmetry of second differences, and repeat for $`h`$. This proves (1) for all shifts. A failed comparison gives a specific witness $`(x,h,k)`$. The trivial group and arity zero require no comparisons.

The resulting bound is $`O(|A|^3(1+\log |A|)^2)`$ bounded-size scalar comparisons for all tables after the fusion test. No cyclic decomposition or recognition of individual roots of unity is needed. See [quadratic.py](quadratic.py) for the test on the extracted nonzero tables.

For bit complexity, a pointed diagram here has constant size and every intermediate simple and basis index is determined. Each entry under test is a product and quotient of a bounded number of given algebraic scalars (or can be evaluated using a bounded number of field operations). Singleton global sums and their square roots can be skipped entirely, as their weights have no dependence on object variables. Thus even for separately encoded algebraic numbers one comparison involves only constantly many of them. With explicit polynomials and isolating data, the product of their degrees is polynomial in the input length. Successive resultants for the fixed number of operations have polynomial degree and bit size, and isolation or refinement to a root-separation bound distinguishes zero exactly. Equivalently one can do the comparison directly in a supplied explicit common number field. No computation of a field generated by the entire input is required.

This decides membership on the tractable side in polynomial time. The fixed-language polynomial evaluation and hardness conclusions then follow from the Cai–Chen dichotomy. This classification concerns arbitrary contractions in the specified bases. Restricting the networks to those arising from closed manifolds is a different complexity question.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
