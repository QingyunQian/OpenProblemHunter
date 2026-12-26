# A reduction through the full frame bundle

Both existence questions have a positive answer, even for all smooth Lorentzian metrics on $`\mathbb R^4`$ at once. We use ordinary Borel definability. The two groups we obtain are a countable discrete group $`\Gamma`$ and $`U(C^*_r\Gamma)`$ with its norm topology. The construction gives the orbit criterion in the question. It makes no assertion that a particular prescribed Lie group works.

## Two positive metrics encoding a spacetime

Use the full linear frame bundle. Its two connected components $`P_\pm`$ are fixed open subsets of $`\mathbb R^{20}`$ with coordinates $`(x,E)`$, where the columns of $`E`$ are a frame with the specified determinant sign. Write $`\pi`$ for projection. For a given Lorentz metric $`g`$, on each component form


```math
\theta=E^{-1}dx,\quad \omega=E^{-1}(dE+\Gamma_g(dx)E),\quad
h=|\theta|^2+|\omega|^2,\quad B=\pi^*g,
```


using the Levi-Civita connection matrix, and ordinary sums of squares of real entries. The first two forms together give a coframe. In particular $`h`$ is positive definite. They are natural under the frame lift $`(x,E)\mapsto(f(x),Df_x E)`$ of any spacetime isometry by the transformation law for the covariant derivative of a frame. This lift can interchange the components.

Add the smooth Riemannian metric


```math
k=h+A,\qquad A=\frac{B}{2\sqrt{1+|B|_h^2}}.
```


Here $`|\cdot|_h`$ is the Hilbert-Schmidt norm. We have $`h/2\le k\le 3h/2`$, and can recover $`B=2A/\sqrt{1-4|A|_h^2}`$.

A simultaneous Riemannian isometry of even one such component onto a component for another input therefore preserves $`B`$. The radical of $`B`$ is precisely the vertical tangent distribution. Its connected leaves are entire fibers on the component since both determinant-sign parts of the general linear group are connected. The isometry and its inverse descend to mutually inverse smooth maps on the base by evaluation on smooth sections. The descended diffeomorphism preserves the Lorentz metric because pullback by a surjective submersion is injective on tensors. Thus the unordered pair of component isomorphism classes completely determines the spacetime.

## Completeness and Borel coding

We need Polish metric structures in a fixed countable language. Neither geodesic completeness of the spacetime nor completeness of $`h`$ is assumed. Let $`d`$ and $`d_k`$ be the intrinsic distances of $`h`$ and $`k`$. Put


```math
r(p)=\sup\{a\in(0,1]\mid B_d(p,a)\text{ is relatively compact}\}.
```


This is positive, intrinsic and 1-Lipschitz, by local compactness and inclusion of balls. For any fixed compact exhaustion $`K_i`$ by nested sets with interiors covering the component it equals $`\min(1,\sup_i d(p,P\setminus K_i))`$. Use the length distance $`D`$ with line element $`ds_h/r`$. It gives the original topology by local comparison and satisfies


```math
D(p,q)\ge d(p,q),\qquad
D(p,q)\ge |\log r(p)-\log r(q)|.
```


The second inequality follows by integrating along piecewise smooth paths. On a $`D`$-Cauchy sequence $`r`$ is bounded below by a positive number $`b`$. A tail lies in a $`d`$-ball of radius $`b/2`$ about one of its members and hence has a convergent subsequence. This proves completeness.

Take as bounded metric $`\delta=\min(D,1)`$ and add the predicates $`\min(d,1)`$ and $`\min(d_k,1)`$. Both have fixed uniform continuity moduli from $`d\le D`$ and $`d_k\le\sqrt{3/2}\,d`$. Isomorphisms preserve the two original Riemannian distances locally and are smooth simultaneous isometries. Indeed, squared distances to nearby points with independent initial logarithm vectors are local smooth coordinates in normal neighborhoods. Choose such coordinates in the target with centers sufficiently close to have smooth pulled-back squared distances in the source, and apply the same argument to the inverse. Infinitesimal distances then recover the two quadratic forms. Conversely simultaneous isometries preserve the entire construction.

For Borel dependence take the rational points in each fixed open component, in a fixed enumeration. Matrix inversion and evaluation of $`g`$ and its derivatives are Borel in the specified topology. All distances at these points are Borel. For $`d,d_k`$ use the infimum of lengths of polygonal paths with rational vertices lying in the component, with integrals given by Riemann sums. The compact-exhaustion formula computes $`r`$ at rational points by countable operations since complements of the compact sets are open. The same polygonal procedure works for $`D`$, with rational subdivision points to evaluate $`r`$. The infima are the true distances by approximation of piecewise smooth paths on compact subarcs, using continuity and local uniform positivity of the line elements. The arrays on the dense sequence consequently give Borel codes of the completed structures.

## Reduction to countable classes

Use Hallbäck, Malicki and Tsankov, [Corollary 7.5 and Section 7](https://arxiv.org/pdf/2109.08559). Isomorphism on the separable models of an infinitary continuous theory with pseudo-connected underlying spaces is essentially countable. To make the ambient class explicit, all our structures satisfy a single such theory.

Indeed, every open $`\delta`$-ball of radius $`1/4`$ is relatively compact. On any path from $`p`$ with $`D`$-length below $`1/4`$, the $`h`$-length is at most $`r(p)(e^{1/4}-1)`$ by the log estimate along the path. This is strictly below $`r(p)/2`$. Also any two points can be joined by finite chains with steps below $`1/8`$, by path connectivity. These properties can be enforced by countably many sentences. With $`a\dotminus b=\max(0,a-b)`$ use, for each positive rational $`\epsilon`$,


```math
\sup_x\inf_{n\ge1}\inf_{y_1,\dots,y_n}\sup_z
\min\left(1/4\dotminus\delta(x,z),
(\min_{i\le n}\delta(z,y_i))\dotminus\epsilon\right)=0.
```


For any radius strictly below $`1/4`$ this supplies finite $`2\epsilon`$-nets, taking the approximation error smaller than both $`\epsilon`$ and the margin to $`1/4`$. Completeness gives compact closed balls of all those radii. Add


```math
\sup_{x,y}\inf_{n\ge1}\inf_{z_1,\ldots,z_{n-1}}
\max_{i<n} \delta(z_i,z_{i+1})=0,\qquad z_0=x,\quad z_n=y.
```


The countable infima have uniform moduli in the free variables. The chain sentence holds for our path-connected manifolds and guarantees pseudo-connectivity in every model by the compact-ball bound. Thus there is no need to assume that the image of the spacetime coding is Borel.

Reduce both component codes by this theorem to a countable Borel equivalence relation $`E`$ on a standard Borel space $`Y`$. On $`Y^2`$ take coordinatewise $`E`$ up to permutation. This is Borel with countable classes. By the frame argument it receives a Borel reduction of the original equivalence relation, including orientation reversals.

## Continuous target actions

By [Feldman–Moore, Theorem 10.4 in Marker’s notes](https://homepages.math.uic.edu/~marker/math512/dst.pdf) the last countable relation is generated by a Borel action of a countable group $`\Gamma`$. Give it the discrete topology. For a Borel injection $`j:Y^2\to 2^{\mathbb N}`$, map $`y`$ to


```math
x_y(\gamma)=j(\gamma^{-1}y).
```


Such an injection comes from a countable separating family. Evaluation at the identity and equivariance show that the continuous left shift on $`(2^{\mathbb N})^\Gamma`$ gives exactly the required orbit test. This proves (a).

For (b) let $`G=U(C_r^*\Gamma)`$ in the left regular representation. This is a closed group in a separable unital Banach algebra with bi-invariant norm distance on the group. The regular unitaries $`H=\{\lambda_\gamma\}`$ are mutually at distance at least $`\sqrt 2`$, by testing on the unit vector at the identity. Use the action of $`G`$ by left translation on sequences of $`[0,1]`$-valued 1-Lipschitz functions on $`G`$. Pointwise values on a fixed countable dense set identify the space with a closed subset of a countable cube by unique extension. The action is jointly continuous by the common Lipschitz bound.

For a shift configuration $`x`$ take the sequence of distance functions truncated at 1, first to $`H`$ and then to each set


```math
H_i(x)=\{\lambda_\gamma:x(\gamma)_i=1\}.
```


Use constant 1 for the empty set. This coding is Borel by countable infima. Left translations carry zero sets to their translates. The first zero set forces any matching translation to belong to $`H`$ and the others recover all bits with precisely the corresponding shift. Conversely every shift is implemented by such a translation. Composition proves (b).

Both constructions restrict to the vacuum family. Richness remains compatible with this result because a countable orbit relation can itself fail to admit complete Borel invariants valued in equality.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
