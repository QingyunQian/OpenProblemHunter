# PC-14294 · Exponential decay for unrestricted packings in random covers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result

Let $X$ be any fixed closed orientable hyperbolic surface of genus $g\ge2$ and let $M_n$ be its random cover sampled by a uniform homomorphism to $S_n$. No transitivity conditioning is used. Write $P_r$ for the optimal area fraction in embedded disjoint radius-$r$ disks, with tangencies allowed. There are constants $r_0,C,c>0$ depending on $X$ and an absolute $B$ such that, for all $r\ge r_0$ and $n\ge1$,

$$
\Pr\{P_r(M_n)\ge C r e^{-r/3}\}
\le 2\exp\bigl(B\sqrt n-c n r^2 e^{-4r/3}\bigr).
\tag{1}
$$

Thus $\limsup_{n\to\infty}\mathbb E P_r(M_n)\le C r e^{-r/3}$, and the large-radius question for random covers has an affirmative answer even at the level of subsequential limits. In particular, if the fixed-radius limits in the question exist, they tend to zero. Equation (1) also proves convergence to zero in probability for any deterministic $r=r_n\to\infty$ with $r_n\le(3/8)\log n$. Fixed-$r$ convergence and the Weil–Petersson ensemble remain open here.

The key is to find a subsurface with two simultaneous properties. Its orbit supplies exponentially many distinct short loops. Its random monodromy admits a sufficiently strong comparison to independent uniform permutations, including for a nonseparating cut. A first moment bound then applies to packings chosen with full knowledge of the cover.

## 1. A cut retaining many short loops

Cut $X$ along a systolic geodesic of length $\ell$. This geodesic is simple, since a crossing would split it into shorter based loops, at least one essential. In the separating case take the larger-area component $Y$ of the cut, and in the nonseparating case take the whole cut surface. Let $A$ and $L$ be its area and total boundary length. An embedded open disk of radius $\ell/2$ on $X$ gives $\cosh(\ell/2)\le 2g-1$. By Gauss–Bonnet and the two choices of $Y$,

$$
\frac L A\le \frac{\ell}{2\pi(g-1)}
\le \frac{\operatorname{arcosh}(2g-1)}{\pi(g-1)}
\le\frac{\operatorname{arcosh}3}{\pi}<\frac7{12}.
\tag{2}
$$

The third inequality uses concavity of $\operatorname{arcosh}(1+2x)$ for $x>0$ and its zero value at zero.

The universal cover $K$ of $Y$ is a closed convex region in $\mathbb H^2$. Indeed it is a closure of a component cut out by the disjoint full geodesic lifts of the systole, hence an intersection of half-planes. This also identifies $H=\pi_1(Y)$ with a subgroup of $\pi_1(X)$ at an interior base point. The complete quotient $Z=H\backslash\mathbb H^2$ is $Y$ with one funnel attached to each boundary circle. This follows by taking the half-planes outside $K$ modulo their cyclic stabilizers. Funnel coordinates have metric $dt^2+\cosh^2(t)\,du^2$, with $u$ arclength on the boundary.

Choose $o\in\operatorname{int} K$ projecting to that base point. We claim that

$$
b(R)=\#\{h\in H:d(o,ho)\le R\}\ \ge\ c_0 e^{2R/3}
\quad\text{for all sufficiently large }R.
\tag{3}
$$

First, the bottom of the Laplacian on $Z$ is strictly below $2/9$. Test its quadratic form with $v=1$ on $Y$ and $v=e^{-2t/3}$ in each funnel. The form minus $2/9$ times the squared norm equals

$$
-\frac29 A+\frac29 L\int_0^\infty e^{-4t/3}\cosh t\,dt
=\frac29\left(-A+\frac{12}{7}L\right)<0.
$$

This continuous function is in $H^1$ and can be cut off at large $t$ and smoothed with convergence in that norm.

If $\limsup R^{-1}\log b(R)\le 2/3$, then for every $s>2/3$ sufficiently close to $2/3$ the invariant sum
$w(x)=\sum_{h\in H}\exp(-s\,d(x,ho))$
converges locally uniformly, with locally bounded weak gradient. The radial Laplacian gives $-\Delta w\ge s(1-s)w$ weakly, since $\coth t\ge1$ and the boundary flux at each point singularity tends to zero. The inequality descends to $Z$. Testing with $\varphi^2/w$ for smooth compactly supported $\varphi$ gives
$s(1-s)\int\varphi^2\le\int|\nabla\varphi|^2$
by completing a square. The test is justified by local positivity and Lipschitz continuity. Letting $s\downarrow 2/3$ contradicts the strict form inequality.

Finally let $D$ be such that the $H$-orbit of $o$ is $D$-dense in $K$, using compactness of $Y$. Splitting a geodesic inside $K$ at distance $R+D$ or its end if shorter and choosing a nearby orbit point gives
$b(R+S+2D)\le b(R+2D)b(S+2D)$ for $R,S\ge0$. Thus the logarithm of $b(R+2D)$ is subadditive. Writing any large argument as a multiple of a fixed positive argument plus a bounded remainder shows that its limsup slope is bounded by every positive-argument ratio. This proves (3).

## 2. Comparison of monodromies

Let $G=S_n$, $N=n!$ and $p=p(n)$ be its number of conjugacy classes. Write $\mathbb P_0$ for the law assigning independent uniform elements of $G$ to any free basis of $H$. It is uniform on $\operatorname{Hom}(H,G)$, independent of basis. For all events $E$ determined by the restriction to $H$ and $a>0$,

$$
\mathbb P(E)\le p e^a\,\mathbb P_0(E)+p^2 e^{-a}.
\tag{4}
$$

Here $\mathbb P$ is the surface-group law. We give the details to control the cost of its single relator.

The number of surface homomorphisms is at least $N^{2g-1}$. Indeed the finite group character formula gives $N^{2g-1}\sum_\rho(\dim\rho)^{2-2g}$ summed over irreducibles. To see this, the expected representation matrix of one commutator of two independent uniform elements in an irreducible of dimension $d$ is $I/d^2$, by averaging conjugation and then applying matrix coefficient orthogonality. Multiply for $g$ pairs and use the regular character divided by $N$ for the identity indicator. Also, any prescribed commutator value has at most $Np$ realizing pairs. With one element $u$ fixed, the equation prescribes its conjugate, giving at most $|C_G(u)|$ choices, and $\sum_u |C_G(u)|=Np$.

For a separating cut, $Y$ has one boundary and genus $h$, with $1\le h<g$. Use the $h$ standard handle pairs for $H$ and complete the presentation with $g-h$ further pairs. Each assignment extends in at most $N^{2(g-h)-1}p$ ways by the last commutator bound. This gives $\mathbb P(E)\le p\mathbb P_0(E)$.

For a nonseparating cut, $H$ has free generators $g-1$ handle pairs and a boundary loop $u$. Gluing adds a stable letter $v$ with relation
$\prod_{i=1}^{g-1}[a_i,b_i]\,[u,v]=1$
after the usual choice of boundary paths. Equivalently the other boundary is $(\prod_i[a_i,b_i]u)^{-1}$ and is identified with the conjugate of $u^{-1}$. The number of extensions is at most $|C_G(u)|$, yielding the first term of (4) on $|C_G(u)|\le e^a$. To bound the exceptional set, fix only $u$ and allow $v$ and all handles to vary. Reserving one handle pair gives at most $p N^{2g-2}$ assignments for each $u$. Thus its marginal has density at most $p$ relative to uniform, whose mean centralizer size is $p$. Markov's inequality gives the remaining term in (4).

We use $\log p\le B_0\sqrt n$, which follows by bounding the partition generating function at $e^{-1/\sqrt n}$. Its logarithm is $\sum_{k\ge1}1/[k(e^{k/\sqrt n}-1)]\le\sqrt n\sum k^{-2}$, and extracting the coefficient costs another $\sqrt n$ in the logarithm.

## 3. A finite tree and an exact first moment

Use a free basis of $H$ associated to cutting $Y$ to a disk by disjoint properly embedded arcs, chosen off the base point. Such arcs are obtained as the transverse cuts of a disk with bands presentation. Lifts of the disk are compact cells in $K$ indexed by $h\in H$, with dual graph the Cayley tree in this basis. Indeed crossing paired cuts appends the generator or its inverse, with free reduced paths because the surface retracts onto the dual graph in the quotient. Use a right action for path reading on the sheets. The cells are indexed so that the lift of the base point in cell $h$ is $ho$.

For the $b(R)$ vertices of displacement at most $R$, include all tree paths back to the identity. Every cell on such a path intersects or is within distance 1 of the geodesic from $o$ to $ho$. One may perturb that segment within $K$ by less than 1 to cross the cuts transversely, then erase backtracks in the tree. Hence each included vertex has displacement at most $R+1+D_1$, where $D_1$ bounds a cell diameter. Now adjoin the two positive generator neighbors $h s_1,h s_2$ of every original vertex, for two distinct basis elements. This is possible since the rank is at least two. The resulting finite tree $T$ has displacement at most $R+D_2$ for a fixed $D_2$, by the triangle inequality. Its edge counts $t_j$, ignoring sign of the generator, satisfy $t_1,t_2\ge b(R)$, since all these directed positive edges of a given color are distinct even as unoriented edges.

Fix $m$ distinct root sheets, and require the entire forest of $m$ copies of $T$ to have distinct sheet images under the monodromy. With $k=m\sum_j t_j$ and $k_j=mt_j$, the probability under $\mathbb P_0$ is zero if $m+k>n$, and otherwise equals

$$
\frac{(n-m)_k}{\prod_j(n)_{k_j}}
\le \exp\left(-\frac{mk+\sum_{i<j} k_i k_j}{n}\right)
\le \exp\left(-\frac{m^2 b(R)^2}{n}\right).
\tag{5}
$$

Here $(x)_q$ is the falling factorial. An injective labeling of all remaining vertices determines consistent distinct input-output pairs for each generator, because the tree is a subtree of its free Cayley graph. The events for different labelings are disjoint. For the inequality, order the edges in any way. When $l$ edges precede an edge of color $j$, of which $l_j$ have that color, its factor is $(n-m-l)/(n-l_j)\le e^{-(m+l-l_j)/n}$. The sum counts each differently colored pair once.

## 4. From disks to the forest

Every center in the cover is within $D_3=\operatorname{diam} X$ of a point over the base point, by lifting a shortest path in $X$. For $r$ large choose $R=r-D_3-D_2-1$. From the chosen point over the base point lift all the loops for $T$, each represented by a geodesic of length $\le R+D_2$. Their images stay in the interior of the given disk. Two distinct vertices cannot reach the same sheet in this disk, since their concatenation with one path reversed would give a loop inside an embedded disk projecting to a nontrivial element of $\pi_1(X)$. Distinct disks give distinct sheets throughout. Thus $m$ packed disks force the event of (5) for some subset of $m$ roots.

By (3), $b(R)^2\ge c_1 e^{4r/3}$ with $c_1>0$. Put $x=K_0 r e^{-4r/3}$, $m=\lceil nx\rceil$, where $K_0\ge1$ is a sufficiently large fixed constant and $r_0$ makes $x<1$. The event $E$ that some such forest is injective has probability

$$
\mathbb P_0(E)
\le \exp\left[m\left(\log(en/m)-c_1(m/n)e^{4r/3}\right)\right]
\le e^{-c_2 n r^2 e^{-4r/3}}
$$

for $c_2>0$, since $\log(e/x)\le 1+4r/3$ and $c_1 K_0$ can exceed 4. Use (4) with $a=c_2 n r^2 e^{-4r/3}/2$. Off $E$, the packing contains fewer than $nx$ disks, each of area $2\pi(\cosh r-1)\le \pi e^r$, in a cover of area $4\pi n(g-1)$. This proves (1), including the claimed order of limits.

The accompanying verifier checks the finite counting identities and constants with exact arithmetic. The geometric and asymptotic statements follow from the proof.
