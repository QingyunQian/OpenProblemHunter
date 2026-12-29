# Directed incidence tables for the tears-of-the-heart unfolding

## The invariant

For a family $v$ as in PC-14981 let $A$ be a control neighborhood and $S=S^2$. Write $D\subset A\times S$ for the set of points at which the question requires joint continuity, i.e. the equilibria, limit cycles and separatrices. The construction works both for this full set and for the convention restricting those tests to the central fiber, by using the specified set throughout. In particular the full-set version never discards tests on nearby controls. Oriented orbit homeomorphisms in this setting carry the marked sets to each other. Equilibria are singleton orbits, isolated periodic orbits are intrinsic, and the saddle branches are characterized by the local saddle sectors continued along the flow. All equilibria in the specified families are hyperbolic.

Choose a chart of the pointed control germ by an arbitrary homeomorphism from a neighborhood of $0\in\mathbb R^3$. Work in that chart and choose a countable sequence of subsets $U_i\subset A\times S$. The sections $U_i(a)$ may be empty. There are just two basis requirements.

1. At every $a$ the sections are open and form a basis of $S$.
2. Each $U_i$ contains an ordinary product neighborhood of every marked point it contains, i.e. $U_i\cap D\subset\operatorname{int}_{A\times S}U_i$. At each $p\in D$ and for every ordinary product neighborhood $W$ of $p$, some index satisfies
$$
 p\in\operatorname{int}_{A\times S} U_i,\qquad U_i\subset W. \tag{1}
$$

A countable product basis always works. In (1) the interior is crucial. The sets need only be open in the individual fibers elsewhere. Requiring joint openness of all the sets would impose a stronger continuity in this construction.

Use the following subsets of the control chart as the entries of a table. All indices, including finite lists, range over a countable set. Tests involving bars use closure **in the individual sphere** at that parameter.

* $C_{i_1,\ldots,i_s}$ records nonempty intersection of $\overline{U_{i_1}(a)},\ldots,\overline{U_{i_s}(a)}$.
* $B_{ij}$ records $\overline{U_i(a)}\subset U_j(a)$.
* $Z_i$ records that $U_i(a)$ meets an equilibrium.
* $P_{ij\ell}$ records the existence of a positively directed orbit segment from $U_i(a)$ to $U_j(a)$ **entirely inside** $U_\ell(a)$. Use a regular starting point and strictly positive duration.

The last test can use a fixed countable dense set of initial positions and positive rational durations in each field. When there is a witness, the segment is compact in an open set, and its endpoints are in open sets. Continuous dependence and regularity give those countable witnesses. The test does not compare flight times. In particular, when tracing an incoming branch around the loop at $L$ or the two-saddle circuit, the window can forbid a return through a different part of the portrait.

The invariant $\mathcal I(v)$ is the **set of tables** so obtained as the two choices vary, taking the germ of each entire array. Equality of arrays as germs always uses a single common parameter neighborhood for every entry together. Individual entries need not be open. One may encode each $U_i$ by the control subsets on which each member of a fixed countable spherical basis lies in its section. Thus even the presentation choices for phase sets can be expressed by subsets of control space. The answer can be large, since each presentation has countably many bits per parameter and the collection of presentations can be uncountable.

**Classification theorem.** For two unfoldings in the question the following are equivalent.

1. They are moderately topologically equivalent.
2. Their invariants $\mathcal I$ are equal.
3. They have one table germ in common.
4. The table of the first family in its given control coordinates using any one fixed countable product basis occurs in the invariant of the second family.

In (4) one only needs to find a control chart and open sections satisfying the stated incidence and neighborhood tests on the second side. The tests require no linking maps of phase portraits. The proof below reconstructs all such maps from matched tables. The same criterion applies without Diophantine restrictions on the saddle ratios.

## Proof of invariance

Use a moderate equivalence to transport a control chart by its base change and transport each $U_i$ by the total linking bijection $F$. The transported sections form a basis. Every transported set containing a target marked point $F(p)$ contains a product neighborhood there, since its preimage contains a product neighborhood of $p$ and $F^{-1}$ is continuous at $F(p)$. For any desired neighborhood of $F(p)$, its preimage contains a neighborhood of $p$ by continuity at $p$. Inside the latter choose $U_i$ by (1). This proves both parts of the marked basis condition for the transported family.

All entries of the table agree. For $P$ this follows because an oriented compact arc on a trajectory is carried to an oriented arc on the target trajectory. A periodic arc may be continued through full turns. Conversely use the inverse link. Shrinking neighborhoods only restricts the whole table, and the basis requirements persist. This proves (1) implies (2) of the theorem. Nonemptiness and a product basis give (2) implies (4) implies (3).

## Recovering each sphere from the table

Suppose now that one array is shared. By the two charts and one common shrinking regard the control as identical on the two sides. Fix $a$ and omit it from section notation. Write $V_i$ for the target sections. For $x$ in the source put
$$
 K(x)=\bigcap_{i:\,x\in U_i}\overline{V_i}.
$$
Every finite intersection is nonempty by the $C$ entries, and the target sphere is compact. In fact every $y\in K(x)$ satisfies
$$
 x\in U_i\quad\Longleftrightarrow\quad y\in V_i\qquad\text{for all }i. \tag{2}
$$
For the forward implication shrink a basis neighborhood at $x$ to have closure in $U_i$. Its transferred closure lies in $V_i$ by $B$. For the reverse implication take $y\in V_i$ and shrink to $y\in V_j$ with $\overline{V_j}\subset V_i$. If $x\notin U_i$, then $x\notin\overline{U_j}$ by $B$, so some $U_m$ containing $x$ has closure disjoint from $\overline{U_j}$. The corresponding $C_{mj}$ contradicts $y\in\overline{V_m}\cap V_j$.

The basis separates points, so $K(x)$ is a singleton. The symmetric construction is its inverse by (2), and (2) also gives continuity and openness. Denote this recovered homeomorphism by $f_a$. The $Z$ entries identify the closed equilibrium sets, since they tell which basis neighborhoods meet those sets.

## Recovering the directed trajectories

Global reachability by itself would lose the orientation on a cycle. The window index in $P$ resolves this issue, including for arcs that return arbitrarily close to a saddle connection.

At a regular point $x$ take a target flow box around $f_a(x)$. Choose $\ell$ with $f_a(x)\in V_\ell$ and $\overline{V_\ell}$ inside the box. Take a short source flow box about $x$ inside $U_\ell$. For any two successive points $p,q$ in positive order on one of its plaques, with their intervening arc in the box, choose basis neighborhoods $U_i,U_j$ at those points shrinking to them. Then $P_{ij\ell}$ holds. Consequently there are target segments in $V_\ell$ joining points of the corresponding $V_i,V_j$. Their endpoints tend to $f_a(p),f_a(q)$ by (2) and continuity (choose the neighborhoods with diameters tending to zero). In the target box each segment has equal transverse coordinate at its two ends and increasing longitudinal coordinate. These give equality and weak increase in the limit. Injectivity excludes equality of the longitudinal coordinates. Thus every short plaque maps in the correct direction into a plaque.

Concatenating on compact regular orbit segments and applying the same argument to the inverse gives equality of directed orbits. This argument uses no return-map smoothness, estimates on winding numbers or bounds for the number of sparkling connections.

## Joint continuity at the required points

The recovered maps define $F(a,x)=(a,f_a(x))$, and (2) gives $F(U_i)=V_i$ as sets in the products. The preceding step implies that $F$ sends the required marked sets to each other. To check continuity at a marked point $p$, take any neighborhood of $F(p)$. By (1) on the target, find $V_i$ inside it whose interior contains $F(p)$. Then $p\in U_i$. The first clause of the marked basis requirement gives a product neighborhood of $p$ contained in $U_i$. This proves continuity at $p$, and interchanging the two presentations proves inverse continuity at all required points. Undoing the control charts proves moderate equivalence. This proves (3) implies (1) of the theorem and completes the criterion.
