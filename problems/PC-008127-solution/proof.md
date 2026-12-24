# Two periodic wire orbits in every winding class

I prove the conjecture in Section 8.4 of *Wire billiards, the first steps*, with the return-time convention of the question. The wire need not satisfy a twist condition. Neither transversality of every chord nor uniqueness of the successor is used.

The key step is to keep a topologically nontrivial family of polygons **above the largest perimeter on the collision boundary**. A polygon on that boundary can have a tangent passage, so a strict first-order inward derivative at every boundary point should not be assumed.

## Configuration space and the first orbit

Write $`s\in\mathbb R/L\mathbb Z`$ for arclength and $`T=\gamma'`$. More generally allow $`1\le p\le q-1`$. Keep the closed advance space

```math
X=(\mathbb R/L\mathbb Z)\times\{(a_1,\ldots,a_q)\in[0,L]^q:\ \sum a_i=pL\}.
```

The starting parameter is $`s_1`$, and $`s_{i+1}=s_i+a_i`$ modulo $`L`$. Put $`F=\sum_i|\gamma(s_{i+1})-\gamma(s_i)|`$. It is continuous on $`X`$ and smooth on the interior $`X^\circ`$, where the $`q`$ point parameters are local independent coordinates. Embeddedness excludes all other zero lengths. At an interior point put $`e_i=(\gamma(s_{i+1})-\gamma(s_i))/|\gamma(s_{i+1})-\gamma(s_i)|`$. Then

```math
\partial_{s_i}F=(e_{i-1}-e_i)\cdot T(s_i).
```

Thus interior critical points are precisely the desired closed trajectories. In particular, extra intersections of a chord line with the wire are harmless in this correspondence.

Let $`B=\max_{\partial X} F`$. A step of size $`0`$ or $`L`$ is called a collision. For $`q\ge3`$, a boundary maximum has exactly one collision. In fact a point with only collisions has length zero. Positive boundary lengths are possible by using one step zero and the rest equal in $`(0,L)`$ if $`p<q-1`$, or by reversing that example at winding $`q-p`$ otherwise. If at least two collisions and some ordinary step occur, pick a collision immediately followed by an ordinary step $`a`$. For a zero collision replace $`(0,a)`$ by $`(\delta,a-\delta)`$, and for a full-turn collision replace $`(L,a)`$ by $`(L-\delta,a+\delta)`$. There remains another collision. This operation inserts a small detour between two different fixed points. It strictly increases length for all sufficiently small positive $`\delta`$. Indeed the small arc leaving the first point is off the fixed chord line, by its tangent if transverse and by its nonzero second normal derivative otherwise. The strict triangle inequality gives the claim.

The same detour starting at the sole collision proves $`\max_X F>B`$. Thus a global maximum is the first orbit. For $`q=2,p=1`$ one has $`B=0`$ and the same strict gap directly.

## Slide the extra vertex

Take $`q\ge3`$ and a boundary maximum. We can arrange that its collision has advance zero by reversing vertex order if necessary. Reversal replaces the advances by $`L-a_i`$ in reverse order, giving a perimeter-preserving homeomorphism to the space at winding $`q-p`$, smooth on interiors. In this section use $`p`$ for the winding after any such reversal. Deleting the zero advance leaves a $`(q-1)`$-gon with every step in $`(0,L)`$ and total advance $`pL`$. It maximizes perimeter for those data, as an arbitrary competitor could be given a repeated vertex. In particular it is a critical polygon in its own interior.

Insert a vertex on any of the forward wire arcs specified by its steps, splitting that step into two. Its perimeter is at least $`B`$. If equality occurs anywhere **inside** such an arc, the inserted point lies strictly between the two endpoints on their straight segment. The two new unit directions then both equal the original direction. The inserted vertex satisfies the critical equation, and the two adjacent equations do not change. This gives a second critical polygon, since its perimeter is $`B`$ and the global maximum is strictly larger. This argument includes a base polygon with only two vertices.

Hence we need consider only strict increase at every interior insertion. Slide the inserted vertex along the first specified arc, then the next, and so on. At each junction the two copies of the common vertex coincide. Continue by keeping the earlier copy at the junction and moving the later copy along the following arc. This keeps the labels of the $`q`$ slots continuous. In particular it works when the base polygon itself repeats vertices, since slots are distinguished.

We obtain a path at height strictly above $`B`$ except at the junctions. Over one circuit of the base polygon the slots have undergone a cyclic shift (the moving slot passes the role on to its successor at each junction). After $`q`$ circuits it is a closed path in $`X`$. For a precise way of counting, the first moving slot has label $`j`$. At the next junction the moving slot becomes $`j+1`$ modulo $`q`$, and after $`q-1`$ junctions it is $`j-1`$. After $`q(q-1)`$ junctions it returns to $`j`$ with the same base positions and advances. The continuous map

```math
H:X\to\mathbb R/L\mathbb Z,\qquad H=\sum_i s_i
```

has degree $`qp`$ on that path. In each circuit exactly one parameter moves forward at a time, and its advances together sum to $`pL`$. No primality assumption is involved.

## Strict rounding at every junction

Let $`P,\gamma(s),Q`$ be the three consecutive base positions at a junction. We allow $`P=Q`$. In place of the two copies of $`X_0=\gamma(s)`$ take

```math
X_-=\gamma(s-a),\qquad X_+=\gamma(s+b)
```

for small $`a,b\ge0`$. Relative to the incoming and outgoing base advances we subtract $`a`$ and $`b`$ respectively and put the new middle advance equal to $`a+b`$. These are admissible and interior for small $`a+b>0`$. The change of perimeter is

```math
G(a,b)=|X_- -P|+|X_+-X_-|+|Q-X_+|
                    -|X_0-P|-|Q-X_0|.
```

On the nonnegative quadrant the middle length is $`(a+b)`$ times the norm of

```math
\int_0^1 T(s-a+t(a+b))\,dt.
```

This gives a smooth extension across the corner for taking one-sided derivatives. At the corner the derivatives are

```math
G_a=1-T(s)\cdot\frac{X_0-P}{|X_0-P|},\qquad
       G_b=1-T(s)\cdot\frac{Q-X_0}{|Q-X_0|}.
```

Both are nonnegative. If the first is positive it stays positive on a small square. Since $`G(0,b)>0`$ for $`b>0`$ by the insertion condition, and $`G(0,0)=0`$, the entire punctured square has positive gain. Use the other axis if the second is positive.

If both vanish, the oriented segments $`PX_0`$ and $`X_0Q`$ both follow the same tangent. The old broken length is exactly $`|Q-P|`$. The new broken length strictly exceeds this distance since at least one displaced point is off the tangent line, by nonzero curvature. This proves the strict gain also when neither first derivative helps.

Replace the path along the two axes via the origin by $`a+b=\delta`$ between $`(\delta,0)`$ and $`(0,\delta)`$. At the beginning of the loop choose a point away from a junction. For the finitely many modifications use sufficiently small neighborhoods so they do not overlap in path time. They preserve the homotopy in $`X`$ and hence the nonzero degree. The resulting closed path is interior and its minimum perimeter strictly exceeds $`B`$.

## A second critical orbit

For $`q=2`$ use the loop with both advances $`L/2`$ and variable initial point. Embeddedness gives a positive minimum, and $`H`$ on this loop has degree two. In all cases we now have either found a second orbit already or obtained an interior loop of nonzero $`H`$-degree with minimum $`c>B`$.

Suppose there is only one critical orbit up to cyclic labeling. Its finitely many labeled points must comprise the global maxima. There is a superlevel sufficiently close to the maximum contained in disjoint small coordinate balls about them, by compactness. The loop can be taken into this superlevel by the positive gradient flow of $`F`$. Indeed $`\{F\ge c\}`$ is compact and contained in $`X^\circ`$, and the norm of the gradient is bounded below by a positive constant on the compact band from $`c`$ to the chosen level if this band is needed. Since $`dF/dt=|\nabla F|^2`$, a common finite time suffices. The deformed loop belongs to one ball, so its degree under $`H`$ must vanish. This contradicts homotopy invariance.

Reversing back if necessary gives two cyclically distinct trajectories of the specified winding and return time. This argument would even preclude the sole critical set being any finite collection of labeled maximizers. It does not force least period $`q`$ when repetitions are allowed.

The script checks the slot bookkeeping for nonuniform base advances and nonprimitive winding data, as well as an exact tangent-passage example. The proof above covers all smooth embedded wires in the question.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
