# Fast escape and a finite-contact obstruction for hidden wandering boundaries

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Let $U$ be as in PC-14989. Write $U_j=f^j(U)$ and $K_j$ for the filled closure of $U_j$ (adjoin all bounded complementary components). Say that a point is hidden if it belongs to $\partial U\cap\operatorname{int}K_0$.

**Results.** A hidden point would imply all the following.

1. The whole compact set $\overline U$ escapes uniformly at least at a shifted maximum-modulus iteration rate. For every sufficiently large $R$ there is $l$ with $\min_{z\in\overline U}|f^{l+n}(z)|\ge M^n(R)$ for every $n\ge0$, where $M(r)=\max_{|z|=r}|f(z)|$ and the exponent means iteration.
2. The function has no finite asymptotic value. In particular oscillating domains and functions with an asymptotic path to a finite value cannot supply counterexamples.
3. For a repelling periodic point $a$ in the filled interior, no closed curve in $\overline U$ of nonzero index about $a$ can run in $U$ except for **finitely many parameter values**. Such periodic points occur arbitrarily near a hidden point. In particular **a locally connected boundary suffices for equality**.

The general non-locally-connected case remains open. A complementary hole alone is insufficient to imply a hidden point. This distinction matters for Lakes of Wada examples.

## Escape on the entire compactum

Each $U_j$ is a bounded Fatou component, with closure $f^j(\overline U)$. Indeed it is relatively closed in the image component by compactness and complete invariance of the Julia set on the boundary. This also gives properness and boundary correspondence. The $U_j$ are simply connected. For a direct argument remove the finitely many critical values of $f^j$ on $\overline U$ from the image domain and their preimages from $U$. A loop in the image avoiding these values lifts closed after finitely many repetitions by finite covering degree. Its index about any point outside the image must therefore vanish by contraction of the repeated lift in $U$. Loops can be perturbed off the finite set, giving simple connectivity by the planar index criterion.

We have $f(K_j)\subset K_{j+1}$. For example, a polynomial bounded by one on $\overline U_{j+1}$ pulls back to a holomorphic function bounded by one on $\overline U_j$ and hence on every filled hole by the maximum principle. Use the one-variable polynomial hull formula. Thus a hidden Julia point maps into $\operatorname{int}K_j$ for every $j$ by openness.

No $U_k$, $k>j$, can meet $K_j$. It misses $\overline U_j$ by disjointness and openness. If it entered a filled hole it would be contained there by connectedness. Then $K_k\subset K_j$ by fullness, and $f^{k-j}(K_j)\subset K_j$. Its iterates and consequently all iterates of $f$ would be bounded on this compact set, contrary to the interior Julia point. This step uses wandering.

By the standard Julia blowing-up property, iterates of a neighborhood of the hidden point inside $K_0$ eventually cover any prescribed large circle missing the possible exceptional point. Thus all late $K_j$ contain its filled disk. The preceding exclusion already gives uniform escape of $\overline U$.

To quantify it, if $K_j$ contains the disk of radius $r$, the component of $\operatorname{int}K_{j+1}$ containing $f(0)$ contains $f(D_r)$. It is simply connected since $K_{j+1}$ is full (each Jordan curve in a component fills within that component). Uniformize by a disk map $g$ centered at $f(0)$. Schwarz's lemma gives $|g^{-1} f|\le1/2$ on $|z|\le r/2$. Koebe growth and the quarter theorem give an inscribed radius about $f(0)$ at least $(M(r/2)-|f(0)|)/8$. For large $t$ this proves
$$
 \overline D_{4t}\subset K_j\quad\Longrightarrow\quad
 \overline D_{4M(t)}\subset K_{j+1},
$$
since $M(2t)/M(t)\to\infty$ by logarithmic convexity and transcendence. Apply the exclusion with $k=j+1$ to obtain assertion 1.

A path tending to infinity must intersect $\partial K_j\subset\overline U_j$ for every sufficiently large $j$, as the hulls contain its starting point and are bounded. The image moduli at these intersections tend uniformly to infinity and the intersections go out along the path. This proves assertion 2.

## Why finitely many boundary contacts cannot seal a hidden region

Use this elementary index bound. A closed curve avoiding a point $b$ runs inside a simply connected domain $V$ missing $b$, except for $k$ parameter values on $\partial V$, also away from $b$. Then its absolute index about $b$ is at most $k$.

Indeed replace small parameter intervals around the exceptions by straight segments in disks missing $b$. The remaining arcs are compactly inside $V$ and can be replaced by polygonal paths there. To justify the count even if the boundary is very rough, take the finite set of exceptional image points and disjoint small disks around the distinct ones. Away from the small parameter intervals the curve stays a positive distance from those centers. Inside each interval truncate the two ends at their **first** meeting with a still smaller concentric circle, approaching from the two ordinary endpoints. The removed middle and its replacement chord lie in the original disk missing $b$. The retained arcs avoid every smaller open disk. Approximate these retained arcs in $V$ outside the smaller disks, keeping their endpoints and allowing small endpoint adjustments along the circles in $V$. Thus there are at most $k$ chords, each inside one of the smaller disks, with no ordinary segment crossing their interiors. For repeated visits to one disk the chords could intersect. Instead pair the same incoming and outgoing endpoints noncrossingly within each disk, pairing cyclically adjacent opposite signs and removing that pair until done. This can split or join loops but preserves their total index because the changes are cycles in disks missing $b$. Resolve transverse crossings of ordinary arcs inside $V$ or decompose them at vertices into simple polygonal cycles. Every cycle entirely in $V$ contributes zero and every other one uses a whole chord and contributes at most one absolutely. This proves the bound, also when $k=0$.

Repelling periodic points are dense in the Julia set. Choose one, $a$, in the filled interior. It is off $\overline U$ by uniform escape. Suppose there is a loop as in assertion 3. Oppositely oriented complementary regions could cause cancellation when applying the argument principle. First reduce to a Jordan cycle enclosing $a$.

The finitely many accessible endpoints admit disjoint small disks about distinct points, missing $a$. Keep terminal access tails entirely in their respective disks. Each tail contains a simple access arc by local connectedness of a continuous path image. For each distinct endpoint and each distinct component of the intersection of $U$ with its disk used by these tails, choose just one such access. Replace all tails in that component by paths to this access followed by the access, connecting in the component. These changes preserve index since they occur inside the disk. Access arcs are disjoint except at common endpoints. The finitely many remaining compact connections can be taken polygonal inside $U$ without changing the index, since $U$ is simply connected. Shorten each access to a common final tail beyond all intersections with these compact connections, joining to it by polygonal paths if needed. Equivalently choose one compact connected polygonal network in $U$ meeting each chosen access, and retain each access only from its **last** point on the network to its endpoint. All intervening paths between these last points may be routed in the network by simple connectivity. This produces a finite embedded graph with the same total index, so a Jordan cycle encloses $a$ and touches $\partial U$ only finitely often.

For this Jordan cycle $\gamma$ the argument principle gives
$$
 |\operatorname{ind}(f^n\circ\gamma,b)|=
 \#\{z\text{ inside }\gamma:f^n(z)=b\}
$$
counting multiplicity, with a fixed nonexceptional $b$ and all large $n$ by uniform escape. The right side tends to infinity. Indeed choose arbitrarily many disjoint disks meeting the perfect Julia set inside the cycle and use blowing up on every disk. The left side is bounded by the fixed contact count, by the index bound applied to $U_n$. This proves assertion 3.

Finally suppose $\partial U$ is locally connected. The Riemann map extends continuously to the closed disk. Compose it with subtraction of $a$ and lift through the exponential to a continuous logarithm there. If two points over the same boundary value have differing logarithms, their connecting chord gives a loop with one boundary contact and nonzero index, impossible by assertion 3. Otherwise the logarithm descends to $\overline U$ by compactness. This too is impossible. A continuous logarithm there extends to a neighborhood by extending its real and imaginary parts and correcting the exponential error by the principal log near one. But every neighborhood of $\overline U$ contains a cycle around $a$ since $a$ lies in a bounded complementary hole. For example cover $\overline U$ by sufficiently fine closed grid squares avoiding $a$ and use the polygonal boundary of the complementary region containing $a$. Its total index is one in absolute value. This contradiction finishes the local-connectivity case.
