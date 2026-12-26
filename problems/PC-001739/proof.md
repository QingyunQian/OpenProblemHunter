# A rotation lift separates the projective thresholds of GHZ and W

Qingyun Qian · Physics Commons PC-1739

**Theorem.** For all local projective measurements, including all marginals,
\[
 v_c(\mathrm{GHZ}_3)<0.4916<0.4917<v_c(W_3).
\]
The new step on the W side is to enlarge the admissible measurement set at **one site at a time**. Rotating the polyhedron at all three sites independently would change the state. Rotating them together keeps the state fixed. Two sites use the inscribed ball, leaving the third free to exploit the average support of the rotating polyhedron. A small local mixture restores the different orders of correlation.

## 1. Published input and normalization

We use the corrected finite local model of [Designolle et al., arXiv:2302.04721v4, Table III and Appendix E.4(a), especially (E11)](https://arxiv.org/pdf/2302.04721v4). The erratum on p. 5 withdraws the earlier strict comparison. We do not use that comparison. Here is the precise input used from their W calculation.

* Their `SASuSkD` centrally symmetric polyhedron $P$ has 61 antipodal pairs of unit vertices, icosahedral symmetry and shrinking factor $\eta$ reported as $0.9792$. We use only $0.97914\le\eta\le0.97926$ and $\eta B^3\subseteq P$, with $B^3$ the unit ball.
* Write $T_S$ for the pure W correlation multilinear form for the nonempty subset $S$ of parties. The finite model on these vertices realizes
\[
      \nu_2 v_0\,\eta^{3-|S|} T_S,\qquad v_0=0.524,\qquad
      \nu_2 v_0\eta^3\ge0.491051.
\]
Here the powers are the pre-shrinking of the marginal entries in (E11). In simulating a direction by its $\eta$ multiple, exactly $|S|$ factors of $\eta$ come from interpolation. The remaining $3-|S|$ factors must be included before interpolation. We use their reported bound, never the rounded value of $\nu_2$ to reconstruct it.

Equivalently the correlations $v T_S$ are local for measurement vectors in $P/\eta$, where we take $v=0.49105$ by mixing in independent fair outputs. This follows by convex interpolation separately for each setting and applying outcome reversal for antipodes. Vectors outside the unit ball in this statement are arguments of multilinear forms. They need no physical interpretation as measurements. This input is stronger than merely knowing a lower bound for unit measurement vectors. We rely on the published finite-model result, including the marginal prescription. The 33,529 strategies from that calculation are not regenerated here. Our geometry proof allows arbitrary orientation of $P$ and does not need a downloaded coordinate file.

For qubits every nontrivial projective measurement is a binary Pauli measurement in some direction, up to outcome labels. Trivial measurements are locally implementable. All seven nonempty moments specify all binary probabilities by Fourier inversion on $\{\pm1\}^3$.

## 2. Enlargement at one site

Put $a=1/200$, $b=1/5000$, $D_*=\operatorname{diag}(1+a,1+a,1-b)$. We prove in Sections 4–5 that the Minkowski average $K$ of all rotations of $P$ about the computational $z$ axis satisfies
\[
                      \eta D_* B^3\ \subseteq\ K.                     \tag{1}
\]
The support function of $K$ is the average of those of the rotated sets.

Fix a party $i$. The W ray is invariant under simultaneous $z$ rotations. For each common rotation $R$, use the Section 1 model with its three domains rotated by $R$. The two other parties can use any given unit directions for every $R$. For a finite rotation average, a point of the Minkowski average at site $i$ is a mean of points in the individual rotated domains. Use these as the arguments for setting $x_i$, with the shared rotation index sampled independently of settings. Every moment is affine in that site's argument, including the constant case when $i\notin S$. Hence this implements the average argument exactly. The same holds for the circle average by uniform convergence of the Riemann sums of support functions, Hausdorff convergence of the compact convex sets and closedness of the local polytope for each finite list of settings. One can approximate all finitely many required arguments simultaneously. Thus at site $i$ we may substitute $D_*n$ for each unit $n$, with the other two sites unchanged.

## 3. Correcting all marginal orders

For an input direction at party $i$ write $z_i$ for its longitudinal component and $h_{ij}=x_i x_j+y_i y_j$ for the transverse scalar product. Direct Pauli evaluation gives
\[
 T_i=z_i/3,\qquad T_{ij}= -z_i z_j/3 + 2h_{ij}/3,\qquad
 T_{123}= -z_1 z_2 z_3 + (2/3)\sum_{\rm cyc} h_{ij}z_k .
\]
Split $T=U+F$ into longitudinal terms $U$ and terms with two transverse coordinates $F$. Subscripts on $U_j,F_j$ below indicate the **order**, with all subsets of that size included. $U$ is itself local by sampling the three basis words of W with equal probabilities and measuring the corresponding product state locally.

Choose the enlarged party uniformly at random and call the resulting moment array $M$. A degree-$j$ longitudinal term has factor $1-jb/3$. A degree-$j$ transverse term has factor $1+(2a-(j-2)b)/3$. Both multiply the original visibility $v$. Therefore
\[
 M+\frac{2av}{3}U+\frac{bv}{3}(U_2+2U_3-F_2)
       = v\left(1+\frac{2a-b}{3}\right)T.                           \tag{2}
\]
This equality is for nonconstant moments. Each signed monomial of coefficient $\pm1$ supported on one specified subset, with one Cartesian component per site and zero other nonconstant moments, is local. Sample signs on that subset uniformly subject to their product being the intended sign. At each included site produce a binary output of conditional mean equal to its sign times the specified component. Other sites use independent fair coins. Consequently $(U_2+2U_3-F_2)/7$ is local, since the absolute coefficient sums are $1,2,4$ respectively. The left hand side of (2) is a positive combination of local arrays of total mass $1+v(2a+7b)/3$. Normalizing gives
\[
 v_c(W_3)\ \ge\ \frac{v(1+(2a-b)/3)}{1+v(2a+7b)/3}
    =\frac{147796229}{300559797}>0.4917 .
\]

## 4. Locating the vertices from symmetry alone

Use the full icosahedral group of order 120, including inversion. Its spherical fundamental triangle consists of the unit rays of the positive cone spanned by $I,D,H$, the normalized vertex, adjacent face center and incident edge midpoint of a regular icosahedron. In coordinates with $\phi=(1+\sqrt5)/2$, normalize $(0,1,\phi),(1,1,1),(1,1+\phi,\phi)$ respectively. The 12 unnormalized vertices are the cyclic permutations of $(0,\pm1,\pm\phi)$. The 120 flag triangles are obtained by joining face centers to vertices and edge midpoints. Their side reflections are symmetries. For a direction in the closed chamber, maximizing a scalar product on any orbit only requires the representative in the chamber. Indeed reflecting across a violated wall increases that product for an interior direction, and boundary cases follow by continuity.

Orbit sizes at the corners are $12,20,30$, on an open side 60 and in the interior 120. There is only one orbit of each corner type. Thus 122 distinct vertices force all three corner orbits and a single side orbit. Write $X$ for its representative. To locate it, take the three probes obtained by normalizing the following combinations of $(I,D,H)$,
\[
 (17710,50600,35555),\quad(3728,0,6272),\quad(39,61,0).
\]
Each probe has scalar product below $0.97914$ with all three corners. The inscribed ball forces **every** probe to have scalar product at least $0.97914$ with $X$. These tests imply
\[
 X=\frac{(1-t)D+tI}{\|(1-t)D+tI\|},\qquad 0.513\le t\le0.530.        \tag{3}
\]
Here and below finite checks are supplied with the proof. `check_edges` in `geometry.py` divides each chord into 1000 equal intervals. On each excluded interval with unnormalized endpoints $x,y$, one probe $p$ has
\[
 (p\cdot u)(p\cdot w) - 0.979139^2(u\cdot w)<0
\]
for $(u,w)=(x,x),(x,y),(y,y)$ on the rational approximants. Expanding the quadratic on convex combinations proves the exclusion on the full interval, with the rounding allowance detailed below. No monotonicity assumption is needed. Both endpoints of (3), transformed back to each flag, give a lower support test. If both scalar products exceed a positive threshold, every intermediate normalized combination does too. Negative thresholds are immaterial because the origin is in $P$.

## 5. All-angle proof of (1)

Write $h$ for the support function of $P$. For a unit axis $w$ and polar angle $\theta$ write $A(w,\theta)$ for the average of $h$ on that latitude. This is the support of the rotation average about $w$. We can keep $P$ fixed, vary $w$ in the fundamental chamber, and restrict $\theta$ to $[0,\pi/2]$ by central symmetry. We need
\[
 A(w,\theta)\ge \eta\sqrt{(1-b)^2\cos^2\theta+(1+a)^2\sin^2\theta}.
\]
Up to $0.18$ radians the radical is at most one by $\sin\theta\le0.18$. Elsewhere the right side is bounded by
$0.97930+0.0051\sin^2\theta$ by dropping the longitudinal contraction and using $\sqrt{1+x}\le1+x/2$.

**Finite test.** Normalize $iI+jD+(80-i-j)H$ for integers $i,j\ge0$ with $i+j\le80$. Use angles $2\arctan(q/160)$ for $14\le q\le160$. At each pair use 64-point equally spaced circular sampling, with first tangent direction parallel to $e_z\times w$ in the chamber coordinates. At each point use the maximum over the 31 fixed axes and 30 pairs of possible endpoints of (3), testing both signs. For a given sign use the smaller endpoint value. Include zero. `audit.cpp` checks that the resulting discrete mean minus $0.0051\sin^2\theta$ is at least $0.982700$ with the integer inputs. Across 488,187 pairs the smallest value rounded down to millionths is 983607.

**Error budget.**

1. In `geometry.py` the scale for initial coordinates is $10^{15}$. The routine `unit` rounds each coordinate of an exact normalization toward zero with error below one unit of that scale, using integer square roots. For nonzero vectors of norms at least $r$, normalization increases distance by at most $1/r$ (square both sides). The initial golden ratio error is below $2\cdot10^{-15}$. Icosahedral vertices have errors below $10^{-14}$. Within one chamber the pairwise scalar products exceed $0.79$, giving norm above $0.90$ for convex combinations of the three unit corners, including the probes with weights normalized to sum to one. For clarity, for the face average of three icosahedron vertices one uses the weaker bound $0.79$ in normalization. Edge averages of two icosahedron vertices have norm above $0.85$. Thus applying the bound with $r=0.78$ at these stages gives errors below $10^{-12}$ for all chamber vectors, normalized chord endpoints and probes. The same estimates apply to the unnormalized test chords scaled back by 1000. In particular the $10^{-6}$ gap in Section 4 is ample.
2. The tangent frame uses a cross product with $e_z$ of norm above $0.5$ throughout the chamber (the second coordinate alone is greater than $0.52$), then a unit cross product. The 64-step circle uses four cosine half angles from $\pi/2$ and the corresponding last sine. Each square root is rounded down, and the last sine is above $0.09$. The one-step rotation error is below $10^{-13}$ in Euclidean norm by the difference-of-squares formula. Accumulation over 64 steps including coordinate truncations is below $10^{-10}$. Even allowing $10^{-9}$ error per vector before truncating to millionths, each resulting vector has Euclidean error below $2\cdot10^{-6}$. The sine and cosine of the sampled polar angle use exact rational numerators $320q,160^2-q^2$ and denominator $160^2+q^2$. Each tested scalar product has error below $0.00002$, also after taking minima, maxima and averages.
3. Over the arc of width $2\pi/64$ centered on a sampled phase, the mean direction has the same axial component and transverse multiplier $\sin(\pi/64)/(\pi/64)$. By convexity of support and $P\subseteq B^3$, passing to the continuous mean costs at most $\pi^2/(6\cdot64^2)<0.000403$.
4. Rounding barycentric coordinates to multiples of $1/80$ by rounding up the largest fractional parts until the sum is one moves total positive mass by at most $2/(3\cdot80)$. This follows by considering whether one or two roundings up are required. The chamber corner diameter is below $0.65$ and the norm of each convex combination exceeds $0.90$. After normalization and conversion of chord to angle the axis error is below $0.50/80$. A nearest sampled latitude costs at most $1/160$ radians by the derivative of $2\arctan t$, including the endpoint near $0.18$.
5. The spherical Lipschitz constant of $h$ in radians is at most $\sqrt{1-0.97914^2}<0.205$. Indeed each active unit vertex has tangent projection of at most this length. Integrate along great circles, piecewise between changes of active vertex. Rotating an entire latitude to the nearby axis and varying its polar angle costs at most $0.205(0.50/80+1/160)$. The subtracted term costs at most $0.0051/160$.

Together these losses are below $0.0034$. Hence $A(w,\theta)\ge0.97930+0.0051\sin^2\theta$ where required, proving (1). Integer products in the net audit use 64-bit signed integers. The sum of 64 contributions is at most $64\cdot51200\cdot1.00001\cdot10^{12}<2^{63}$. The final comparison uses signed 128-bit arithmetic.

## 6. An independently enumerable GHZ witness

Use the symmetric equatorial family of [Designolle et al., arXiv:2310.20677, Appendix B](https://arxiv.org/pdf/2310.20677). The reported value for 16 settings is consistent with ours. We supply explicit integer coefficients so the separation does not depend on rounding any reported GHZ value. No record claim is made for this side.

Use angles $i\pi/16$ at each site, $0\le i<16$. Sum the full correlations with coefficients $f(i+j+k)$, where $f$ is even and $f(s+16)=-f(s)$, and
\[
 (f(0),\ldots,f(8))=(3907808139,4915849344,-3422897640,6337527936,
 2605205426,-2241495360,-1597352232,-4709652288,0).
\]
For local sign strings $A,B$ the best third response has value
\[
 \sum_k\left|\sum_{i,j} f(i+j+k)A_i B_j\right|.
\]
Independently shifting either of the first two strings by a cyclic step with a sign change on the wrapped entry merely shifts the inner list with a possible sign reversal, preserving this objective. The exhaustive enumeration keeps 2048 representatives per site. The maximum is $L=2000797767168$. All partial sums fit in signed 64-bit integers, even with the crude bound $16^3\max|f|$.

The pure GHZ correlation equals $\cos((i+j+k)\pi/16)$. Its score is
$Q=256(f(0)+2\sum_{j=1}^7 f(j)\cos(j\pi/16))$.
The white-noise contribution vanishes. `geometry.py` encloses cosines by nested integer square roots, using the upper endpoint for negative coefficients. It gives
\[
 v_c(\mathrm{GHZ}_3)\le L/Q\le
 \frac{78156162780000000000000}{158983521571073208012779}<0.4916.
\]
This completes the comparison without determining either threshold exactly.
