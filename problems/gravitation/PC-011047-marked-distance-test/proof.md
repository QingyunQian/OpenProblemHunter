# A countable boundary-data criterion for global static uniqueness

Here is one answer in terms of finite semialgebraic tests. It uses values of the two prescribed functions (metric components and mean curvature) at a fixed countable set on the sphere. It is a characterization with limits. It does not give a finite decision bound or a simple pointwise curvature inequality.

The two main issues in such a test are loss of compactness and distinguishing different gauges of a single solution. We separate the first by a union over a **single integer** controlling two-jets. We handle the second with finite sets of marked distance arrays. The resulting criterion compares all possible gauges without solving a diffeomorphism equation.

## 1. Finite tests on the input

Identify the marked sphere with $|x|=1$ and write $E=\{|x|\ge1\}\subset\mathbb R^3$. Fix a dense enumeration $b_1,b_2,\ldots$ of rational unit vectors. For each integer $n\ge2$ take a finite $n^{-3}$-net $X_n$ of $1\le |x|\le n$, containing $b_1,\ldots,b_n$ and an $n^{-3}$-net on the inner sphere. All points may be chosen rational, for example by rational radial levels and rational stereographic directions. They can be fixed in advance independently of the data.

For an integer $B\ge4$ put $q=1/2+1/B,\ \alpha=1/B$. A table at level $(B,n)$ has entries for the two-jets of six symmetric components of $g$ and the scalar $u$ at each $x\in X_n$. These are finitely many real variables, not functions. In the following tests $f$ ranges over the components of $g-I$ and $u-1$, with $f_\beta$ the formal partial derivative indexed by a multi-index. Impose

* $B^{-1}I\le g\le BI,\ B^{-1}\le u\le B$ and $|f_\beta(x)|\le B|x|^{-q-|\beta|}$ for $|\beta|\le2$.
* For all ordered pairs $x,y$ with $0<|x-y|\le r/4$, $r=\min(|x|,|y|)$, impose for $|\beta|\le2$
  $$
  \left| f_\beta(y)-
    \sum_{|\eta|\le2-|\beta|}\frac{(y-x)^\eta}{\eta!}f_{\beta+\eta}(x)
  \right|\le B\,r^{-q-2-\alpha}|y-x|^{2+\alpha-|\beta|}. \tag{1}
  $$
* At every node use the ordinary component formulas for the curvature and covariant derivatives to impose
  $$
  u_{ij}-\Gamma^k_{ij}u_k=u\operatorname{Ric}_{ij},\qquad
  g^{ij}(u_{ij}-\Gamma^k_{ij}u_k)=0 .
  $$
  At **every** node on the inner sphere restrict $g$ to $x^\perp$ and equate it to $\gamma(x)$. Impose
  $$
  \operatorname{div}_g(\nabla_g l/|\nabla_g l|_g)=H(x),
  \qquad l(x)=|x|^2-1 .
  $$
  This gives the sign pointing to the end. The last formula uses just first derivatives of $g$.

Call the resulting semialgebraic set $T_{B,n}$. Inverses have nonzero denominators, and positive roots and rational powers can all be represented by polynomial inequalities with auxiliary variables.

Here is an additional finite operation on a table $t$. On $X_n$ join pairs with $|x-y|\le n^{-1}$. Give the unoriented edge the weight
$$
 w_t(x,y)=\tfrac12
 \left(\sqrt{g_x(y-x,y-x)}+\sqrt{g_y(y-x,y-x)}\right).
$$
Write $d_t$ for shortest path length. The graphs are connected for sufficiently large $n$ by the mesh condition and path-connectedness of the shell. One may use any connected finer nets for small $n$. Edge costs and shortest paths use finite operations, since a shortest path may be taken simple.

For positive integers $R,k$ and $n\ge k$ take all $k$-tuples of nodes $x_i$ with $d_t(b_1,x_i)\le R$, allowing repetitions. Form the finite set $A_{R,k}(t)$ of arrays consisting of
$$
 \left(d_t(x_i,x_j),\ d_t(x_i,b_j),\ u(x_i)\right)_{1\le i,j\le k}.
$$
Use Hausdorff distance $d_H$ in the sup norm on arrays. Define $a_{B,n,R,k}$ to be the supremum of $d_H(A_{R,k}(t),A_{R,k}(t'))$ over two tables in $T_{B,n}$, zero for an empty table set. One can test $a_{B,n,R,k}\le\epsilon$ by a finite first-order real formula. This convention handles the lack of continuity at a radius threshold. All coefficients of the tests other than fixed constants are given boundary values. In particular there is no unknown bound function or solution-dependent rate in the following criterion.

**Answer.** Exactly the following pairs $(\gamma,H)$ admit one exterior up to the required equivalence.

1. For some $B\ge4$, $T_{B,n}$ is nonempty for arbitrarily large $n$.
2. For every $B\ge4$ and every $R,k\ge1$,
   $$
   \lim_{n\to\infty} a_{B,n,R,k}=0. \tag{2}
   $$

For example (2) can be written with only integer quantifiers over the tests $a_{B,n,R,k}\le1/j$. Real input evaluations are meant exactly. Unlike perturbative tests this criterion searches no distinguished neighborhood of a static solution.

## 2. Why the tables capture all exteriors

Use the usual smooth asymptotically flat category for the static boundary problem, with a weighted $C^{2,\alpha_0}$ end of rate $q_0>1/2$ for some $\alpha_0>0$, or the corresponding stronger smooth decay. Compare the setup of [An and Huang](https://arxiv.org/abs/2206.00079). A lapse tending to one has the needed decay even if it is not included in the end norm. For any $1/2<q<\min(1,q_0)$ the barrier $|x|^{-q}$ is strictly superharmonic sufficiently far out, since its leading Laplacian is $q(q-1)|x|^{-q-2}$. Comparing both signs of $u-1$ with a multiple of the barrier, using the limit at infinity, gives the value bound. Rescaled interior Schauder estimates for the harmonic equation on annuli give the two derivative bounds and Hölder decay.

Choose the end chart and extend to the marked boundary. This is possible on a ball complement by smooth Schoenflies and the sphere collar, choosing the orientation of the end chart appropriately. More explicitly a large end-coordinate sphere bounds a ball on its compact side after filling the inner sphere. The intervening annulus is a product and the residual orientation-preserving sphere identification is isotopic to the identity. Hence one can have both the prescribed marking and the desired chart at infinity.

Every actual exterior gives tables at **all** levels $n$ once $B$ is sufficiently large. Positivity is uniform on compact sets and at infinity. The weighted Hölder estimates imply (1) by Taylor's formula on the end, reducing $q,\alpha$ if necessary. A smooth extension of the components across the compact inner collar gives the same estimates for nearby boundary points. Remaining compact pairs have a positive separation or are in ordinary smooth charts. Enlarging $B$ absorbs all constants. In particular two arbitrary exteriors have a common such $B$.

Conversely take any sequence of tables with fixed $B$ and $n\to\infty$. On a compact shell (1) and the value bounds give a uniform modulus for each entry at nearby nodes. For each point of a countable dense set take nearest net nodes, using sphere nodes for points on the sphere. Extract a diagonal subsequence with convergent jet entries there. The moduli give continuous limiting jets, and convergence is uniform over nodes on every compact shell, by covering it with finitely many small neighborhoods. Passing (1) to the limit shows by difference quotients that the entries are the actual derivatives of a $C^{2,\alpha}$ pair up to the sphere. The weighted bounds persist on the whole end. The equations pass to the limit everywhere, with both boundary data exact by the sphere nets. Uniform ellipticity, completeness with boundary, positivity and normalization survive. In particular no unobserved singularity between sampling nodes has been admitted.

Here are details of the regularity step modulo changes of coordinates. Put $\bar g=u^2 g$ and $v=\log u$. The equations become
$$
 \operatorname{Ric}(\bar g)=2\,dv\otimes dv,\qquad
 \bar\Delta v=0,\qquad
 \bar g^\top=e^{2v}\gamma,\qquad
 \bar H-2\partial_{\bar\nu}v=e^{-v}H.
$$
In harmonic coordinates for $\bar g$ the interior principal part is diagonal Laplace type. At a boundary point use harmonic coordinates with prescribed smooth tangential coordinates and last coordinate zero on the boundary. Such local charts follow by solving the scalar Dirichlet problems on small half-balls and rescaling to the flat chart. Use the three harmonic gauge equations as first-order boundary conditions in addition to the four given ones.

For completeness freeze the coefficients at the point in an adapted orthonormal frame with inward-to-the-exterior coordinate $t$. For a decaying mode $e^{i\xi\cdot x-|\xi|t}$ write $h,w$ for perturbations of $\bar g,v$ and index 0 for $t$. The tangential conditions give $h_{ab}=2w\delta_{ab}$. The tangential harmonic gauges give $h_{0a}=-i\xi_a h_{00}/(2|\xi|)$. The normal gauge then gives $2|\xi|w=0$. Finally the mean curvature condition has principal part
$$
 -\tfrac12|\xi|\sum_a h_{aa}-i\xi_a h_{0a}+2|\xi|w
 =-\tfrac12|\xi|h_{00}=0.
$$
This verifies the complementing condition. Standard elliptic boundary regularity and bootstrapping give smoothness in this atlas. See also [Anderson, Lemma 5.1](https://arxiv.org/pdf/2308.01202) on the conformal system. Transition maps between harmonic charts are smooth by scalar elliptic regularity with smooth boundary restrictions. The marking remains smooth.

To obtain a smooth representative on the original exterior, smooth the identity map into this harmonic atlas relative to its smooth boundary restriction. The original map is locally $C^{3,\alpha}$ by the coordinate Dirichlet equations. Fix $0<\beta<\alpha$. Smooth approximation on compact patches is possible in $C^{3,\beta}$ by mollification, since the original third derivatives are $\alpha$-Hölder. In a boundary chart correct the approximated trace by extending its difference from the prescribed smooth trace constantly in the normal coordinate with a smooth cutoff. Use a locally finite refinement by precompact coordinate patches, with smooth cutoffs, choosing the errors small enough on all overlapping patches. On the $j$-th enlarged dyadic end annulus work in rescaled coordinates $x=2^j y$. Require that the pullback metric, measured after removing the overall $2^{2j}$, and lapse change by less than $2^{-j(q+2)}$ in $C^{2,\beta}$ there. This can be achieved by taking the $C^{3,\beta}$ errors sufficiently small on that annulus, since the target fields are smooth on its compact coordinate neighborhoods and pullback is continuous in these norms. Only finitely many annular requirements meet any one precompact patch. The approximation can simultaneously be chosen at bounded distance from the original map and sufficiently $C^1$ close to be a local diffeomorphism preserving the boundary and its inward side. It is then proper and of degree one by a small proper homotopy to the original map, hence a diffeomorphism. The resulting fields are smooth and satisfy the weighted $C^{2,\beta}$ estimates of rate $q>1/2$. This step only changes the representative of the limiting length space.

We have proved equivalence of the first test with existence, and local subsequence compactness **within each fixed bound**. No compactness of the full static boundary map is needed.

## 3. Convergence of the finite measurements

Suppose a subsequence converges as in §2 to $(g,u)$. Between nodes of any fixed compact shell,
$$
                    d_t(x,y)-d_g(x,y)\ \longrightarrow\ 0
$$
uniformly, where $d_g$ is the intrinsic length metric on $E$. To prove the upper bound, paths of bounded length joining points of a compact shell stay in a larger compact shell by uniform ellipticity. Such paths suffice by comparing with radial and spherical paths. Subdivide a near-minimizing path in Euclidean arclength increments at most $1/(2n)$ and replace subdivision points by nodes at distance $\le n^{-3}$. The accumulated replacement error is $O(n^{-2})$. Uniform continuity of the limiting metric and convergence at nodes bound the sum of the chord costs by the path length plus $o(1)$.

For the lower bound a shortest graph path also stays in a fixed larger compact shell, since each edge costs at least $|x-y|/\sqrt B$. A short chord could pass inside the excised ball. Project the inside portion radially back to $|x|=1$. Along the chord one has $|x|\ge1-O(|x-y|^2)$. More importantly, on a chord crossing the sphere the radial component of its unit tangent on the inside segment is $O(|x-y|)$, by the elementary right triangle from the center to the chord. Hence projection changes the tangent by $O(|x-y|)$ even for an anisotropic metric. The length of this corrected path is at most $(1+o(1))$ times the edge weight, uniformly. Summing proves the claim.

Let $A_{R,k}(g,u)$ be the analogous compact set of arrays for all tuples in the closed intrinsic $R$-ball about $b_1$. We obtain
$$
 A_{R,k}(t)\ \longrightarrow\ A_{R,k}(g,u)\quad\text{in }d_H . \tag{3}
$$
Indeed tuples from the graph balls have subsequences in a fixed compact shell with limits in the closed metric ball. Conversely approximate points first in the open ball and then by nodes. Open balls are dense in their closed balls at positive radius by the length-space property. Compactness yields Hausdorff convergence. This handles precisely the moving threshold in the definition of $a$.

## 4. The arrays distinguish marked exteriors

Suppose all the limiting array sets for two exteriors coincide. Fix an integer $R$. Take a countable dense list in the first closed $R$-ball including all its marked $b_j$. Match longer finite initial lists by equality of the array sets, with $k$ increasing also to include the necessary anchor labels. Repetitions pad shorter lists. Compactness in the second closed ball and a diagonal subsequence give a distance-preserving embedding of the first closed ball into the second, carrying $u$ to $u'$ and every included marker to itself. In particular marker distances of zero force the identification. Reverse roles to get an embedding back.

An isometric self-embedding of a compact metric space is onto. Otherwise a point a positive distance from the image has an infinite sequence of iterates at least that distance apart. Apply this to the compositions to obtain surjectivity of both embeddings. The ball isometries preserve the center. Taking integer radii to infinity, restrict to smaller balls and use compactness of the isometries and their inverses there to obtain one global isometry preserving the lapse and the dense markings. Continuity fixes the entire marked sphere. A distance isometry is smooth in the interior by the Riemannian isometry theorem, and smooth up to the boundary here since it preserves the boundary identification, boundary distance and the unique nearest boundary point in a collar. These are smooth normal collar coordinates. The converse, equality of arrays for equivalent solutions, is immediate.

If two inequivalent exteriors existed, some limiting arrays would differ. Sampling both in their common $B$ and using (3) would violate (2). Conversely, if (2) fails, there are fixed $B,R,k$ and pairs of tables at arbitrarily high levels with a fixed positive array separation. Extract simultaneous subsequences by §2. Equation (3) makes the limiting exteriors inequivalent. This proves both directions of the criterion. In particular it detects a second solution arbitrarily far from any perturbative branch and never counts coordinate copies as distinct solutions.
