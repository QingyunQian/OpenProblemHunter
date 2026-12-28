# Interior approximation for every dissipative coefficient component

**Answer.** Yes. Every relative neighborhood of a point of $`B`$ contains an open ball contained in $`B`$. Here $`0<|J|<1`$, where $`J`$ is the constant Jacobian of a single application of the map. We work in the full coefficient family of any multidegree.

There is an announced result of Avila, Lyubich and Zhang on stable tangencies at quadratic unfoldings [ALZ], used in the discussion of the moderately dissipative case [D]. The distinction between a single unfolding and a full family matters to the proof below. We give a direct argument for the latter. We do not assume the announced result.

Here is how the proof works.

* Use two unfolding directions. In the persistence hypersurface of one tangency, use the other to create a finite list of saddles. Long visits to these saddles allow fine adjustment of a **complex** transverse derivative.
* In the remaining unfolding use a special feature of Shishikura's construction [S]. In one chart it gives inverse branches centered extremely close to a translated planar lattice. Their sizes are smaller than the spacing by a power of the logarithm of the inverse spacing.
* A fixed pair of transverse returns gives a Cantor set with some positive dimension. After a suitable complex rescaling it approaches **every** translation of the lattice to better than the branch size. This uniformity is useful because changing the visiting times also changes the center of the incoming curve.
* Repeat the construction at the critical value of a fold, using longer and longer finite itineraries. We keep a separate boundary condition in parameter space, so that the limiting contact gives approximating **nonpersistent** saddle contacts.

For a second construction that only uses one parameter direction, see [interior approximation in arbitrary dissipative families](disk.md). It replaces the initial rank argument and the choice on the contact hypersurface, retaining the grid and contact estimates below.

## 1. Two local tools and the initial parameter

Use the full family in ordered factor coordinates. The number of complex parameters even in monic centered form is $`\sum d_i\ge2`$. Local affine normalizations simply add conjugacy choices, as in [Q67, Section 1]. In the given neighborhood choose two quadratic homoclinic tangencies with independent defining differentials. Here are the inputs to this reduction, including where the dissipation bound enters.

1. Use the continuation theorem [Q66] for $`|J|<1`$ to find a homoclinic tangency. In a full component no contact persists on an open set by the Kupka–Smale theorem [BHI], also discussed in [D, Section 5]. By [D, Corollary A.2] one can get a quadratic one unfolding at nonzero speed.
2. Apply [Q85, Sections 1–5] starting **at this positive-speed contact**, through the first rank increase only. That argument was stated with $`|J|<d^{-2}`$. Its use of the stronger hypothesis is to obtain the initial contact by the old density theorem in the first paragraph of Section 5. The generic rank argument in Sections 1–3 concerns the factor polynomials and saddle multipliers. Section 4 uses transverse connections, hyperbolicity and $`|us|<1`$ for the saddle return multipliers $`u,s`$, as does the two-visit construction [Q84] it invokes. In detail, after avoiding the algebraic exceptional set by varying the target branch, a continued saddle has varying multiplier ratio on the contact hypersurface. Approximate both branches by those of this saddle, retaining the variation along the new hypersurface. The two-visit construction on that hypersurface gives a second defining function with nonzero restricted differential. This gives the asserted independence, also for two parameters.

Call the first saddle $`p`$ and its contact hypersurface $`\mathcal T`$. The two contacts can belong to the same saddle. Shrink to a small neighborhood on which the first saddle persists. We use transverse connections between any two saddles of a complex Hénon map, and transverse homoclinic orbits [DL, transverse connections in the proof of Theorem A′]. All connecting arcs used at a fixed parameter persist locally by transversality.

We specify two return estimates from [Q67, Section 2], with coordinates scaled by fixed small constants if needed.

**Saddle passage.** Use local coordinates with unstable axis $`y=0`$, stable axis $`x=0`$ and axes linearized, with both relative remainders divisible by $`xy`$. For $`n`$ periods solve for initial $`x`$ and final $`y`$ in terms of final $`\bar x`$ and initial $`y`$. The result is

```math
X(\bar x,y)=u^{-n}(\bar x+O(e^{-\delta n})),\qquad
 Y(\bar x,y)=s^n(y+O(e^{-\delta n})). \tag{1}
```

Here and below exponential errors allow decreasing $`\delta>0`$. The estimates hold on fixed bidisks with derivatives on slightly smaller ones, uniformly in nearby parameters. Indeed, the product error is $`O(n\rho^n)`$ with $`\rho<1`$ by the two-ended contraction in [Q67, equation (2)]. In particular $`Y(\bar x,0)=0`$.

**Quadratic return.** Along any disk transverse to either contact, with parameter $`t`$ vanishing there, there are changes $`t=t_N(c)`$, phase charts and iterates of length $`L_N=O(N)`$ converging in these charts to

```math
Q_c(z,w)=(P_c(z),0),\qquad P_c(z)=z^2+c. \tag{2}
```

The convergence is holomorphic on arbitrary fixed bounded sets. The changes are locally biholomorphic and $`t_N=O(e^{-\delta N})`$ uniformly on bounded $`c`$ disks. This follows from [Q67, equations (2)–(4)], including its exact vertical centering. For the rate, the defining scalar equation is a simple-zero equation perturbed by $`O(|u|^{-N}+|s|^N)`$ uniformly on a small disk. The estimate $`|su|<1`$ is what makes the vertical error after centering negligible in the new charts. For fixed $`N`$ the maps in (2) before passage to the limit are conjugates of iterates, hence locally biholomorphic on the pieces in use.

## 2. Adjusting the scale on the first hypersurface

Fix a large integer $`P`$ (chosen later from a fixed pair of returns about $`p`$). Arbitrarily near our parameter on $`\mathcal T`$ we can arrange finitely many saddle returns, indexed by $`0,\ldots,m`$, with stable multipliers $`\sigma_i`$ having the following property. Write $`\alpha_i=\log\sigma_i`$ with any consistent local branches. Given fixed $`0<c_-<c_+`$ and sufficiently large real $`H`$, every $`w`$ with

```math
-c_+ H\le\operatorname{Re} w\le -c_- H
```

admits positive integer times $`n_i`$ with $`c_* H\le n_i\le C_* H`$ and

```math
\operatorname{dist}\left(\sum n_i\alpha_i-w,2\pi i\mathbb Z\right)<H^{-P}. \tag{3}
```

Constants are independent of $`H,w`$. We will use a single large $`H`$ and can then allow $`2H^{-P}`$ under a small perturbation, with the same finite choices of times.

### Independent logarithms

Take $`m>6P`$ and use (2) for the second contact on a disk in $`\mathcal T`$. Near a fixed large real $`c_\circ`$ all finite cycles of $`P_c`$ are repelling. For instance for large $`|c|`$ a cyclic orbit has maximum modulus at most $`2\sqrt{|c|}`$ and every modulus is at least $`\sqrt{|c|}/2`$ by the recurrence.

Choose distinct prime periods $`b_0,\ldots,b_m`$. For each prime $`b`$ there is a nonzero center $`c_b`$ with the critical point of exact period $`b`$, since $`P_c^b(0)`$ has degree $`2^{b-1}`$ and its zero at $`c=0`$ is simple. The periodic point zero is a simple root of $`P_{c_b}^b(z)-z`$. Continue that branch from near $`c_b`$ to $`c_\circ`$ along a path avoiding exceptional parameters for all our periods (a finite set by the discriminant and the critical orbit polynomials). Let $`\lambda_i(c)`$ be the resulting period multiplier. Then

```math
1,\ \log\lambda_0,\ldots,\log\lambda_m
```

are complex linearly independent as germs. Continue a relation back along the path for period $`b_i`$. Its multiplier tends to zero. No other marked multiplier can tend to zero, because that would make the critical point periodic with period dividing a different prime. The other logarithms remain bounded, using algebraic branches on a final radial segment. Thus the coefficient of $`\log\lambda_i`$ vanishes for each $`i`$.

For fixed sufficiently large $`N`$ the corresponding cycles persist in the charts of (2) on a small disk about $`c_\circ`$, by the simple fixed point equations. Their expanding multipliers $`\lambda_{i,N}`$ converge to $`\lambda_i`$. Use the indicated returns even if an original orbit has a shorter period. The contracting logarithms are

```math
\alpha_i=L_N b_i\log J(t_N(c))-\log\lambda_{i,N}(c)
```

up to constants in $`2\pi i\mathbb Z`$. The first term differs from a constant by $`O(Ne^{-\delta N})`$. Thus $`1,\alpha_0,\ldots,\alpha_m`$ are complex linearly independent for large $`N`$, as is seen by evaluating differences from $`c_\circ`$ at finitely many points giving a nonsingular matrix for the limiting functions. Fix such an $`N`$.

### A real two-dimensional approximation

Write the coordinates of $`\alpha_i`$, $`1\le i\le m`$, in the real basis $`(\alpha_0,2\pi i)`$ as rows of a real $`m\times2`$ matrix $`A`$. The constant 1, entries and two-row minors are real linearly independent functions. Indeed multiply a relation by $`\det_{\mathbb R}(\alpha_0,2\pi i)`$. The resulting functions, up to signs, are precisely the pairwise determinants of the above holomorphic functions including $`2\pi i`$ in place of 1. Each determinant is $`(\bar f g-f\bar g)/(2i)`$. Polarizing, a relation vanishing on the disk vanishes with the holomorphic and conjugate variables independent, by uniqueness of power series in $`z,\bar z`$. Independence in each variable forces all coefficients to vanish.

Apply Kleinbock–Margulis–Wang [KMW, Theorem 2.1] on this disk with planar Lebesgue measure. The minors map is real analytic, so its goodness condition holds, and the preceding independence on every subdisk is nonplanarity. Strong extremality implies ordinary extremality. Thus we may choose a parameter with

```math
\operatorname{dist}(Aq,\mathbb Z^m)\ge c |q|^{-3/m},\qquad
 0\ne q\in\mathbb Z^2, \tag{4}
```

since $`3/m>2/m`$ and any exact equality to an integer vector would repeat for all multiples. Fix this parameter for the moment.

For clarity, the uniform inhomogeneous consequence we need follows directly by periodizing smooth bumps. Given any fixed small $`\varepsilon>0`$, the vectors $`A^t k`$ for integer $`|k_i|\le\varepsilon H`$ are $`o(H^{-P})`$ dense modulo $`\mathbb Z^2`$. To prove the assertion with any prescribed fixed multiple of $`H^{-P}`$, average over $`k`$ with product weights from a nonnegative smooth bump supported in $`(-1,1)`$, scaled by $`\varepsilon H`$ and normalized to sum one. At frequency $`q\ne0`$ the modulus of the average exponential is bounded for every $`B`$ by

```math
C_B(1+H\operatorname{dist}(Aq,\mathbb Z^m))^{-B}.
```

This follows by repeated differences in the coordinate farthest from an integer. Convolve with a periodized smooth probability bump of the prescribed radius. Up to $`|q|\le H^{2P}`$ the sum of nonconstant Fourier moduli tends to zero by (4), since $`1-6P/m>0`$ and $`B`$ is arbitrary. Above that cutoff use the bound $`C_B(1+H^{-P}|q|)^{-B}`$ of the bump alone. Thus the convolution is uniformly positive.

Start with all times equal to the nearest integer to $`\operatorname{Re}w/\sum\operatorname{Re}\alpha_i`$, comparable to $`H`$. For $`i\ge1`$ adjust by $`k_i`$ as above to match the residual in the chosen two-dimensional torus. The remaining integer in the first coordinate can be absorbed by changing $`n_0`$ by $`O(1)+O(\varepsilon H)`$, using the real part. The second integer is immaterial. Choosing $`\varepsilon`$ small proves (3), with all times still comparable to $`H`$. This completes the proof of the adjustment property.

## 3. A grid of returns for a quadratic polynomial

Here $`H`$ is a large positive real number and

```math
T=e^{2\pi H},\qquad r=(TH^2)^{-1}.
```

There is a $`c_0\in\partial M`$, with $`M`$ the Mandelbrot set, and a univalent chart $`Z`$ on $`|v|<4`$ for $`P_{c_0}`$ with the following properties. Put $`\Lambda=\mathbb Z+a\mathbb Z`$ with $`|\operatorname{Re}a|\le1`$ and $`0<c\le|\operatorname{Im}a|\le C`$, and let $`\omega`$ be a translation. For **each** point

```math
v_j=(\omega+\lambda)/(\epsilon T),\qquad
 \lambda\in\Lambda,\quad |v_j|\le 1/5, \tag{5}
```

there is a univalent branch $`B_j`$ on $`|v|<3`$ such that for some $`l_j>0`$

```math
P_{c_0}^{l_j} Z B_j=Z,\qquad
 |B_j(0)-v_j|\le C e^{-c T},\qquad
 c r\le |B'_j(v)|\le C r \quad (|v|\le2). \tag{6}
```

Here $`\epsilon>0`$ is a fixed small constant. The lattice and chart can depend on $`H`$, but the bounds are uniform. These returns need not have the same length.

We give the derivation because the dimension bound in [S] alone would not give (5). Use the construction of [S, Section 6, Steps 0–6], with simple parabolic $`f_0(z)=z+z^2`$ and

```math
f(z)=e^{2\pi i\alpha}z+z^2,\qquad
 \alpha=1/(a_1-1/(a_2+\beta)).
```

Fix real irrational $`0<\beta<1`$ and take the two positive integers as large as needed **after** fixing $`H`$. Translation gives $`P_{c_0}`$ at the boundary of the main cardioid. Use the notation $`\phi_f,g=R_f,\psi_g,\widehat h`$ of [S], allowing its fixed linear normalizations at the two levels. The map $`\pi`$ is $`\exp(2\pi i\,\cdot)`$ and $`\pi_1`$ is reduction modulo 1. We spell out three features of that proof.

**One chart.** Choose the end from Lemma 6.2 of [S], with sign $`\tau=\pm1`$. In Step 3 use the disk with coordinate

```math
\xi=i\tau T+\epsilon T v,\qquad
 Z(v)=\phi_f\big(\pi^{-1}\psi_g(\xi)\big), \tag{7}
```

writing $`Z`$ before the final affine conjugacy. Use just **one** logarithm branch. By [S, (4.2.5) and Step 3], in the coordinate $`-1/z`$ at each level the two parametrizations are univalent on the disks of radii $`T/4,H/4`$ centered at $`i\tau T,iH`$, with derivatives comparable to one and images at moduli comparable to $`T,H`$. Thus $`\psi_g`$ has size comparable to $`1/T`$ and derivative comparable to $`1/T^2`$ there on our smaller disk. The lift can be chosen with bounded real part and imaginary part $`H+O(1)`$ on $`|v|\le4`$, by choosing $`\epsilon`$ small. It follows that $`Z`$ is univalent with $`|Z'|\asymp H^{-2}`$ and image tending to 0 in parabolic coordinates.

**The fixed end of the return.** In Steps 0 and 4 one can take $`k=0`$. No inverse path to the parabolic fixed point contains a critical point, since the orbit of $`-1/2`$ stays strictly between $`-1`$ and 0. By Steps 1, 2, 4 the last map from the chosen disk $`W_0`$ in the second cylinder to the physical plane is univalent over a fixed neighborhood of 0 with derivative bounded above and below. Call its inverse there $`D`$. In particular the end point $`D Z(v)`$ for the return construction is the **same** for all the choices of $`j`$ and horizontal lifts.

**Spacing.** In the proof of [S, Lemma 6.2], after a fixed number $`j_0`$ of inverse steps the lifted inverse orbit is in a linearization domain at the chosen end. The lift of the linearizing map there is

```math
\widehat L(\xi)=\xi+\text{constant}+O(e^{-2\pi|\operatorname{Im}\xi|})
```

by its ordinary Taylor expansion in the end coordinate. The inverse step adds $`a`$ in this coordinate, with $`\tau\operatorname{Im} a>0`$, by the strict contraction at the end in that lemma. With $`\beta`$ fixed we use the same end, finite entry and domains for sufficiently large $`a_i`$, and uniform bounds follow by the perturbation statement in its proof. More explicitly the end multiplier stays in a compact subannulus of $`0<|z|<1`$ and the normalized linearizing series is uniformly defined near the end by the usual contracting iteration. A lift of the first $`j_0`$ inverse steps followed by $`\widehat L`$, applied to $`DZ(v)`$, gives a function $`b(v)`$ with $`|b'|\asymp H^{-2}`$, by univalence on fixed domains. Choose its real part at 0 modulo 1 bounded. Its imaginary part there is bounded too. Thus the lifts of the inverse returns in the $`\xi`$ disk are

```math
b(v)+j a+k'+O(e^{-cT}),\qquad j\ge0,\quad k'\in\mathbb Z,
```

for centers within $`|\xi-i\tau T|\le\epsilon T/5`$. Here $`j`$ counts steps after entry. Indeed $`j\asymp T`$ for those centers and the error comes from $`\widehat L^{-1}`$ with its constant absorbed in $`b`$. We may choose the lift of $`a`$ modulo 1 as stated. All the indicated lattice points are used, since the height condition forces the sign of $`j`$, and every horizontal translate of a lifted inverse disk in this region lies inside the disk of Step 3.

Dividing by $`\epsilon T`$ after subtracting $`i\tau T`$ gives (5)–(6) with $`\omega=b(0)-i\tau T`$, using the derivative estimate also for the inverse end coordinate. These are inverse branches of genuine positive iterates by [S, Step 6, diagram (*) and (4.2.3) applied twice]. In particular the input lifts are in the two disks of Step 3 and the output lifts are fixed bounded choices in Step 4. The angle restrictions hold by taking $`a_i`$ sufficiently large compared with the disks. All maps are used on compact subdomains and the disks mapped back stay inside the chart since $`r=o(T^{-1})`$. This proves the assertion. The fixed points of these inverse branches are distinct repelling periodic points, since the images are separated by a constant times $`1/T`$.

## 4. A uniform covering estimate

Suppose a probability $`\mu`$ supported on a compact subset $`K`$ of the unit disk satisfies

```math
\mu(D(z,t))\le C t^\gamma \quad(0<t\le1),\qquad \gamma>0 .
```

Choose an integer $`D_0`$ with $`D_0\gamma>22`$. For large $`H`$ and any lattice as in (5), there is a complex $`\zeta`$ with $`H^{D_0}\le|\zeta|\le2H^{D_0}`$ such that $`\zeta K`$ modulo the lattice is $`H^{-4}`$ dense. This density is unchanged by any translation.

Indeed average $`\zeta`$ with smooth probability density on the indicated annulus rescaled from a fixed smooth compactly supported density. At a nonzero dual frequency $`k`$, the mean square Fourier modulus of the image measure is at most

```math
\iint C_B(1+H^{D_0}|k|\,|z-z'|)^{-B}\,d\mu(z)d\mu(z')
 \le C' H^{-D_0\gamma}.
```

The first inequality follows by Fourier decay of the averaging density since multiplication by $`z-z'`$ is a similarity, and the second by the ball bound on dyadic annuli with $`B>\gamma`$. Smooth on the torus by a periodized probability bump of radius $`H^{-4}`$, with density relative to Haar probability. Its Fourier coefficients have absolute sum $`O(H^8)`$ by rapid decay and the uniform lattice bounds. Cauchy–Schwarz gives expected sum of nonconstant absolute coefficients of the smoothed measure $`O(H^{8-D_0\gamma/2})=o(1)`$. For some $`\zeta`$ this sum is below 1, so the smoothed density is everywhere positive. This proves the covering estimate.

## 5. Estimates for branches

We give details to control distortion through arbitrarily many changes of scale. On a bidisk, use branches of iterates written in the form

```math
x_{\rm in}=X(x_{\rm out},y_{\rm in}),\qquad
 y_{\rm out}=Y(x_{\rm out},y_{\rm in}). \tag{7a}
```

Graphs are written $`y=h(x)`$. The direction of iteration can also be backward, with the roles of the coordinates chosen accordingly. For the branches used as single letters take the bidisk of radii 1, with extension beyond, values of modulus below $`1/3`$ and first partials below $`\theta=1/20`$. We have $`Y_y\ne0`$ and uniform bounds on second derivatives and on the first derivatives of $`\log Y_y`$. All single-letter estimates are on a fixed slightly larger bidisk or restricted to compact inner disks. Constants below do not depend on $`H`$ or on word lengths.

For a word $`C`$ write $`X_C,Y_C`$ for the same two functions. Letters are listed **from the output backwards**, so $`CA`$ means first apply $`A`$, then $`C`$. A graph passed through $`C`$ becomes

```math
y_{\rm out}=Y_C(x_{\rm out},v),\qquad v=h(X_C(x_{\rm out},v)). \tag{8}
```

We only use input graphs bounded by $`1/3`$ with derivative at most $`1/3`$ on the central disk (or constant inputs of modulus at most $`1/2`$). The two-ended equations are a contraction by the derivative bounds. On central disks the following estimates hold.

* $`\|\partial X_C\|,\|\partial Y_C\|\le 3\theta`$ in the sum norm for nonempty words. The partials $`X_{C,x},Y_{C,y}`$ decrease at least geometrically with length, and $`Y_{C,y}`$ never vanishes. There is a uniform bound on both partials of $`\log Y_{C,y}`$.
* With $`d_C=|Y_{C,y}(0,0)|`$, an input graph in (8) changes the output from $`Y_C(x,0)`$ by at most $`C_1d_C\sup|h|`$, also with derivatives on smaller disks. An extra letter $`A`$ at the input multiplies $`d_C`$ by a factor comparable to $`d_A`$. This comparison for two words has a constant independent of their lengths.

For verification, order the letters temporarily in actual application order and denote the intermediate coordinates by $`x_i,y_i`$ for $`0\le i\le k`$. The simultaneous update has Lipschitz constant $`2\theta`$ with ends fixed. First variations caused by changes of size at most 1 at the two ends have total norm summed over sites bounded independently of $`k`$. Indeed the update of the unknowns has column sums at most $`2\theta`$ as well as row sums at most $`2\theta`$, and the boundary forcing has bounded sum. This also gives the first partial bounds in sup norm. For constant incoming $`y_0`$ the slope $`q_i`$ of the output through letter $`i`$ obeys

```math
q_0=0,\quad q_i=Y_{i,x}+\frac{Y_{i,y} q_{i-1}X_{i,x}}{1-X_{i,y}q_{i-1}},\quad
 Y_{C,y}=\prod_{i=1}^k\frac{Y_{i,y}}{1-X_{i,y}q_{i-1}}. \tag{9}
```

All derivatives are evaluated at $`(x_i,y_{i-1})`$. The slopes stay below $`2\theta`$ and their recursion is contracting in the old slope, with bounded derivatives in the site variables. Thus the sum of their first variations is bounded too. Taking logarithmic derivatives in (9) proves the uniform distortion assertion. Reversing the two-ended equations gives the geometric bound for $`X_{C,x}`$. Formula (8) now proves the second bullet, or one may use the two-block formula

```math
Y_{CA,y}=\frac{Y_{C,y}Y_{A,y}}{1-X_{C,y}Y_{A,x}} \tag{10}
```

at the matching coordinates, with the input of $`A`$ fixed for the evaluation. Bounds for derivatives of graph differences also follow by Cauchy. Infinite words therefore define limiting graphs holomorphic in any common parameter domain. Convergence on compact subdisks is uniform over all completions of successively longer prefixes.

### The fixed pair and the visiting blocks

In the chart of $`p`$ use one long fixed local return and one excursion along a transverse homoclinic orbit padded on both sides by long fixed local returns. They can be chosen to satisfy the above letter estimates, with disjoint ranges of $`Y`$ for $`|x|,|y|\le1/2`$, contained in $`|Y|<1/10`$. To see this, at a transverse connection from a saddle to another, solve the fixed passage for incoming $`x`$ and outgoing $`y`$ as holomorphic functions of outgoing $`x`$ and incoming $`y`$ near $`(0,0)`$. The derivative of outgoing $`y`$ in incoming $`y`$ is nonzero by invertibility and transversality. For the homoclinic excursion its value of outgoing $`y`$ at the origin is some $`\beta_0\ne0`$. After $`l`$ final local periods its output is $`s_p^l(\beta_0+o(1))`$ by (1) with both pads long, while a longer pure local return has output $`o(|s_p|^l)`$. The derivative bounds, including the relative ones, follow as for the blocks below. Fix this pair **before** choosing the disk of Section 2.

Let $`K`$ consist of $`h(0)`$ for infinite words on this pair. It supports a probability as in Section 4 with some $`\gamma>0`$ uniform near the initial parameter. Indeed at the first differing letter the two graphs have uniformly separated values at all central input coordinates, even at different such coordinates. After a common prefix $`C`$, evaluation at 0 in (8) leaves separation at least $`c d_C`$. The function $`v\mapsto Y_C(0,v)`$ is univalent, because the actual iterate is injective and both final coordinates are then prescribed. Apply the lower distortion bound for univalent functions on a compact subdisk. By (10) each added letter of the fixed pair costs a factor at least $`\nu>0`$ in scale, so words differing by level $`j`$ have separation at least $`c'\nu^j`$ with $`0<\nu<1`$. Giving equal weights to the two letters proves the ball bound, decreasing the exponent if necessary.

Choose $`D_0`$ as in Section 4, $`P>D_0+10`$, and now choose the parameter on $`\mathcal T`$ and the marked saddles by Section 2. Fix a chain of transverse connections from $`p`$ through these saddles in order and back to $`p`$. Use $`l=\lfloor\epsilon_1 H\rfloor`$ periods at $`p`$ at both ends, and $`n_i`$ marked returns at the respective saddles as in (3). Choose $`\epsilon_1>0`$ so small that $`2\epsilon_1|\log |s_p||<\pi/2`$. Denote such a block by $`A`$. Uniformly for the time ranges in (3) we have

```math
\|X_A\|+\|Y_A\|=O(e^{-\delta H}),\qquad
 Y_{A,y}(x,y)=b_* s_p^{2l}\prod_{i=0}^m\sigma_i^{n_i}
 (1+O(e^{-\delta H})),\quad b_*\ne0 . \tag{11}
```

The constant $`b_*`$ can depend on the parameter and the fixed connecting maps but is independent of the visiting times. All the estimates hold with derivatives on smaller domains.

Here are details for concatenation. At every transition the two prescribed arguments are outputs of the neighboring long local passages, of size $`O(e^{-\delta H})`$. The two values produced by the transition at zero are in the interiors of the saddle charts, by choosing the connecting endpoints along the local axes. Substitute the fixed transition functions into the local passage equations. The update for the small arguments maps a small product of disks into itself and has exponentially small derivative because every local passage has that bound. Hence the matching data are holomorphic and exponentially close to their limiting values. To differentiate through the chain, (9) applies also to the individual fixed transitions: a long local step has outgoing slope exponentially small for bounded incoming slope, a transition has bounded outgoing slope for small incoming slope. Thus each denominator differs from 1 by an exponentially small amount. The transition numerators tend to their nonzero central derivatives, whose product is $`b_*`$, and the local numerators have relative estimates (1). This proves (11), including uniform relative derivative bounds by Cauchy. The same argument with a single fixed excursion proves the assertions about the fixed pair. If two selected cycles coincide one may still use a transverse connection with adjusted phases.

## 6. A second family of branches and an initial contact

Take $`H`$ sufficiently large, with further lower bounds specified in Sections 7–8. Use Section 3, then take the quadratic return (2) for the **first** tangency, transverse to $`\mathcal T`$ at the parameter selected in Section 2. For $`c`$ sufficiently near $`c_0`$ and the new return length sufficiently large, all the finitely many branches (6) give stable branches in the following sense. Use the chart $`(z,w)=(Z(v),w)`$ of the scaled return. Transport graphs of $`v`$ as a function of $`w`$ **backwards**, so that $`x=w,y=v`$ in (7a). For a forward passage of $`l_j`$ scaled iterates we prescribe the initial $`w`$ and the final $`v`$, and solve for final $`w`$ and initial $`v`$. At the singular limit these two outputs are $`0,B_j(v_{\rm final})`$. Thus by the implicit function theorem on compact subdisks we have letters $`S_j`$ with

```math
\|X_{S_j}\|\le r^2,\qquad
 \|Y_{S_j}(x,0)-v_j\|\le 2r^2,\qquad |Y_{S_j,y}|\asymp r . \tag{12}
```

We can require the perturbation from the singular branches in holomorphic norm to be less than $`r^2`$ on a slightly enlarged bidisk, since all return lengths have been fixed. This gives the derivative and relative derivative bounds in Section 5 by Cauchy and (6). All finite iterates are controlled by (2) on sufficiently large fixed compact sets. The fixed graph of a repeated symbol is a local stable manifold of a saddle: the fixed point persists by simplicity, the forward horizontal expansion in the original $`(z,w)`$ coordinates at the periodic point exceeds one while the other multiplier tends to zero, and the $`w`$ coordinate contracts along the invariant graph. This also follows directly from (7a) by fixing the incoming graph under (8).

We need a contact between an image of the unstable axis at $`p`$ and one of these stable graphs, with an isolated zero on some parameter disk. We give details since mere accumulation of orbits would not justify the parameter assertion.

Choose three distinct symbols with centers $`O(1/T)`$ from the origin by (5). Their inverse-branch fixed points, repelling for the **forward** polynomial returns, move holomorphically as three distinct points $`a_i(c)`$ on a small common disk about $`c_0`$. On every such disk the sequence $`P_c^n(0)`$ is nonnormal, being bounded at $`c_0`$ and tending to infinity on an open subset. Montel with these three moving targets gives

```math
P_{c_1}^{k}(0)=a_i(c_1)
```

for $`c_1`$ as close as needed to $`c_0`$ and $`k\ge1`$. The equality is isolated because it fails at escaping parameters. The critical point is not periodic at $`c_1`$ since the target is repelling. Hence $`P_{c_1}^k`$ has order exactly two at 0.

As in [Q67, Section 4], a repelling periodic point of $`P_{c_1}`$ has in its local expanding disk a regular preimage of 0: the backward orbit is dense in the Julia set and cannot hit 0 earlier. Continuing the repeller to a saddle of the finite return and forwarding its local unstable disk gives a graph $`w=h_c(z)`$ about 0 converging to zero on a uniform neighborhood. This follows by the contracting graph transform over the local expanding disk and then the fixed finite regular passage. Write $`g_c(w)`$ for the chosen stable graph in physical $`z`$ coordinates. Apply $`k`$ scaled iterates to $`(z,h_c(z))`$, obtaining $`(z',w')`$. The holomorphic difference $`z'-g_c(w')`$ tends to $`P_c^k(z)-a_i(c)`$ with derivatives. Its critical point in $`z`$ continues by the simple derivative zero. Thus the critical value has a zero near $`c_1`$ and is nonzero on a small surrounding circle by Rouché. At the zero the parametrized curve is immersed by invertibility, and the contact is quadratic.

Finally replace this incoming unstable piece by a piece of $`W^u(p)`$. At that finite contact use a transverse connection into the source saddle followed by many periods there and the same fixed finite extension. The inclination estimate (1) gives convergence on a common smaller parameter neighborhood, with derivatives, to the piece just used. In detail, the incoming crossing of its stable axis is $`y=L(x)`$, necessitating $`y=L(X(\bar x,y))`$ for the passage in (1), so the resulting graph tends to the unstable axis. The extension preserves convergence. If already on the required unstable manifold use it directly. Shrink the parameter disk about an isolated zero before making this approximation and use Rouché once more. We have now obtained an isolated quadratic contact of the required two pieces, with nonzero critical value on the boundary of a small parameter disk centered at a zero. Throughout, the scales (3), (11) and (12) are available: for fixed $`H`$ the allowed displacement in the original family can be prescribed first by taking $`N`$ in (2) sufficiently large.

Fix the finite passage from the $`p`$ chart to this contact and the stable chart there. The contact can be taken over $`|x|<1/8`$ on both input charts by extending the unstable passage back on the axis and using $`w'`$ near 0 on the stable side. Use a common local coordinate system $`(\xi,\upsilon)`$ there in which the two terminal curves are graphs over $`\xi`$ near the contact. At a zero, the critical value of their difference has the same zero condition as the one just used, because a double zero of the intersection equation is independent of parametrization and defining unit. After shrinking, simplicity of the critical point persists. We use a closed parameter polydisk whose first coordinate disk is the above slice, shrunk if necessary, with no boundary zeros on its circle for any of the other parameters. All graph constructions and estimates hold throughout this polydisk.

## 7. Transverse scales at the contact

We make explicit which constants can be taken independent of $`H`$. Use first a long prefix $`U`$ of local periods at $`p`$ (forward) and a long prefix $`V`$ of the chosen repeated symbol (backward). All words on either side will extend these prefixes at the **input** end. Write $`\mathcal F(t,z)`$ for the critical value in the terminal chart of the difference of the two graphs, using constant input graphs $`t,z`$ for the current words $`U,V`$. Graphs at the two inputs will also be allowed, using the notation $`\mathcal F[h,g]`$. Put $`F=\mathcal F(0,0)`$.

Let $`m_U,m_V`$ be the moduli of the terminal conversion factors at the initial exact contact, kept fixed for each side. More explicitly, if the terminal coordinate map is $`(a(x,y),b(x,y))`$ and the reference graph is $`y=h(x)`$, the factor is the modulus of

```math
b_y-\frac{b_x+b_yh'}{a_x+a_yh'}a_y
```

there, nonzero by invertibility and the graph projection. Define

```math
d= m_U |Y_{U,y}(0,0)|,\qquad e=m_V |Y_{V,y}(0,0)|.
```

These positive scales are defined afresh for each pair of words, using the same two factors. We may ensure

```math
|\partial_t\mathcal F|\asymp d,\qquad
 |\partial_z\mathcal F|\asymp e\qquad (|t|,|z|\le 2/5). \tag{13}
```

The comparison constants here and in the following estimates are uniform in $`H`$, after the initial prefixes have been taken sufficiently long and the parameter polydisk sufficiently small.

Indeed, constants of modulus up to $`1/2`$ and all allowed graph inputs yield graphs as close to the two reference outputs as desired in holomorphic norm on inner disks, by Section 5. Here the reference outputs are the unstable axis and the chosen periodic stable graph. Use repetitions of a fixed long pure return at $`p`$. Each reference output is invariant under its own prefix. The terminal maps, the graph neighborhoods, and the nonzero conversion factors may be very poorly conditioned for large $`H`$. For **fixed** $`H`$ choose the polydisk and the minimal prefix lengths so that all terminal graphs lie in the domains of the simple critical-point construction, both evaluating coordinates have modulus below $`1/4`$, and both conversion factors stay between half and twice their original moduli. Also preserve nonvanishing on the parameter circle of Section 6 for every completion, using the positive minimum for the reference curves. These are uniform requirements by convergence of the prefixes. One first chooses the circle, then the lengths. Further repetitions and extensions obey the same requirements.

Differentiating a critical value gives only the variation of the graph at the critical location, by stationarity. Regraphing at fixed $`\xi`$ gives precisely the indicated conversion factor multiplied by the variation in $`y`$ at fixed $`x`$. The logarithmic distortion bound of Section 5 gives (13). Further derivatives of either partial on smaller input disks are bounded by a constant times its own scale, by Cauchy. For an input graph perturbation of size $`\Delta`$ on the central disk, the change in critical value is at most $`C d\Delta`$ on the first side or $`C e\Delta`$ on the second. Indeed interpolate the graphs linearly in (8) and differentiate: the extra denominator $`1-h'X_{C,y}`$ is bounded away from zero. The same statement holds for a difference bounded only on the region where the evaluation in (8) occurs throughout the interpolation. These observations apply to graph inputs at either side and to any extended words.

In particular, appending a letter to one side multiplies its scale by a factor comparable to the modulus of that letter's central transverse derivative, independently of the terminal maps. For the fixed pair at $`p`$ there is a fixed positive lower bound on this factor, for the stable grid it is comparable to $`r`$, and for a visiting block it is comparable to

```math
|B_A|,\qquad B_A=b_*s_p^{2l}\prod_i \sigma_i^{n_i}.
```

This follows from (10). Arbitrarily long prefixes send their scales to zero. All constants above may be chosen before the large choice of $`H`$, since the branch bounds are uniform and the terminal factors have been absorbed into $`d,e`$.

## 8. Repeating the contact construction

Maintain the conditions

```math
|F|\le\eta e,\qquad \rho/K_0\le d/e\le \rho . \tag{14}
```

Choose $`\eta>0`$ sufficiently small for (13) and the local inversions below, then $`\rho>0`$ sufficiently small compared to $`\eta`$, and $`K_0`$ larger than twice the reciprocal of the lower bound on scale factors of the fixed pair, including its pure return. All are independent of $`H`$. They can be fixed before increasing $`H`$.

To initialize at the exact contact, take a sufficiently deep stable prefix. The reference stable input differs from 0 by $`O(1/T)`$ since its repeated symbol has center $`O(1/T)`$ and derivative $`O(r)`$. The unstable reference input is zero. Thus $`|F|\le C e/T`$ there. Make $`e`$ small enough that, starting at the minimal allowed pure unstable prefix, $`d/e>2\rho`$. Extend by pure returns until $`d/e`$ first falls below $`3\rho/4`$. By the lower factor bound the new ratio lies strictly inside the interval of (14). Both inequalities now hold on a nonempty open parameter set about that point. Keep the larger polydisk and its circle for later use.

At any parameter of this open set, consider a pair satisfying (14). Solve

```math
\mathcal F(t,z(t))=0,\qquad |z(0)|\le C\eta
```

near $`t=0`$. This is possible on a uniform small disk in $`t`$, with

```math
L=z'(0)=-\mathcal F_t(0,z(0))/\mathcal F_z(0,z(0)),\quad
 |L|\asymp d/e,\qquad z'(t)=L(1+O(|t|)).
```

Indeed (13) and its derivative bounds allow a fixed disk about 0 in the second input on which the derivative differs from its value at 0 by less than one quarter of its modulus, first at $`t=0`$ and then for small $`t`$. Rouché and differentiation give the claims. We take $`\eta`$ so small that $`|z(0)|<1/40`$.

**Inserting the visiting block.** Append $`A`$ behind $`U`$. For an input $`h`$ beyond $`A`$ coming from any infinite word on the fixed pair, let $`z_h`$ be the nearby constant second input required for zero critical value. Then

```math
z_h=z_A+L B_A\big(h(0)+O(e^{-\delta H})\big),\qquad |z_A|<1/20, \tag{15}
```

where $`z_A`$ is the cancellation value using input zero beyond $`A`$. The bound on $`z_A`$ follows by (11) and (13). For precision, with a constant $`t'`$ beyond $`A`$, the graph at the input of $`U`$ is $`Y_A(x,t')`$. It is exponentially small, and its derivative in $`t'`$ is $`B_A(1+O(e^{-\delta H}))`$ uniformly by (11). Interpolate from the zero graph at the input of $`U`$. The partial of the critical value for adding the constant function 1 there changes by $`O(d e^{-\delta H})`$, and the second input partial changes by $`O(e e^{-\delta H})`$. To see this, use the graph variation bound after (13) and Cauchy on a fixed disk in an added constant or in $`z`$. The shift of the solution in $`z`$ is $`O((d/e)e^{-\delta H})`$ by the same uniform inversion. Differentiating the cancellation equation thus gives derivative $`LB_A(1+O(e^{-\delta H}))`$ in $`t'`$. Integrate from 0 to $`h(0)`$. Replacing the constant $`h(0)`$ by $`h`$ costs at most $`C|B_A|e^{-\delta H}`$ in the graph, by (8), (11) and the uniform slope bound, because $`\|X_A\|`$ is exponentially small. This proves (15). In particular $`L`$ is independent of all the choices of times in $`A`$. We need no independence for $`z_A`$.

**Hitting the grid.** Use Section 4 for the set $`K`$ of the fixed pair. Choose times by (3) so that

```math
|\epsilon T L B_A-\zeta|\le H^{-6}.
```

Indeed the desired real part of the logarithm of $`\prod_i\sigma_i^{n_i}`$ is

```math
-2\pi H-2l\log|s_p|+D_0\log H+O(1),
```

between $`-3\pi H`$ and $`-\pi H`$ for large $`H`$, uniformly in (14). Thus (3) with $`P>D_0+10`$ suffices, and we use the corresponding fixed time bounds throughout. The estimates persist throughout our small parameter set: for fixed $`H`$ there are only finitely many time vectors and (3) allows twice its error. The ball bound of Section 5 is uniform so Section 4 can be applied at each parameter.

By (15), $`\epsilon T z_h`$ runs within $`o(H^{-4})`$ of the translated set $`\epsilon T z_A+\zeta K`$, in the sense that each point of the latter has such an approximation. Consequently one choice of $`h`$ has

```math
|z_h-v_j|\le C/(TH^4)=o(r)
```

for some center in (5). This is an allowed center since $`|z_A|<1/20`$ and $`H^{D_0}/T\to0`$. Append $`S_j`$ behind $`V`$. Using input zero there instead of the exact constant $`z_h`$ costs $`o(r e)`$ in the critical value, by (12)–(13) and the graph variation estimate. The new stable scale $`e'`$ is comparable to $`r e`$. The critical value with the infinite tail on the unstable side is therefore $`o(e')`$.

**Stopping the tail.** Immediately after $`A`$ the unstable scale divided by $`e'`$ is comparable to $`H^{D_0+2}`$, by the scale adjustment and $`|L|\asymp d/e`$. Retain the successive letters of the chosen tail until the unstable scale $`d'`$ first satisfies $`d'/e'\le\rho`$. There is such a time by geometric decay. At the first crossing $`d'/e'\ge\rho/K_0`$. Dropping the remaining infinite tail, using constant zero now, costs at most $`C d'`$ in the critical value by Section 7. Choose $`\rho`$ so small that $`C\rho<\eta/2`$. For large $`H`$ the new words again satisfy (14). All the little-oh estimates used to obtain this step are uniform over the current words. Thus a single finite choice of $`H`$ works for arbitrarily many steps.

## 9. Why the whole open set lies in the bifurcation locus

Fix any parameter in the open set obtained at initialization. The nested words give limiting graphs, and (14) gives zero critical value there since $`e\to0`$. Fix the resulting two infinite itineraries while varying parameters on the **larger** polydisk. Their graphs and the simple critical point are holomorphic by uniform convergence on smaller neighborhoods. On the parameter circle with the other coordinates held fixed their critical value never vanishes by Section 7. Thus the zero just found is isolated on that slice.

Complete successive finite prefixes instead with the true unstable axis of $`p`$ and the chosen periodic stable graph. These give pieces of actual saddle manifolds under the prescribed finite iterates, converging to the same limit graphs. Their critical values have zeros approaching the given one by Hurwitz, and the zeros are isolated by the same boundary condition. They give nonpersistent quadratic saddle tangencies. By [DL, Corollary 3.6] weak stability would force such intersections to persist. The approximating parameters therefore lie in $`B`$, and $`B`$ is closed in the dissipative parameter space.

Every parameter of our open set belongs to $`B`$. The initial neighborhood was arbitrary, which proves the result.

## References

* [Q66] Q. Qian, [Dissipative continuation and density](https://github.com/QingyunQian/OpenProblemHunter/blob/4feb4f5ea951084fee13cd5caedf5c3f9abb9770/problems/PC-013466-solution/proof.md), Sections 1–8.
* [Q85] Q. Qian, [Independent quadratic contacts](https://github.com/QingyunQian/OpenProblemHunter/blob/5394f30f3e499190f36eb408df0dd90d5a022c4b/problems/PC-008385-solution/proof.md), Sections 1–5, starting after the initial contact, and [Q84, two local visits](https://github.com/QingyunQian/OpenProblemHunter/blob/abd709f041d00ca3de57680039e964cb71c8e8ab/problems/PC-008384-solution/proof.md).
* [Q67] Q. Qian, [A quadratic return and stable graphs](https://github.com/QingyunQian/OpenProblemHunter/blob/0f25866d1039b751058d0b74b2c6bd51868e3163/problems/PC-013467-solution/proof.md), Sections 1, 2 and 4.
* [S] M. Shishikura, [The Hausdorff dimension of the boundary of the Mandelbrot set and Julia sets](https://arxiv.org/abs/math/9201282), Sections 4–6, especially Lemma 6.2 and the return diagram.
* [KMW] D. Kleinbock, G. Margulis and J. Wang, [Metric Diophantine approximation for systems of linear forms via dynamics](https://arxiv.org/abs/0904.2795), Theorem 2.1.
* [DL] R. Dujardin and M. Lyubich, [Stability and bifurcations for dissipative polynomial automorphisms of the plane](https://arxiv.org/abs/1305.2898), Corollary 3.6 and transverse connections.
* [BHI] G. Buzzard, S. Hruska and Yu. Ilyashenko, [Kupka–Smale theorem for polynomial automorphisms of C²](https://www.math.purdue.edu/~buzzard/papers/ks29sep03.pdf), Theorem 1.1.
* [D] R. Dujardin, [Degenerate homoclinic bifurcations in complex dimension 2](https://arxiv.org/abs/2306.08160), Corollaries A.2 and A.3.
* [ALZ] A. Avila, M. Lyubich and Z. Zhang, work announced in [Zhang's 2023 DynamIST talk](https://dynamist.pages.ist.ac.at/newhouse-phenomenon-in-the-complex-henon-family/). Prior announcement, not used as a proof input.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
