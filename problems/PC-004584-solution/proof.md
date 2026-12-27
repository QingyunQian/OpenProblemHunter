# A uniform weak-coupling formula on the local-spacing scale

The answer is a **sum of phase-space slice integrals over near-resonant transfers** under condition (A), with a normal-form estimate also valid without that condition, with a controlled test-function error. It keeps the small divisors of the *free level differences* in the arguments of the correlation function, without dividing by them. There need not be a universal curve independent of the one-body spectrum. I give a nonvanishing limiting change on an explicit subsequence, including a case with no diagonal interaction.

## Bulk statistic

Let $`d=L-1`$, $`x=n/N`$ in the occupation simplex $`\sum x_i=1`$, and $`h_0=\epsilon\cdot x`$. Use the coordinate volume $`dx_1\cdots dx_d`$ there. Fix an interior energy $`e`$ away from the one-body knots. Write



```math
\rho=\int\delta(e-h_0(x))\,d^dx,\quad
 \Delta=(\rho N^{d-1})^{-1},\quad
 W=\sqrt N,\quad M=W/\Delta .
```



Units are fixed throughout. Any constant multiple of $`W`$ works. Take a real compactly supported Lipschitz window $`w`$ with $`\int w^2=1`$, and a compactly supported Lipschitz test function $`\varphi`$. Define



```math
R(E)=\frac{1}{M}\sum_{a\ne b}
 w((E_a-Ne)/W)w((E_b-Ne)/W)
 \varphi((E_b-E_a)/\Delta).
```



This is a smoothed local two-level measure without the self term. The result holds for all such fixed tests. It does not require a pointwise density for delta peaks. $`\Delta`$ is the central Weyl mean spacing. Indeed the Riemann sum for the squared free window equals $`M(1+O(W/N+1/W))`$: variation of the smooth slice density gives the first error, and cells of size $`1/N`$ intersecting the strip have total volume $`O(W/N)`$ with window variation $`O(1/W)`$ there. Perturbations with $`N|g|=o(W)`$ preserve the leading count by the operator norm bound. I use the same reference units and normalization for both spectra. A smooth change of the **central Weyl density** by relative $`O(g)`$ gives only $`O(N^{d-1}|g|)`$ additional error at the first scale below by the pair count in the proof.

## Result

Put $`H=H_0+gU`$, with $`U`$ including the $`1/N`$ of the question. At first order set



```math
D(n)=\frac{1}{N}\sum_{\{i,j\}=\{k,l\}} V_{ijkl}\,n_i(n_j-\delta_{ij}),
 \qquad E^{[1]}(n)=\epsilon\cdot n+gD(n).
```



The braces denote equality of multisets, with the original sums over ordered indices. Then



```math
R(E_{\rm exact})-R(E_{\rm free})
 =
 R(E^{[1]})-R(E_{\rm free}) + O(N^{2d-1}|g|^2).
```



In particular $`g=\tau N^{-d}`$ for bounded $`\tau`$ moves generic levels on the spacing scale and the error is $`O(\tau^2/N)`$. This is an absolute error. Symmetries or the chosen test can kill the leading change. The principal symbol $`D/N`$ is the torus average of the interaction at actions $`x`$, obtained by replacing $`a_i/\sqrt N`$ by $`\sqrt{x_i}e^{i\theta_i}`$ and independently averaging the angles. I kept the exact falling factorials, since multiplying even small individual spacing errors by clustered pair counts can be costly.

More generally compute diagonal polynomials $`D_j`$ by the recursion below. For **any fixed** $`r`$,



```math
E^{[r]}(n)=\epsilon\cdot n+\sum_{j=1}^r g^j D_j(n),\qquad
 |R(E_{\rm exact})-R(E^{[r]})|
 \le C_r N^{2d-1}|g|^{r+1}
```



when $`g`$ is sufficiently small and $`N|g|^{r+1}\le C\Delta`$. This allows a first nontrivial diagonal term of order $`s`$ at $`g=O(N^{-d/s})`$ by retaining through $`r=2s-1`$. The energy displacement statement at that scale presumes the lower orders vanish or have been accounted for. A scalar shift can instead be removed by recentering. For example the second coefficient is



```math
D_2(n)=\sum_{m\ne n:\ U_{mn}\ne0}
 \frac{|U_{mn}|^2}{\epsilon\cdot(n-m)} .
```



For a fixed order no all-spectrum nonresonance constant is needed.

## Proof of the uniform error

Call $`N`$ times a bounded-coefficient polynomial in $`a_j/\sqrt N,a_j^\dagger/\sqrt N`$ an extensive polynomial, restricting to fixed degrees and number-preserving monomials. Each has norm $`O(N)`$ on the $`N`$-particle sector, as the intermediate sectors in every monomial are within bounded distance of $`N`$. A commutator of two is again extensive: after cancellation of their products with no contraction, every term carries at least one $`1/N`$ from the scaled commutation rule. This bound also holds for any fixed number of nested commutators. It is the semiclassical power counting with effective Planck constant $`1/N`$.

Decompose an extensive coefficient $`P`$ according to occupation transfer $`q`$, writing $`P=\sum P_q`$. Then $`[H_0,P_q]=(\epsilon\cdot q)P_q`$, and $`\sum q_i=0`$. At each fixed degree only finitely many $`q`$ are possible, so for $`q\ne0`$ the divisors are bounded away from zero uniformly in $`N`$. The generator



```math
S(P)=\sum_{q\ne0}\frac{P_q}{\epsilon\cdot q}
```



is extensive and anti-Hermitian for Hermitian $`P`$. Its commutator with $`H_0`$ is $`-P+P_0`$. At order $`j`$ take $`P`$ to be the current coefficient of $`g^j`$ and conjugate by $`\exp(g^j S(P))`$. Retain the ordinary commutator series through order $`r`$. This leaves earlier coefficients unchanged and sets $`D_j=P_0`$. At second order the diagonal is $`\tfrac12[S(U),U-U_0]_0`$, giving the displayed expression.

The Taylor remainder for conjugating a retained term has integral form bounding it by the norm of the first omitted nested commutator times the corresponding power of $`|g|`$ divided by its factorial, since the outside conjugations are unitary. Previous remainders remain bounded under conjugation. Thus the final remainder has norm $`\le C_r N|g|^{r+1}`$ even if $`N|g|`$ is large. No expansion in the norm of the generator was assumed. Sorting both spectra and using the Hermitian eigenvalue perturbation bound now matches them within this error, denoted by $`\delta`$. A matched label need not be the adiabatic continuation of its free occupation state.

Each $`D_j`$ on the lattice is $`N`$ times a bounded-degree polynomial of $`x`$ with uniformly bounded coefficients, by normal ordering and falling factorials. Fix $`d-1`$ occupations and vary the remaining independent occupation, compensating in mode $`L`$. The increment of $`E^{[r]}`$ is a fixed nonzero one-body difference plus $`O(g)`$, so this sequence is uniformly monotone. Consequently the enlarged bulk window contains $`O(W N^{d-1})`$ entries. For each, an interval of size $`O(\Delta+\delta)`$ contains at most $`O(N^{d-1})`$ possible partners. This includes all active pairs of either sorted spectrum when $`\delta=O(\Delta)`$. Each summand differs by at most $`C(\delta/\Delta+\delta/W)`$, proving the result. This argument permits arbitrarily close distant-action free levels.

If $`|\epsilon\cdot q|\ge c\|q\|^{1-d}`$ for nonzero allowed integer transfers and the truncated level shifts are $`O(\Delta)`$, each such interval has only $`O(1)`$ partners by free separation. The bound improves to $`O(N^d |g|^{r+1})`$. In that case the principal torus average alone suffices at first scale, and the principal second-order symbol suffices at $`g=O(N^{-d/2})`$ when $`D_1=0`$.

## A large-N expression with no sum over occupations

Here is a more explicit asymptotic for **every** compactly supported Lipschitz test above, every fixed $`L\ge3`$, and independently of the subsequence. Suppose for some $`0\le\eta<1/2`$ and $`c>0`$ that


```math
|\epsilon\cdot q|\ge c\|q\|_\infty^{1-d-\eta},\qquad
 0\ne q\in\mathbb Z^L,\quad \sum q_i=0 . \tag{A}
```


For $`\eta>0`$ this holds for almost all energy vectors. In any bounded box the forbidden slab for a transfer of size $`Q`$ has volume $`O(Q^{-d-\eta})`$ at constant one, and there are $`O(Q^d)`$ transfers in a dyadic annulus. Summability and exclusion of exact resonances allow the finitely many exceptions to be absorbed into $`c`$. The case $`\eta=0`$ includes $`(0,1,\alpha,\ldots,\alpha^{d-1})`$ for a real algebraic integer of degree $`d`$, by taking the field norm and bounding the other conjugate factors by $`O(Q)`$.

Let $`S`$ be the simplex, $`d\mu_e=\delta(e-h_0)d^dx/\rho`$ and $`F(x)=\sum_{\{i,j\}=\{k,l\}} V_{ijkl}x_i x_j`$. Put $`g=\tau N^{-d}`$, $`|\tau|\le T_*`$, $`\beta=\rho\tau`$ and $`t_q=\rho N^{d-1}\epsilon\cdot q`$. Take a fixed $`A`$ larger than the support radius of $`\varphi`$ plus $`2\rho T_*\|F\|_\infty+1`$. Sum only over transfers in (A) with $`\|q\|_\infty\le N`$ and $`|t_q|\le A`$. Define $`u=q/N`$ for each. Then


```math
R(E_{\rm exact})=
 \sum_q\int_{S\cap(S-u)}
 \varphi\!\left(t_q+\beta[F(x+u)-F(x)]\right)\,d\mu_e(x)
 +O(N^{-1/2+\eta}). \tag{B}
```


For the **change**, subtract $`\varphi(t_q)`$ inside each integral and use the same error. For $`\varphi`$ with Lipschitz first derivative that error for the change is $`O(|\tau|N^{-1/2+\eta})`$. In particular the differential first-order signal is the integral sum with integrand $`\rho\tau\varphi'(t_q)[F(x+u)-F(x)]`$, up to $`O(|\tau|N^{-1/2+\eta}+\tau^2N^\eta)`$. Vanishing signals cannot be resolved by an absolute error of the same size. No equidistribution assumption on the microscopic gaps has been made.

**Proof.** The transfer list has size $`O(N^\eta)`$ by applying (A) to differences of two listed $`q`$'s. For each possible occupation the same bound counts possible partners in a fixed enlarged spacing interval. The normal form above and $`D_1/N=F+O(N^{-1})`$ match the exact multiset to energies $`\epsilon\cdot n+\tau N^{1-d} F(n/N)`$ with error in spacing units $`O(|\tau|/N+|\tau|^2 N^{-d})`$. Thus the error after summing is $`O(|\tau|N^{-1+\eta})`$. Transfers outside the list cannot enter the support for large $`N`$. The two windows can be replaced by the common squared free window at $`n`$, at cost $`O(N^\eta\Delta/W)`$, since each shift and each included bare gap is $`O(\Delta)`$. For the difference of statistics first remove just the interaction in the windows at cost $`O(N^\eta|\tau|\Delta/W)`$. The free product then multiplies a test difference of size $`O(|\tau|)`$, so replacing that product by the square also has this smaller error.

For a retained $`q`$, feasibility of both occupations is exactly $`x_i\ge c_i=\max(0,-u_i)`$ for every coordinate including the dependent one. This is a translated simplex, possibly empty or collapsed. With $`h=W/N`$, write $`f_q`$ for the test integrand. The remaining normalized sum is a mesh-$`1/N`$ quadrature for


```math
\frac{1}{\rho h}\int_{x_i\ge c_i}
 w^2((h_0-e)/h)\, f_q(x)\,d^dx .
```


The strip has volume $`O(h)`$, the integrand before the prefactor has Lipschitz norm $`O(1/h)`$, and cubes cut by any moving face have total volume $`O(1/N)`$. This gives error $`O(1/W)`$ uniformly even for degenerating intersections. The slice integral of $`f_q`$ is uniformly Lipschitz in slice energy: translate parallel hyperplanes into one another in a fixed transverse direction, extending $`f_q`$ to a bounded neighborhood by the same formula. The support changes only in strips of width proportional to the translation around the finitely many facet planes within the slice. Every facet normal projects to a nonzero vector there, since $`d\ge2`$ and the one-body energies restricted to each face are nonconstant. The strip volume *in the slice* is therefore bounded by a constant times the translation. This argument also covers birth and disappearance of a slice. Coarea and $`\int w^2=1`$ give the desired integral with error $`O(h)`$. Summing proves (B). For the test difference the sup and Lipschitz norms are both $`O(|\tau|)`$ if $`\varphi'`$ is Lipschitz, by the integral mean-value formula. This proves the stronger bound.

If $`D_1,\ldots,D_{s-1}`$ vanish identically, take $`g=\tau N^{-d/s}`$, $`F=\lim D_s/N`$ and $`\beta=\rho\tau^s`$. Normal ordering gives this polynomial limit with coefficient errors $`O(1/N)`$. The remainder after order $`s`$ now costs $`O(N^{-d/s})`$ per level in spacing units. The same proof gives an error $`O(N^\eta(N^{-1/2}+N^{-d/s}))`$ for bounded $`\tau`$, hence a vanishing error for $`\eta<\min(1/2,d/s)`$. This includes pure pair hopping at the second scale.

### Finite-window variant and four modes

For $`C^{1,1}`$ windows and tests, keep the last volume integral and extend **all** lower face bounds to $`c_i-1/(2N)`$, using the polynomial extension. This variant costs only $`O(N^{-1+\eta})`$ total error at first scale. To see this, tile with centered occupation cubes. A boundary cube intersecting the strip lies within $`O(1/N)`$ of a face and within $`O(h)`$ of the energy slice. The two normals are independent, hence the union has volume $`O(h/N)`$. The same estimate controls shifting the faces. On other cubes midpoint cancellation and a gradient Lipschitz constant $`O(h^{-2})`$ give normalized error $`O(W^{-2})`$. The extension need not tile the dependent face exactly.

As a check with many active transfers, take $`(0,1,t,t^2)`$ with $`t=\sqrt[3]2`$, $`e=.84`$, $`\rho=e^2/4`$, $`F=x_4^2`$, $`\tau=2`$ and $`\varphi(v)=(1-v^2/2.5^2)_+^2`$ with the window below. Write $`m=1-\sum c_i`$, $`z=x_4-c_4`$ and $`b=e-\epsilon\cdot c-t^2 z`$. Eliminating $`x_2`$ leaves length $`[b/t-\max(0,(b+z-m)/(t-1))]_+`$ in $`x_3`$, with $`0\le z\le(e-\epsilon\cdot c)/t^2`$. Thus a one-dimensional integral per transfer suffices, with a further window average for the centered variant. In this example one can use the sharper transfer cutoff $`2.5+\rho|\tau|`$ from the range of $`F`$ on $`S`$. The exact comparison keeps the falling factorial.

|$`N`$|exact free / interacting|central slice (B)|centered finite window|
|---:|---|---|---|
|32|2.5610 / 2.5565|1.8530 / 1.8478|2.5709 / 2.5662|
|81|2.2017 / 2.2000|1.9324 / 1.9307|2.2032 / 2.2014|
|160|1.9701 / 1.9733|1.8383 / 1.8414|1.9705 / 1.9738|
|211|1.9347 / 1.9356|1.8354 / 1.8364|1.9349 / 1.9358|

The absolute free baseline shows sizable boundary sensitivity. At 211 the simpler central-slice error on the **change** is about .000092. [check.py](check.py) reports all six sizes, with both signs of the gaps. The centered test uses 24-point quadrature in the window and adaptive slice integration, so the table is a numerical illustration of the bounds.

## A limiting signal and direct spectral test

Use three modes with energies $`(0,1,p)`$, $`p=(1+\sqrt5)/2`$, $`e=3/4`$, $`\rho=e/p`$. Set $`N=4F_k`$ for odd Fibonacci indices, $`F_1=F_2=1`$. For this quadratic irrational the stronger separation assumption follows by multiplying an integer linear form $`a+bp`$ by its conjugate: the product is a nonzero integer and the conjugate is $`O(|a|+|b|)`$.

Let $`W=\sqrt N/3`$, $`w(x)=\sqrt{315/256}(1-x^2)_+^2`$ and $`t_0=4\rho/\sqrt5`$. With $`s=t-t_0`$ use



```math
\varphi(t)=(1+10s)\left[1-\left(\frac{(|s|-.04)_+}{.04}\right)^2\right]_+^2 .
```



Only one transfer contributes asymptotically. In coordinates $`(n_2,n_3)`$ it is $`u_k=(-F_{k+1},F_k)`$ since $`pF_k-F_{k+1}=p^{-k}`$ for odd $`k`$. To see isolation, write any transfer as $`a u_k+b u_{k+1}`$ in this unimodular integer basis. Its free unfolded gap tends to $`t_0(a-b/p)`$ for fixed $`a,b`$, and the third-mode displacement divided by $`N`$ tends to $`(a+pb)/4`$. The bounded gap and bounded displacement force $`a,b`$ bounded since the limiting linear map is nonsingular. Feasibility requires $`|a+pb|\le4\rho`$ in the limit. In the examples below the absolute change of any unfolded gap is less than $`.08+o(1)`$. Hence $`|a-b/p-1|\le .16/t_0<.2`$, forcing $`|b|\le1`$ by subtraction. Neither $`b=1`$ nor $`-1`$ works, so $`a=1,b=0`$.

Take pair hopping $`U_{\rm hop}=0.7[(a_3^\dagger)^2 a_1^2+(a_1^\dagger)^2 a_3^2]/N`$. The two tests are

1. Add $`(a_3^\dagger)^2a_3^2/N`$ to $`U_{\rm hop}`$, $`g=.15/N^2`$. Then $`\lambda=.15`$ and $`f(y)=y^2`$, $`y=n_3/N`$.
2. Use only $`U_{\rm hop}`$, $`g=.4/N`$. Then $`\lambda=.16`$ and $`f(y)=2(0.7)^2 yz(y-z)/p`$, with $`z=1-e+(p-1)y`$. This follows from $`D_2`$ above: its numerator in units $`.7^2/N^2`$ over the common denominator $`2p`$ is


```math
n_3(n_3-1)(n_1+1)(n_1+2)-n_1(n_1-1)(n_3+1)(n_3+2).
```



In either case the limiting unfolded displacement of one level in the bulk is $`\rho\lambda f(y)`$. The claimed gap bound follows from $`0\le y^2\le1`$ or $`|yz(y-z)|\le1/4`$ using the actual two action fractions. Corrections are $`o(1)`$ by the stronger error bound. Thus



```math
\lim R = \frac{1}{\rho}\int_0^{\rho-1/4}
 \varphi\!\left(t_0+\rho\lambda[f(y+1/4)-f(y)]\right)\,dy .
```



Indeed $`y`$ on the free slice ranges from 0 to $`\rho`$, and feasibility of the displaced state cuts off its top quarter in absolute action units. Both first-mode fractions remain positive. At each interior $`y`$, summing the window product over $`n_2`$ gives $`W(1+o(1))`$ uniformly off the shrinking boundary strips since the window contains many lattice points and the gap is $`O(1/N)`$. The boundary strips have vanishing relative weight. The remaining sum is a Riemann sum. In the free case set $`\lambda=0`$.

| statistic | free | with diagonal term | pure hopping |
|---|---:|---:|---:|
| limiting sum | .460655 | .497771 | .458305 |
| direct spectrum at $`N=356`$ | .465664 | .502909 | .463289 |

The interaction-induced changes converge faster here than the raw window statistics. [check.py](check.py) diagonalizes the exact tridiagonal blocks of fixed $`n_2`$ and third-mode parity, compares with both normal forms and evaluates the limiting integrals. [Output](output.txt) includes smaller sizes. The arithmetic choice makes the leading changes explicit. The general pair sum applies without that choice. No limit at fixed nonzero coupling or chaotic universal form factor is inferred.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
