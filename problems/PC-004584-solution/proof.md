# A uniform weak-coupling formula on the local-spacing scale

The answer is a **deformed action-lattice pair sum**, with a controlled test-function error. It keeps the small divisors of the *free level differences* in the arguments of the correlation function, without dividing by them. There need not be a universal curve independent of the one-body spectrum. I give a nonvanishing limiting change on an explicit subsequence, including a case with no diagonal interaction.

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
