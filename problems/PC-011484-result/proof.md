# A dimension-free dissipation floor above 2.47031 for the reversible renewal benchmark

I address the unrestricted full-law infimum. I give a convergent exact-statistics procedure, an all-model joint boundary and internal cost certificate and sharp leading behavior for the renewal family near equilibrium. General finite attainment remains open.

For the time-symmetric benchmark $`P_{1/20}`$ I obtain $`V>2.4703129796`$, compared with the published floor 0.1025 and the upper example below 2.736108. For $`0<q<1`$ the floor is $`[2(1-q)\log(1/q)+2(1-q)^2/(1+q)]/3`$. The observed path irreversibility is zero throughout this family.

## The observable data

Take a nontrivial observed set $`B`$ (a union of labels). Let $`r`$ be its stationary entry rate, $`\tau`$ the duration of a visit sampled at entry, $`m=\mathbb E\tau`$, $`M=\mathbb E\tau^2/2`$, and $`f_0`$ the right limit at zero of its density. Use natural logs and entropy units with $`k_B=1`$. No independence of successive visits is required.

In any finite realization restrict the generator to $`B`$, calling the killed matrix $`S`$. Write $`a_i`$ for the stationary fraction of entrances landing at $`i`$, $`b_i`$ for the fraction of departures made from $`i`$, and $`\beta_i=\pi_i/r`$ inside the set. Put $`e=-S1`$ and $`u=(-S)^{-1}1`$. Irreducibility ensures transience. With row-vector conventions for $`a,b,\beta`$, stationarity and the Markov property give


```math
a=\beta(-S),\quad b_i=\beta_i e_i,\quad
m=\sum_i\beta_i=au,\quad M=\beta u,\quad f_0=\sum_i a_i b_i/\beta_i .
```


Indeed the visit survival is $`a\exp(St)1`$. These formulas apply even to a hidden architecture with memory in the other block.

## Boundary and internal costs per visit

Write $`T_i=(a_i+b_i)/2`$, $`\delta_i=(a_i-b_i)/(2T_i)`$ on the positive support of $`T`$, $`z=\sum T_i\delta_i^2`$, $`x_i=\sqrt{1-\delta_i^2}`$. Bidirectional edges imply $`|\delta_i|<1`$. By log-sum on boundary edges grouped by their endpoint in $`B`$, the boundary entropy per visit is at least


```math
J=\sum_i(a_i-b_i)\log(a_i/b_i)=\sum_i T_i\,4\delta_i\operatorname{atanh}\delta_i .
```


Also


```math
\sum_i T_i x_i=\sum_i\sqrt{a_i b_i}\le\sqrt{m f_0}
```


by Cauchy-Schwarz. The central issue is to charge the **inside** of the set as well, without counting boundary edges twice.

Let $`L_{ij}=\beta_i w_{ij}`$ for internal edges and let $`I`$ be their actual entropy per visit. Define


```math
D=\tfrac12\sum_{i<j}(L_{ij}+L_{ji})(u_i-u_j)^2,\qquad y=Tu .
```


Expansion gives $`D=M-\sum_i T_i u_i^2`$. In fact the quadratic form $`\sum_i\beta_i u_i(-Su)_i`$ equals $`M`$. Its internal row-minus-column imbalance is $`a_i-b_i`$, and adding the killing diagonal gives the boundary term $`T_i`$. Furthermore


```math
2(m-y)=(a-b)u=\sum_{i<j}(L_{ij}-L_{ji})(u_i-u_j).
```


Use $`(v-w)\log(v/w)\ge2(v-w)^2/(v+w)`$ and Cauchy-Schwarz on this last sum. Independently use $`\sum T_i\delta_i=0`$ on the boundary. The resulting inequalities are


```math
I D\ge4(m-y)^2,\qquad (m-y)^2\le z(M-D-y^2).
```


Suppose $`M<m^2`$. Then $`y\le\sqrt M<m`$, so $`D,z>0`$. Since $`(M-y^2)/(m-y)^2`$ is maximized at $`y=M/m`$, putting $`R=M/(m^2-M)`$ yields


```math
Rz>1,\qquad I\ge g(z):=\frac{4z}{Rz-1}.
```


In particular the full dissipation is at least $`r[J+g(z)]`$, with the same boundary imbalance in both terms. Entropy production on edges outside $`B`$ was simply dropped.

## A closed observable certificate

Set $`x_*=\sqrt{m f_0}<1`$ and $`a_*=1-x_*^2`$. When $`M<m^2`$ and $`Ra_*\ge2`$ the following bound holds


```math
V(P)\ \ge\ r\left(4\sqrt{a_*}\operatorname{atanh}\sqrt{a_*}+g(a_*)\right).
```


To verify it take the supporting line to $`g`$ at $`a_*`$ with slope $`-\lambda=-4/(Ra_*-1)^2`$. The function of $`x\in(0,1]`$


```math
\phi(x)=4\sqrt{1-x^2}\operatorname{atanh}\sqrt{1-x^2}-\lambda(1-x^2)
```


is convex. Writing $`d=\sqrt{1-x^2}`$, its second derivative is $`4(d/(1-d^2)-\operatorname{atanh}d)/d^3+2\lambda>0`$. We use this certificate under the additional condition $`\lambda\le4`$ (equivalently $`Ra_*\ge2`$), which ensures it is decreasing since the derivative of $`4\sqrt t\operatorname{atanh}\sqrt t`$ with respect to $`t`$ is at least four. Thus $`J+I\ge g(a_*)+\lambda a_*+\sum T_i\phi(x_i)\ge g(a_*)+\lambda a_*+\phi(x_*)`$. For clarity, the closed certificate here requires $`M<m^2`$, $`m f_0<1`$ and $`Ra_*\ge2`$ together. For other data the earlier joint inequalities remain applicable under their stated conditions. Taking $`\lambda=0`$ and omitting $`g`$ gives the boundary-only term whenever $`m f_0<1`$.

## Reversible records with a large hidden cost

Use Aznagulov's alternating renewal family with an exponential $`A`$ visit of rate $`s=1+q`$ and $`B`$ transform


```math
\widehat f_q(p)=\frac{(2q/s)p+c}{p^2+2sp+c},\quad c=1+q+q^2,\quad 0<q<1 .
```


Stationary alternating renewal with independent visits is time-reversal invariant by length biasing the visit at the origin and placing the origin uniformly in it. Yet $`r=s/3`$, $`m=2/s`$, $`M=3/c`$, $`f_0=2q/s`$ give $`a_*=(1-q)^2/s^2`$ and $`Ra_*=3`$. Hence $`g(a_*)=2a_*`$. For the unrestricted infimum we obtain


```math
\frac{2(1-q)\log(1/q)+2(1-q)^2/(1+q)}3
\ \le V(P_q)\le (1-q)\log(1/q).
```


The upper bound is the three-state cycle with clockwise rate one and counterclockwise rate $`q`$, merging two states into $`B`$. Stationarity is uniform and the two-state killed matrix has diagonal $`-s`$ and off-diagonals $`1,q`$. This also checks the transform. In particular $`V(P_q)/(1-q)^2\to1`$ as $`q\uparrow1`$ and the gap to the three-state upper cost is $`O((1-q)^4)`$.

For $`q=1/20`$ the rational series certificate in the script gives the lower endpoint between 2.4703129796 and 2.4703129797. The sharper upper cost below 2.736108 is **as reported** for the rational six-phase construction in Proposition 11 of arXiv:2609.14623. That paper's Table 1 gives the earlier certified lower figure 0.1025. The new floor is independent of the phase count and of the magnitude of the rates.

For this particular family one can always reduce an unrestricted competitor to a single reset state without increasing cost. Merge all of $`A`$ into one state of mass $`\pi(A)`$ with outgoing rates $`r a_i/\pi(A)`$ and incoming rates $`e_i`$ from $`i`$. Keep $`S`$. The stationary flux equations hold, the $`B`$ entrance distribution and dwell law are unchanged, and the $`A`$ visit is exponential with the required rate. Regeneration makes the full observed law exact. Internal $`A`$ costs disappear and the boundary cost decreases by log-sum. The new graph is irreducible by contraction. Thus unrestricted and reset infima coincide, including equivalence of finite attainment. This reduction requires the target's renewal and exponential assumptions, unlike the lower bound.

## A convergent procedure for general finite-source laws

Here is also a value characterization from full-law data with a precise input convention. It uses exact finite time derivatives, without requiring a known dimension of the source. Assume rational or real algebraic data for an ordinary effective algorithm, or access to exact ordered-field comparisons for general coefficients.

Use the alphabet of the generator $`Q`$ and the diagonal label projectors $`D_y`$. Observable coefficients are $`\pi W1`$ for matrix words $`W`$ in this alphabet. Indeed the derivatives of stationary joint probabilities at zero intervening lags give words of the form $`D_{y_0} Q^{j_1} D_{y_1}\cdots Q^{j_k}D_{y_k}`$. Adjacent projectors multiply directly, leading and trailing generator factors vanish by stationarity and normalization, and the empty coefficient is one. Conversely these coefficients determine all observation probabilities by analyticity.

At stage $`k`$ enumerate every connected bidirectional support and surjective labeling with at most $`k`$ states. Bound present rates in $`[1/k,k]`$ and stationary probabilities below by $`1/k`$. Enforce stationarity, normalization and agreement of all coefficients through word length $`2k`$. These are compact semialgebraic tests. Minimize entropy on the union to absolute accuracy $`1/k`$, outputting infinity for an empty stage. This can be done by uniform polynomial approximation of the logarithms of positive edge fluxes in $`[1/k^2,k]`$ followed by real quantifier elimination and bisection. For instance expand $`\log x=2\sum_{j\ge0}v^{2j+1}/(2j+1)`$ with $`v=(x-1)/(x+1)`$ and bound the tail by a geometric series using the endpoint maximum of $`|v|`$. Take each logarithm accurate to $`1/(10k^4)`$ and reserve half the budget for minimization.

If a true realization has dimension $`d`$, for every $`k\ge d`$ all surviving models give the exact law. The difference of the two word series has a block-diagonal representation of dimension at most $`k+d`$. Spans of the columns generated from the final vector by words of successively increasing lengths stabilize by length $`k+d-1`$, since equality at one step gives invariance under all letters. The initial row therefore kills every word once it kills that prefix. Finally every fixed competitor eventually satisfies the expanding caps. The stage answers converge to $`V(P)`$ even if no finite minimizer exists. This is a limit procedure, without a stopping modulus. It is not a claim about inference from finitely many noisy samples.

Observed relative entropy rate remains a lower bound by data processing and can be combined by maximum with the new certificates. The unresolved part is finite attainment without a dimension cap, including for the benchmark. Neither convergence nor the narrow bracket decides that issue.

## Context and sources

I use the law and upper constructions of Aznagulov, arXiv:2609.14623, Corollary D.1, Section 9.5 and Proposition 11. The new bound couples the entrance and exit imbalance to the internal Dirichlet energy of the remaining lifetime. It uses no reset assumption on the hidden model.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11484) · [arXiv 2609.14623](https://arxiv.org/abs/2609.14623) · [arXiv 2412.02675](https://arxiv.org/abs/2412.02675) · [arXiv 2105.08803](https://arxiv.org/abs/2105.08803) · [arXiv 2105.08681](https://arxiv.org/abs/2105.08681)
