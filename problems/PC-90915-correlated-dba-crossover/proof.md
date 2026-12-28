# DBA candidate formula with 25 two-class crossover pairs, exact tie tests and a resonant-core correction (PC-90915)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

A window of detunings contains a narrower resonant core. Under the static donor Gaussian law the full core has probability $\theta^{N-1}e^{-I_{\rm FR}^{(1)}L+o(L)}$. Its equilibrium-weighted drain scale for order-one occupation is $\theta^N e^{-I_{\rm FR}^{(1)}L+o(L)}$. The former typical-detuning cap fails. Core weight alone gives no dynamical first-passage exponent, including for $N\le\alpha<2N-1$.

The candidate is the one in [PC-90915, issue 7892](https://github.com/OpenRSI-Foundation/physics-commons/issues/7892). The separate [submission 9116](https://github.com/OpenRSI-Foundation/physics-commons/issues/9116) concerns the slow-bath regime. The reviewer identified the resonant-core error and the missing boundary argument. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9164#issuecomment-8106320349).

## 1. Definitions and static crossing costs


The closed correlated Drude–Lorentz DBA Hamiltonian is
$$\hat{H} = \sum_{j=1}^N \bar{E}_j |j\rangle\langle j| + V \sum_{j=1}^{N-1} \bigl(|j\rangle\langle j+1| + |j+1\rangle\langle j|\bigr) + \sum_{j=1}^N |j\rangle\langle j| \otimes \bigl(\hat{H}_{\mathrm{B}} + \hat{B}_j + \lambda\bigr),$$
with $\bar{E}_1 = 0$, $\bar{E}_2 = \dots = \bar{E}_{N-1} = \Delta E > 0$, $\bar{E}_N = \Delta G_0 \le 0$, $V > 0$, and bath spectral density matrix
$$J_{jk}(\omega) = R_{jk} J(\omega), \qquad J(\omega) = 2\lambda \frac{\omega\omega_c}{\omega^2 + \omega_c^2}, \qquad R_{jk} = \rho^{|j-k|}, \qquad \rho \in [0, 1).$$
With $\sigma_E \equiv \sqrt{2\lambda k_{\mathrm{B}}T}$, $\theta \equiv V/\sigma_E = e^{-L} \to 0^+$, and fixed scaled parameters $(\tilde{\delta}, \tilde{g}, \tilde{\beta}, \rho, \alpha)$ ($\tilde{\delta} > 0$, $\tilde{g} \le 0$, $\tilde{\beta} > 0$, $\alpha > 0$), every energy scale is fixed:
$$\frac{V}{\sigma_E} = e^{-L}, \quad \frac{\hbar\Gamma_{\mathrm{A}}}{\sigma_E} = e^{-L}, \quad \frac{\hbar\omega_c}{\sigma_E} = e^{-\alpha L}, \quad \frac{k_{\mathrm{B}}T}{\sigma_E} = \frac{1}{\tilde{\beta}\sqrt{L}}, \quad \frac{\lambda}{\sigma_E} = \frac{1}{2}\tilde{\beta}\sqrt{L}, \quad \frac{\bar{E}_j}{\sigma_E} = \tilde{E}_j\sqrt{L}.$$
Hence $\beta\bar{E}_j = \tilde{\beta}\tilde{E}_j L$, $\lambda_{jk} \equiv 2\lambda(1 - \rho^{|j-k|}) = \tilde{\beta}(1 - \rho^{|j-k|})\sigma_E\sqrt{L}$, $\beta\lambda_{jk} = \tilde{\beta}^2(1 - \rho^{|j-k|}) L$, and
$$\beta\hbar\omega_c = \tilde{\beta}\sqrt{L}\,e^{-\alpha L} \to 0^+ \qquad \text{exponentially fast for every } \alpha > 0.$$
Write $u_m \equiv 1 - \rho^m \in (0, 1]$ for $m = 1, \dots, N-1$.
### Static Gaussian model
In dimensionless large-deviation bath coordinates $y_j \equiv B_j / (\sigma_E \sqrt{L}) \in \mathbb{R}^N$, the diabatic free-energy functional $\mathcal{F}_j(y) \equiv \frac{\beta}{L} U_j(\sigma_E\sqrt{L}\,y)$ on site $j$ is
$$\mathcal{F}_j(y) = \tilde{\beta}\tilde{E}_j + \frac{1}{2}\bigl(y + \tilde{\beta} R e_j\bigr)^\top R^{-1}\bigl(y + \tilde{\beta} R e_j\bigr),$$
with minimum $\mathcal{F}_j(y^{(j)}) = \tilde{\beta}\tilde{E}_j$ at $y^{(j)} = -\tilde{\beta} R e_j$. For every pair $(j, k)$,
$$\mathcal{F}_k(y) - \mathcal{F}_j(y) = \tilde{\beta}\bigl(\tilde{E}_k - \tilde{E}_j + y_k - y_j\bigr),$$
so the crossing hyperplane $\mathcal{H}_{jk} \equiv \{y : \tilde{E}_j + y_j = \tilde{E}_k + y_k\} = \{y : \mathcal{F}_j(y) = \mathcal{F}_k(y)\}$ obeys exact classical detailed balance. Minimizing $\mathcal{F}_j(y)$ over $\mathcal{H}_{jk}$ gives the unique Marcus saddle point
$$y^*_{jk} = -\tilde{\beta} R\bigl((1-\mu_{jk}) e_j + \mu_{jk} e_k\bigr), \qquad \mu_{jk} = \frac{\tilde{E}_k - \tilde{E}_j + \tilde{\beta} u_{|k-j|}}{2\tilde{\beta} u_{|k-j|}},$$
with minimum value
$$\min_{y \in \mathcal{H}_{jk}} \mathcal{F}_j(y) = \tilde{\beta}\tilde{E}_j + a_{j \to k}, \qquad a_{j \to k} \equiv \frac{\bigl(\tilde{E}_k - \tilde{E}_j + \tilde{\beta} u_{|k-j|}\bigr)^2}{4 u_{|k-j|}}.$$

## 2. Simultaneous resonance in the static Gaussian model
For the Kac–Murdock–Szegő correlation matrix $R_{jk} = \rho^{|j-k|}$ ($\rho \in [0, 1)$), the exact inverse $R^{-1}$ is explicitly tridiagonal:
$$(R^{-1})_{jk} = \frac{1}{1-\rho^2}\begin{cases} 1 & j = k \in \{1, N\}, \\ 1 + \rho^2 & j = k \in \{2, \dots, N-1\}, \\ -\rho & |j - k| = 1, \\ 0 & |j - k| \ge 2. \end{cases}$$
Parameterizing the simultaneous $N$-site resonance line $\mathcal{L}_{\mathrm{FR}} = \{y \in \mathbb{R}^N : \tilde{E}_1 + y_1 = \dots = \tilde{E}_N + y_N\}$ by $y = c\mathbf{1} - \tilde{E}$ ($c \in \mathbb{R}$, $\tilde{E} = (0, \tilde{\delta}, \dots, \tilde{\delta}, \tilde{g})^\top$) and minimizing $\mathcal{F}_1(c\mathbf{1} - \tilde{E}) = \frac{1}{2}\tilde{\beta}^2 + \tilde{\beta}c + \frac{1}{2}(c\mathbf{1} - \tilde{E})^\top R^{-1}(c\mathbf{1} - \tilde{E})$ over $c \in \mathbb{R}$ gives the exact closed form
$$I_{\mathrm{FR}}^{(1)} \equiv \min_{y \in \mathcal{L}_{\mathrm{FR}}} \mathcal{F}_1(y) = \frac{1}{2}\tilde{\beta}^2 + \frac{1}{2}Q_{EE} - \frac{(Q_{1E} - \tilde{\beta})^2}{2 Q_{11}},$$
where
$$Q_{11} \equiv \mathbf{1}^\top R^{-1}\mathbf{1} = \frac{N - (N-2)\rho}{1+\rho}, \qquad Q_{1E} \equiv \mathbf{1}^\top R^{-1}\tilde{E} = \frac{(N-2)(1-\rho)\tilde{\delta} + \tilde{g}}{1+\rho},$$
$$Q_{EE} \equiv \tilde{E}^\top R^{-1}\tilde{E} = \frac{\bigl[(N-2)(1-\rho)^2 + 2\rho\bigr]\tilde{\delta}^2 - 2\rho\tilde{\delta}\tilde{g} + \tilde{g}^2}{1-\rho^2}.$$
*(Benchmark check: at $N = 4$, $(\tilde{\delta}, \tilde{g}, \tilde{\beta}, \rho) = (3, 0, 3, 0)$, $Q_{11} = 4$, $Q_{1E} = 6$, $Q_{EE} = 18$, so $I_{\mathrm{FR}}^{(1)} = \frac{9}{2} + 9 - \frac{9}{8} = \frac{99}{8} = 12.375$.)*

**Theorem 2 (Exact Inclusion Bound and Sharpness).** *For all $N \ge 4$, $\rho \in [0, 1)$, $\tilde{\delta} > 0$, $\tilde{g} \le 0$, $\tilde{\beta} > 0$:*
$$I_{\mathrm{FR}}^{(1)} \ge \max_{1 \le j < k \le N}\bigl[\tilde{\beta}\tilde{E}_j + a_{j \to k}\bigr] \ge \max_{1 \le j \le N-1}\bigl[\tilde{\beta}\tilde{E}_j + a_{j \to j+1}\bigr] > 0.$$
*Moreover, equality $I_{\mathrm{FR}}^{(1)} = \max_{1 \le j \le N-1}[\tilde{\beta}\tilde{E}_j + a_{j \to j+1}]$ is attained (specifically at $N = 4$, $\tilde{g} = 0$, $\tilde{\delta} = \frac{1}{2}\tilde{\beta}(1-\rho^2)$, where the bridge saddle $y^*_{23}$ lies on $\mathcal{L}_{\mathrm{FR}}$).*

*Proof.* Because $\mathcal{L}_{\mathrm{FR}} = \bigcap_{1 \le j < k \le N} \mathcal{H}_{jk}$, every $y \in \mathcal{L}_{\mathrm{FR}}$ satisfies $\mathcal{F}_1(y) = \mathcal{F}_2(y) = \dots = \mathcal{F}_N(y)$ identically. Therefore, for every pair $1 \le j < k \le N$,
$$I_{\mathrm{FR}}^{(1)} = \min_{y \in \mathcal{L}_{\mathrm{FR}}} \mathcal{F}_j(y) \ge \min_{y \in \mathcal{H}_{jk}} \mathcal{F}_j(y) = \tilde{\beta}\tilde{E}_j + a_{j \to k}.$$
In particular, $I_{\mathrm{FR}}^{(1)} \ge \tilde{\beta}\tilde{\delta} + a_{2\to 3} = \tilde{\beta}\tilde{\delta} + \frac{1}{4}\tilde{\beta}^2(1-\rho) > 0$. At $N = 4, \tilde{g} = 0, \tilde{\delta} = \frac{1}{2}\tilde{\beta}(1-\rho^2)$, direct evaluation of $y^*_{23} = -\frac{1}{2}\tilde{\beta}R(e_2 + e_3)$ gives $\tilde{E}_1 + y^*_{23,1} = \tilde{E}_2 + y^*_{23,2} = \tilde{E}_3 + y^*_{23,3} = \tilde{E}_4 + y^*_{23,4} = -\frac{1}{2}\tilde{\beta}(\rho + \rho^2)$, so $y^*_{23} \in \mathcal{L}_{\mathrm{FR}}$. $\square$


**Arbitrary subsets and narrow windows.** Fix $S\subset\{1,\ldots,N\}$ of size $K\ge2$ and choose $i\in S$. Let $D$ have rows $e_j^\top-e_i^\top$ for $j\in S\setminus\{i\}$. Under the static site-$i$ equilibrium law $y\sim\mathcal N(-\tilde\beta R e_i,R/L)$ the scaled gaps $D(\tilde E+y)$ have covariance $G/L$, $G=DRD^\top>0$, and mean $w=D(\tilde E-\tilde\beta R e_i)$. Thus the conditional activation relative to the site minimum is
$$I_S^{(i)}=\tfrac12 w^\top G^{-1}w.$$
In fact the constrained Gaussian minimizer is $-\tilde\beta R e_i-RD^\top G^{-1}w$, as direct substitution and stationarity show. To use the original absolute free-energy reference, add $\tilde\beta\tilde E_i$. For $i=1$ and the full chain the formula agrees with Section 2 above.

For a fixed positive $a$ the event $|E_j-E_i|\le aV$ in physical gaps has scaled half-width $a\theta/\sqrt L$. On this cube the change in the Gaussian log density from its value at zero is $O(\theta\sqrt L+\theta^2)$ uniformly. Integrating the density yields
$$\Pr_i(\mathrm{core})=
\frac{(2a)^{K-1}}{(2\pi)^{(K-1)/2}\sqrt{\det G}}\,
\theta^{K-1}e^{-L I_S^{(i)}}(1+o(1)).$$
For a larger window $\epsilon=\sigma_E\theta^\gamma$ with $0\le\gamma<1$ the relative volume is proportional to $(V/\epsilon)^{K-1}$. At $\gamma=0$ the wider-window density can vary subexponentially in $L$, which leaves the stated exponent unchanged.

For the full connected chain the static resonant Hamiltonian after subtracting its common energy and dividing by $V$ has unit off-diagonals and bounded diagonal on this core. At exact resonance the isolated chain amplitude from 1 to $N$ at dimensionless time $s=Vt/\hbar$ begins with $(-is)^{N-1}/(N-1)!$. Adding a bounded diagonal and the no-jump sink $-i|N\rangle\langle N|/2$ leaves this first nonzero coefficient unchanged because any shorter path misses site $N$. The matrix exponential series remainder is uniformly $O(s^N)$ on the core for fixed $N$. Hence on a sufficiently short fixed interval bounded away from zero the frozen-chain occupation has positive bounds independent of $\theta$. Multiplying its scale by the equilibrium weight and the dimensionless drain rate $\theta$ gives the full-core scale in the opening note. In particular, the wider $\gamma=0$ window cannot be bounded this way by a factor $\theta^{2N-1}$.

For a contiguous subset the same calculation applies to its isolated segment if there is a drain at its end. In the full problem a subset may be disconnected or may omit the drain. Only the probability formula above is asserted for general $S$. The bath can move during the transfer time, and the survivor distribution may differ from equilibrium. The argument does not establish how often the process reaches a core or what fraction drains before escape. No claim of global dynamical exclusion follows in any $\alpha$ range.

## 3. A finite description of the candidate

Use $d=\tilde\delta$, $g=\tilde g$, $b=\tilde\beta$, $Y=bd$, $u_m=1-\rho^m$ and $n=N-1$. A row is a list of block costs. Its value is their maximum, and a class value is the minimum over its rows. Inactive D costs are $+\infty$. The following formulas fix all conventions, including strict activation gates.

| Kind | M | D, with its gate | L |
|---|---|---|---|
| direct $P$ | $\max(2n,\alpha)+(g+bu_n)^2/(4u_n)$ | $2n+\alpha$ if $-g>bu_n$ | $2n+1$ |
| entry $A_i$ | $Y+\max(2i,\alpha)+(d-bu_i)^2/(4u_i)$ | $Y+2i+\alpha$ if $d>bu_i$ | unavailable |
| interior $B_m$ | $Y+\max(2m,\alpha)+b^2u_m/4$ | unavailable | unavailable |
| exit $C_j$ | $Y+\max(2j,\alpha)+(d-g-bu_j)^2/(4u_j)$ | $Y+2j+\alpha$ if $d-g>bu_j$ | $Y+2j+1$ |

The three direct classes SE, D-SE and L-SE consist respectively of the singleton row $P^M,P^D,P^L$. For the others make the following lists of triples $(i,j,W)$, where $W$ is a possibly empty list of interior costs.

| topology | indices and list $W$ |
|---|---|
| SH | $i=j=1$, $W=(B_1)$ |
| MRH I | $i,j\ge1,\ i+j=n$, $W=()$ |
| MRH II | $i,j\ge1,\ i+j\le n-1,\ \max(i,j)\ge2$, $W=(B_1)$ |
| MRH III | $N\ge5,\ i=j=1$, $W=(B_2)$ |

For each SH or MRH triple take rows $(A_i^p,W,C_j^q)$ according to this complete list.

| class prefix | allowed ordered labels $(p,q)$ |
|---|---|
| none | $(M,M)$ |
| D- | $(D,M),(M,D),(D,D)$ |
| L- | $(M,L),(D,L)$ |

An exit labeled L takes precedence in class assignment. Denote the resulting collection for class $X$ by $\mathcal R_X$. All index ranges end at $n-1$ for entry and exit lengths. Empty families contribute $+\infty$.

**Reduction proof.** Interior blocks have only M and $B_m$ is nondecreasing. With entry and exit lengths fixed, any nonempty interior can therefore use unit steps without increasing the maximum. This preserves MRH when one endpoint length exceeds one. When both equal one, MRH requires a nonunit interior step, which is feasible precisely when $n-2\ge2$. A step of length two and unit steps for the remainder minimize the interior maximum. An empty interior is case I. All listed rows can be realized, and their number is $O(N^2)$. This proves equality with the labeled candidate minimization for every $N\ge4$. It gives no cut-set reduction from quantum-bath evolution.

## 4. All non-strict pair sets and plateaus

The row tables give explicit inequalities for any pair without nested class minima. Use the ordered list
$$\mathcal C=(\mathrm{SE},\mathrm{MRH},\mathrm{SH},\mathrm{D\!-\!SE},\mathrm{D\!-\!MRH},\mathrm{D\!-\!SH},\mathrm{L\!-\!SE},\mathrm{L\!-\!MRH},\mathrm{L\!-\!SH}).$$
For each $1\le i<j\le9$ let $X=\mathcal C_i$, $Y'=\mathcal C_j$. In the parameter domain above, take the union over $r\in\mathcal R_X$, $s\in\mathcal R_{Y'}$, $a\in r$, $a'\in s$ of the following systems:
$$
\begin{aligned}
 &a=a'<+\infty,\\
 &v\le a &&(v\in r\cup s),\\
 &\bigvee_{v\in h}(v\ge a)
 &&(1\le k\le9,\ h\in\mathcal R_{\mathcal C_k}).
\end{aligned}\tag{B}
$$
Each disjunction contains at most three comparisons. In (B) a disabled gate in a chosen row fails the upper test and a disabled gate in a competing row passes its lower test. Splitting $\max(2m,\alpha)$ at $\alpha=2m$ and multiplying by $4u_m>0$ gives polynomial conditions. Thus (B) is a finite indexed formula with all opponents and all gates specified for every one of the 36 pairs. It uses elementary block expressions only. The first two lines witness an attained row maximum for each named class. The last line forces every competitor, including alternatives in those same classes, to have row maximum at least that high. Conversely any two minimizing classes admit such witnessing rows and maximizing entries. This proves exactness under the non-strict definition.

Replacing $\ge$ by $>$ **only for $k\notin\{i,j\}$** selects points with exactly those two minimizing classes. This refinement still includes open plateaus. For example, at $(N,\rho,\alpha,d,g,b)=(4,0,1/2,1/10,-5,5/2)$ only D-SH and L-SH minimize. Both are controlled by $B_1=61/16$ with strict slack on their other blocks, so equality persists locally. At $(4,0,1/2,3/10,-17/10,3)$ the minimum $103/20$ is attained by SH, MRH and L-SH. A multiple tie belongs to every constituent pair in (B). Neither multiplicity nor equality alone forces a kink.

## 5. Which pairs can be the only two minimizers?

Across the entire admissible family, **25 pairs** admit a regular crossing with exactly two minimizing labels. The remaining **11** can never be the only two minimizing labels. This is an existence statement over the family. It does not assert that every slice of fixed $N,\rho,\alpha$ realizes every listed crossing.

### 5.1 The eleven obstructions to a two-label minimum

1. **D-SE with any of SH, MRH, L-SH, L-MRH.** If D-SE minimizes then $\alpha\le1$ by L-SE, and the strict gate together with comparison to SE implies $-g-bu_n\ge2\sqrt{\alpha u_n}$. Thus $d-g-bu_j>2\sqrt{\alpha u_j}$ for every exit. It follows that $C_j^D<C_j^M$ and $C_j^D\le C_j^L$. In any tied bridge class from the list, replacing its exit by D gives a third minimizing class, D-SH or D-MRH.
2. **D-MRH with L-SH.** Any D-MRH row uses D on entry or exit. Hence $d-g>bu_1$ and $C_1^D=Y+2+\alpha$ is available and no larger than that row's D cost. A minimizing L-SH row already has entry and interior costs at most the tie value. Substituting $C_1^D$ as exit produces D-SH as a third minimizer.
3. **Each of SH and D-SH with each of MRH, D-MRH and L-MRH.** Every MRH partition has a block of length at least two, so its value is at least $Y+4$. On a tie, replacing the SH or D-SH exit with $C_1^L=Y+3$ therefore yields L-SH as an additional minimizer.

The counts are $4+1+6=11$. These arguments do not delete any non-strict ties from (B).

### 5.2 Exact certificates for the other twenty-five pairs

The table below records rational brackets. Coordinates are $(\rho,\alpha,d,g,b)$, and only the indicated axis varies by the stated radius in either direction. The script prints full rational centers. Its crossing calculation is independent of the reduction, since it enumerates every labeled partition of the stated $N$. The square roots used in two starting guesses are converted to rational centers before certification.

| First | Second | $N$ | center $(\rho,\alpha,d,g,b)$ | axis | radius |
|---|---|---:|---|---|---|
| SE | L-SE | 4 | 0,3/2,294169566711/10000000000,-58368991/200000000,458368991/200000000 | g | 1/100000 |
| SE | D-SE | 4 | 0,1/2,183854776961/10000000000,-8442199453/5000000000,1371131641/5000000000 | g | 1/100000 |
| SE | MRH | 4 | 0,3/2,6241314773/10000000000,-11601650373/5000000000,35650646449/10000000000 | d | 1/100000 |
| SE | SH | 4 | 0,3/2,26183333333/10000000000,-1/10,3/2 | d | 1/100000 |
| SE | D-MRH | 4 | 4/5,3/10,1070746949/5000000000,-18987511409/5000000000,15749405971/2000000000 | d | 1/100000 |
| SE | D-SH | 4 | 0,1/2,15749369531/5000000000,-926821319/1250000000,11226909137/10000000000 | d | 1/100000 |
| SE | L-MRH | 4 | 1/100,11/2,8567842087260591/25000000000000000,-17/5,9/5 | d | 1/100000 |
| SE | L-SH | 4 | 0,3/2,15521763939/5000000000,-1424959343/5000000000,9506578391/10000000000 | d | 1/100000 |
| L-SE | L-MRH | 4 | 1/100,11/2,7740115213907879/10000000000000000,-17/2,42/25 | d | 1/100000 |
| L-SE | MRH | 4 | 0,3/2,614030437/1000000000,-1850592473/2000000000,17150686783/5000000000 | d | 1/100000 |
| L-SE | SH | 5 | 4/5,3/2,1932095523/1250000000,-256293331/5000000000,40088865639/10000000000 | d | 1/100000 |
| L-SE | L-SH | 4 | 0,3/2,21156274923/10000000000,-375595892137/10000000000,18906920119/10000000000 | d | 1/100000 |
| L-SE | D-SH | 5 | 4/5,3/10,20408867969/10000000000,-1677317/5000000000,3181848251/1000000000 | d | 1/100000 |
| D-SE | D-MRH | 4 | 0,1/2,5/9,-8,18/5 | d | 1/100000 |
| D-SE | D-SH | 4 | 0,1/2,49392793159/10000000000,-367566549921/10000000000,8098347439/10000000000 | d | 1/100000 |
| MRH | D-MRH | 4 | 0,1/2,2/5,-112855339/25000000,7/2 | d | 1/100000 |
| MRH | L-MRH | 4 | 0,3/2,7/20,-109/20,19/5 | d | 1/100000 |
| MRH | L-SH | 4 | 1/2,7/2,1533675713/5000000000,-14484087201/5000000000,27410120237/10000000000 | d | 1/100000 |
| SH | D-SH | 4 | 0,1/2,3965688387/5000000000,-913972641/1250000000,550511139/5000000000 | d | 1/100000 |
| SH | L-SH | 4 | 0,3/2,4047671499/10000000000,-9144120921/5000000000,2335913341/10000000000 | d | 1/100000 |
| L-MRH | L-SH | 4 | 0,7/2,10048747663/10000000000,-7711923357/156250000,299517253/200000000 | d | 1/100000 |
| D-MRH | L-SE | 4 | 99/100,1/100,299/3500,-23/35,35 | d | 1/100000 |
| D-SE | L-SE | 4 | 0,1,5,-5,1 | alpha | 1/100000 |
| D-MRH | L-MRH | 4 | 0,1,3/10,-8,18/5 | alpha | 1/100000 |
| D-SH | L-SH | 4 | 0,1,1/10,-10,1/2 | alpha | 1/100000 |

**Why the certificates prove crossings.** The checker first verifies the gate and maximum branches stay fixed on each segment. All elementary costs are then quadratic or lower along the segment. A polynomial with values $l,m,r$ at the left endpoint, midpoint and right endpoint has quadratic Bernstein coefficients $(l,2m-(l+r)/2,r)$. Positive coefficients certify positivity throughout, since the basis is nonnegative and sums to one.

For each of the two classes the code selects a representative atom. It certifies a row whose entries are bounded above by that atom and a lower bound by that atom on the maximum of every row of the class. Comparisons allow equality only for structurally identical costs, identified by endpoint type, length and mechanism, with $A_m^D=C_m^D$. Every other class has in each row an atom strictly above the first representative and an atom strictly above the second. All strict inequalities are proved by the Bernstein test with exact fractions. They persist in a neighborhood of the segment. The difference of the two representative polynomials changes sign at the endpoints. A polynomial of degree at most two with this property has one simple interior zero. The implicit function theorem yields a local codimension-one crossing with opposite strict winners. In the last three certificates the varied coordinate is $\alpha$ in the full parameter space. For $\rho=0$ a neighborhood is understood relative to the physical domain. The first 22 certificates already give crossings within fixed-$(\rho,\alpha)$ slices.

In particular the former D-MRH/L-SE exclusion fails at the rational center of its bracket. The entry is $A_1^M$, the exit is $C_2^D=bd+4+\alpha=7$, and $A_1^M<7$. The direct L cost is 7. The next smallest cost is $\Phi_{\rm MRH}=109471209/15601600>7$. The output gives all nine values. This pair was missed by the previous numerical argument.

## 6. Scope of the computation

The checker compares the quadratic-size reduction to all ordered partitions for sampled $N=4,5,6,7$. It also checks the static minimization against direct matrix inversion, the sharpness examples, all the interval certificates and two non-strict ties. The earlier dynamical calculations remain historical material in the original revision. Establishing a controlled reduction of quantum dynamics, or excluding every resonant pathway, would require further estimates.
