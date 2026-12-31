# PC-7161 · A reciprocal mean index test for dynamical convexity and the case of n + 1 primes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does finite nondegenerate Reeb dynamics force dynamical convexity?](https://openrsi.foundation/openrsi-physics/commons/p/PC-007161/)

**Partial result**

Let all prime mean indices $\Delta_i$ be positive. If $\sum_i1/\Delta_i<3/2$, every iterate has index at least $n+1$. More precisely the maximum filtered rank in characteristic two is bounded by $\sum_c \lfloor2\sum_{\Delta_i/A_i=c}1/\Delta_i\rfloor$, where $A_i$ are periods. With at most $n+1$ primes it suffices that $\Delta_i>2$ only for primes of negative mean Euler characteristic, keeping positivity for the others. In particular four primes on $S^5$ under these hypotheses are impossible.

The general question remains open here. In particular this argument does not eliminate zero mean indices. The sum in the test counts each prime once, including alternating primes at full weight.

## 1. From the growth of indices to a rank bound

Use the problem's disk grading, let $W$ be the star-shaped domain, and assume the number of primes is finite and all iterates nondegenerate. We impose $\Delta_i>0$ for each prime $i$. For its $k$th iterate $x$ we have
$$
 \big|\mu(x)-c_i A(x)\big|\le n-1,\qquad
 c_i=\Delta_i/A_i,\qquad A(x)=kA_i .
$$
Here $\mu$ is the Conley–Zehnder index. Write
$$
 D=\max_{t>0}\dim SH^t(W;\mathbb F_2)
$$
for the maximum total rank of ordinary action-filtered symplectic homology. We show
$$
 D\le \sum_c\left\lfloor2\sum_{i:c_i=c}\frac1{\Delta_i}\right\rfloor .      \tag{1}
$$
The outer sum uses distinct slopes. The result counts all iterates in characteristic two, even the bad ones.

We use the following inputs from the first two references. Bar lengths have a common finite upper bound $C$ since total symplectic homology vanishes. There are boundedly many iterates per interval of length $C$, as there are finitely many progressions. Hence the maximum is finite by the local groups and the long exact sequence across a window of length greater than $C$. Theorem 4.3 of the first reference gives arbitrarily long intervals with constant rank $D$ and the beginning and end assignments of Theorem 4.1 both injective there. Together with Remark 4.2, this means each orbit inside starts one bar and ends one bar. This is where a result for possibly **equal** actions is important. Equal ranks by themselves would not justify assigning one of each kind to each orbit at a simultaneous crossing.

Use long subintervals $[u,v]$ with $u\to\infty$, $L=v-u\to\infty$ and nonspectral endpoints, obtained by trimming those intervals. As in the proof of Theorem B of the first reference, follow each bar at $u$ to its ending orbit and continue on the bar beginning at that orbit. This gives $D$ chains through the window and partitions the orbits in it. Indeed, at either end of every interior bar the continuation is unique and actions increase strictly. Every chain has a first orbit within $C$ of $u$ and a last within $C$ of $v$ once $L>2C$.

If $x,y$ are consecutive on a chain and the intervening bar has degree $j$, Theorem 4.1 gives
$$
 j\in\{\mu(x),\mu(x)+1\},\qquad
 j+1\in\{\mu(y),\mu(y)+1\}.
$$
In particular
$$
 0\le\mu(y)-\mu(x)\le2 .                                               \tag{2}
$$
The lower inequality is used in the nonnegative mean index theorem. We use the upper one and the actual lengths of the progressions. Since $A(y)-A(x)\le C$, a change of slope would require
$$
 |c_y-c_x|\,u\le 2(n-1)+2+C\max_i c_i .
$$
There are only finitely many slopes. Every chain thus has a single slope for all sufficiently large $u$.

Fix such a slope $c$ and let $d_c$ count its chains. From first to last orbit on any of them the index increases by at least $c(L-2C)-2(n-1)$. By (2) at least $1+[c(L-2C)-2(n-1)]/2$ vertices are needed. On the other hand, the entire supply at this slope is $L\sum_{c_i=c}1/A_i+O(1)$. Divide by $L$ on a subsequence on which the finitely many bounded integer counts $d_c$ are constant. Thus
$$
 d_c\le \frac2c\sum_{c_i=c}1/A_i=2\sum_{c_i=c}1/\Delta_i .
$$
Taking integer parts and summing proves (1). In fact each occurring slope has $d_c\ge1$, since every progression meets every sufficiently long interval. This also rules out a slope class of reciprocal sum below $1/2$.

## 2. Rigidity below three

For either rational or mod-two coefficients the filtered rank is odd. The initial class of the domain contributes one to rank and every subsequent local addition has even total dimension (two or zero), so this follows by exactness. At every cutoff the rational rank is at most the mod-two rank by universal coefficients, using the integral Floer complex for the star-shaped filling. Equivalently, use the finite window complexes at nonspectral cutoffs with coherent orientations and reduce the differentials modulo two. The inequality persists at spectral cutoffs by one-sided constancy.

Consequently if the right side of (1) is less than three, both ranks are identically one. Theorem D(ii) of the first reference applies and yields dynamical convexity, including all bad iterates. In particular $\sum_i1/\Delta_i<3/2$ suffices. A useful stronger diagnostic is that if two different slopes occur, then the right side must be at least three, since every slope needs its own chain and $D$ is odd.

## 3. The first excess prime

Continue to assume positive mean indices. Suppose the number $q$ of primes is at most $n+1$ and require $\Delta_i>2$ only when the mean Euler characteristic $\widehat\chi_i$ is negative. In Fan and Zhao's sign convention the sign is $(-1)^{\mu_i-(n+1)}$ and its magnitude is one for non-alternating primes and one half for alternating primes. Let $a,b,c,h$ now denote the numbers of primes of types $+1,+1/2,-1,-1/2$ respectively. Their (4.11), applicable under nondegeneracy, finiteness and positivity, gives
$$
 1\ge q-n\ge b+2\sum_{\widehat\chi_i<0}
              |\widehat\chi_i|\,(1-1/\Delta_i).                       \tag{3}
$$
If there are negative types, the right side is strictly greater than $b+c+h/2$. Thus necessarily $b=c=0,\ h=1$. Write $\delta$ for the exceptional prime's mean index. The rational resonance identity $\sum_i\widehat\chi_i/\Delta_i=1/2$ gives
$$
 \sum_i1/\Delta_i=1/2+3/(2\delta)<5/4 .
$$
Section 2 proves the assertion. Indeed in this particular sign configuration we only need $\delta>3/2$ for that step.

If there are no negative types, all good iterates have parity $n+1$. The Morse relation (2.12) of Fan and Zhao then has zero remainder: in every degree of the other parity both the orbit count and the Betti number are zero, forcing both adjacent nonnegative remainder coefficients to vanish. In particular every prime has index at least $n+1$. The iteration inequality $\mu(x^k)\ge k\mu(x)-(k-1)(n-1)$ gives the same lower bound for all its iterates, including even iterates of alternating primes. This proves dynamical convexity here as well.

This argument extends beyond the exactly $n$ case of Corollary 4.4 of Fan and Zhao. For $n=3$, Corollary B of the last reference now forces precisely three simple closed orbits. In particular if there are four, either some mean index is zero (negative mean indices are excluded by Theorem B of the first reference) or some prime of negative mean Euler characteristic has mean index at most two.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007161/)

[Çıneli, Ginzburg and Gürel, Filtered Symplectic Homology and Closed Reeb Orbits](https://arxiv.org/pdf/2606.13372), Theorems 4.1, 4.3, B and D, and the decomposition in the proof of Theorem B.

[Çıneli, Ginzburg and Gürel, Closed Orbits of Dynamically Convex Reeb Flows](https://arxiv.org/pdf/2410.13093), §§2.3–2.5, Theorem 2.3 and (2.18)–(2.21), on the filtration, bar lengths and local groups.

[Fan and Zhao, Multiple closed characteristics on compact star-shaped hypersurfaces under mean index conditions](https://arxiv.org/pdf/2611.30783), §§2 and 4, especially the resonance identity, (2.12), (4.11) and Corollary 4.4.

[Çıneli, Ginzburg and Gürel, On the Hofer–Zehnder conjecture for Reeb flows without symmetry](https://arxiv.org/pdf/2611.17542), Corollary B and §2.
