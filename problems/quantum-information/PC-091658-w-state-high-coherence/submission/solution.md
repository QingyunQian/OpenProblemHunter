# PC-91658 · Exact optimality of fixed X readout at sufficiently high coherence for every fixed even size

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can adaptive equatorial measurements improve coherence tests for W states of an even number of qubits?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091658/)

**Partial result**

For every fixed even $N$ there is a $c_N<1$ such that for $c_N<c\le1$ no predictable equatorial policy improves the Chernoff exponent of fixed $X$ readout. Near the family of straight walks a uniform moment comparison holds for $0<s\le1/2$ as the floor tends to zero. Return-probability rigidity and replacement outside the return cone rule out competing policies away from this family.

The interval is existential. This does not prove the comparison at all intermediate coherences or give a size-independent width.

## Theorem

For each fixed even $N\ge2$ there exists $a_N>0$ such that fixed Pauli $X$ readout attains the optimal Chernoff exponent among all allowed policies whenever
$$
 0\le a=N(1-c)/c<a_N .
$$
Equivalently the conclusion holds for $N/(N+a_N)<c\le1$. The width is existential. This complements the pure endpoint and the large positive floor criterion in [2]. Intermediate floors remain open.

Under the fair signs let $R_t$ denote the length of the sum of the first $t$ signed unit vectors chosen by the policy. Conditional on a history with length $r$, the two children have lengths
$$
 r_\pm=\sqrt{r^2+1\pm2ru},\qquad 0\le u\le1.
$$
Here $u$ is the absolute cosine of the angle to the current sum, arbitrary if $r=0$. Order the children by length, breaking ties arbitrarily. Each has probability $1/2$. Thus a policy is represented for this problem by a point of a compact cube of dimension $2^N-1$. All radii are continuous functions on that cube. Use the same tree with $u=1$ everywhere for the reference lengths $J_t$. Their law is $|S_t|$ for a simple symmetric random walk $S$. Write $R=R_N$, $J=J_N$. The moment to minimize over $0<s<1$ is
$$
 M_R(a,s)=\mathbb E[(a+R^2)^s]/(a+N)^s.
$$
A larger moment infimum gives a smaller exponent.

## 1. A uniform comparison near straight policies

On the ordered tree define
$$
 D=\sum_{t=0}^{N-1}\mathbb E[\mathbf1_{\{J_t>0\}}(1-u_t)],\qquad
 Z=\max_{\text{leaves }J=0} R ,
$$
where $u_t$ controls the step from time $t$. If $D=0$ all radii are the reference ones, even if directions are freely changed at returns to zero. I show that for sufficiently small $D$ and $a>0$, uniformly for $0<s\le1/2$,
$$
 M_R(a,s)\ge M_J(a,s).
 \tag{1}
$$

**Terminal radii.** Throughout this proof constants may depend on fixed $N$. When $D$ is small, $|R_t-J_t|<1/4$ at all nodes by compactness and continuity. In particular $Z\to0$ as $D\to0$. On an edge between two positive reference lengths, the deviation $R_t-J_t$ changes by at most $C_N(1-u_t)$. Indeed compare $r_\pm$ with $r\pm1$ by a difference of squares, using that the reference value at the child is positive. Every such $1-u_t$ is at most $2^{N}D$.

In fact, at every leaf with $J>0$,
$$
 |R-J|\le Z+C_N D. \tag{2}
$$
Take the last reference zero on this leaf's path, and its next child on the path. That child has reference length one. Starting there one can choose a continuation ending at reference zero with all intermediate reference lengths positive. If $2h+1$ steps remain, take $h$ up steps followed by $h+1$ down steps. At the final down step $r_-\ge |r-1|$, so the parent's deviation is at most $Z$. The bound on changes along positive edges gives the same estimate up to $C_N D$ at the chosen child and hence on the original path to the leaf. Evenness ensures there is an odd positive number of steps left at the child.

**Slopes on the reference tree.** Normalize the payoff to
$$
 f(y)=\frac{(a+y)^s-a^s}{s}.
$$
For $m$ remaining steps and reference length $j$ set
$$
 \lambda_{0,0}=2,\qquad \lambda_{0,j}=(a+j^2)^{s-1}\quad(j\ge1),
$$
$$
 \lambda_{m,0}=\lambda_{m-1,1},\qquad
 \lambda_{m,j}=\frac{j-1}{2j}\lambda_{m-1,j-1}
             +\frac{j+1}{2j}\lambda_{m-1,j+1}\quad(j\ge1).
 \tag{3}
$$
For each $m$ the numbers strictly decrease when $j$ increases by two. This holds initially and the two averaging supports for $j$ and $j+2$ only meet at $j+1$. The second average puts positive mass on $j+3$. At zero compare $\lambda_{m-1,1}$ with the strict average for $j=2$. On the finite set of indices used here all these gaps are uniformly positive by continuity for $0\le a\le1$ and $0\le s\le1/2$, extending only the slopes to the boundary. The value 2 at zero is a freely chosen lower slope for the eventual small-floor estimate.

At a node with $m=N-t\ge1$, $j=J_t>0$, $r=R_t$, write $\lambda_\pm=\lambda_{m-1,j\pm1}$. The conditional mean of the two child quantities $\lambda_\pm(r_\pm^2-(j\pm1)^2)$ minus the parent quantity $\lambda_{m,j}(r^2-j^2)$ equals
$$
 \frac{\lambda_- - \lambda_+}{2}
 \left[\frac{(r-j)^2}{j}+2r(1-u_t)\right].
 \tag{4}
$$
This follows by expanding and using (3). At $j=0$ the difference is zero since both child slopes are identical and the mean squared length increases by one. Summing (4), with $r>3/4$ whenever $j>0$, gives a constant $b_N>0$ independent of $a,s$ such that
$$
 \mathbb E[\lambda_{0,J}(R^2-J^2)]\ge b_N D. \tag{5}
$$

**Absorbing the remainders.** At positive reference leaves, $f'(J^2)=\lambda_{0,J}$ and $|f''|$ is uniformly bounded on the interval between $J^2$ and $R^2$. Thus (2) bounds the total negative Taylor remainder there by $C_N(Z^2+D^2)$. At a zero reference leaf,
$$
 f(R^2)-2R^2\ge [(a+Z^2)^{-1/2}-2]R^2
$$
when $a+Z^2<1$, by integrating $f'$. Once the bracket is positive, the contribution from these leaves is at least $2^{-N}[(a+Z^2)^{-1/2}-2]Z^2$. For sufficiently small $D$ and $a$ the bracket times $2^{-N}$ exceeds $C_N$, and $C_N D^2\le b_N D/2$. This leaves a positive gap whenever $D>0$. Consequently $\mathbb E f(R^2)\ge\mathbb E f(J^2)$, proving (1). The estimate is uniform even for $s$ approaching zero.

## 2. Equality at the pure endpoint

We use two pure-case facts from [2, §§1–3]. For even $N$ and $b>0$,
$$
 \mathbb E e^{-bR}\le\mathbb E e^{-bJ}.
 \tag{6}
$$
For $p\in[1,2]$, with $\mu=\mathbb E[J/\sqrt N]$,
$$
 \mathbb E(R/\sqrt N)^p\ge\mu+0.006(p-1).
 \tag{7}
$$
Thus the pure reference minimum $m_0=\inf_{0<s<1}M_J(0,s)$ is strictly below $\mu$. Indeed the derivative in $p$ of the reference moment at 1 is positive by (7), and the finite sum is differentiable there. For $0<p<1$, integrating (6) in its $1-e^{-br}$ form with weight $b^{-1-p}$ gives $\mathbb E R^p\ge\mathbb E J^p$. Equality forces equality in (6) for every $b>0$ by continuity and positivity of the weight. In particular the fourth moments agree by differentiation at zero. The conditional fourth moment is
$$
 (r^2+1)^2+4r^2u_t^2.
$$
The second moments of the two walks agree at every step. Hence equality of the terminal fourth moments forces $u_t=1$ at every positive actual radius, and $D=0$.

We also need rigidity of equality in $\Pr(R=0)\le \Pr(J=0)$. For clarity, the relevant kernel from [2] is
$$
 K_1(r)=
 \begin{cases}
 (3-r^2)/8,&|r|\le1,\\
 (3-|r|)^2/16,&1\le |r|\le3,\\
 0,&|r|\ge3,
 \end{cases}
 \qquad K_{m+1}(r)=(K_m(r-1)+K_m(r+1))/2.
$$
Here $2K_m$ bounds the conditional probability of returning exactly to zero in $m$ steps. For one step only $r=1$ can return, with probability $1/2$. The induction uses convexity of $K_m$ in squared radius, so the maximum two-child average occurs at $u=1$.

For details, $K_m$ is even, continuously differentiable and quadratic on the cells between integers of parity $m$. At these integers $j$, with $p_m(j)=\Pr(S_m=j)$,
$$
 K_m(j)=p_m(j)/2,\qquad K_m'(j)=-jp_m(j)/(2m).
$$
These identities follow by induction using the binomial recursion and $\mathbb E[S_m\mid S_{m+1}=j]=mj/(m+1)$ on the support. On positive cells $K_m'(r)/r$ is monotone since the derivative is affine. The endpoint ratios are nondecreasing by binomial unimodality and strictly increasing across cells with two positive endpoints up to $m+2$. On the first cell from zero the ratio is constant by evenness and differentiability. Thus the claimed convexity holds, strictly on each positive cell after the first up to the edge $m+2$.

In particular $K_m>0$ throughout $[0,m+2)$ by the recursion or by its knot values and strict decrease on the outermost cell.

For $0\le r<m+2$, **equality in the return bound requires an integer $r$ of parity $m$**. Furthermore, if $r>0$ there must be a straight step. For $m=1$ this follows directly. For $m\ge2$ and $1<r\le m$, the interval of radii $[r-1,r+1]$ meets a strictly convex part in squared radius for $K_{m-1}$ since $r+1>2$. Consequently $u=1$ is necessary for equality. Both children must attain their bounds, and the lower one gives the required parity by induction. For $m<r<m+2$ return is impossible and $K_m>0$. For $0\le r\le1$ both children lie in $[0,2]$, so induction forces both to be integers of parity $m-1$. Two odd radii must both equal one, forcing $r=0$. For two even radii their mean square is $1+r^2\in[1,2]$, forcing the pair $0,2$, $r=1$ and $u=1$. This proves the assertion.

Since $2K_N(0)=\Pr(J=0)$, equality of the terminal return probabilities forces straight steps at every positive node on the reference trajectories up to their first exit from $j\le m$. Past exit, hitting zero has become impossible and this argument imposes no restriction.

## 3. Compactness and replacement beyond the return cone

Suppose there are arbitrarily small positive floors with an improving policy. Take a sequence $a_i\downarrow0$ and policies and $s_i\in(0,1)$ for which
$$
 M_{R_i}(a_i,s_i)<\inf_{0<s<1}M_J(a_i,s).
$$
The limsup of the right side is at most $m_0$ by testing each fixed $s>0$. Pass to a subsequence with $s_i\to s_*$ and all tree controls converging.

If $s_*>0$, continuity gives $M_R(0,s_*)\le m_0$ at the limiting policy. Equation (7) excludes $s_*\ge1/2$. For $0<s_*<1/2$ the moment inequality must be an equality, hence $D=0$ in the limit. Equation (1) now contradicts improvement.

If $s_*=0$, each leaf having positive limiting radius contributes its full probability in the limit. Thus
$$
 1-\Pr(R=0)\le m_0\le1-\Pr(J=0).
$$
The return bound forces equality and the rigidity just proved applies.

In this last case make the following modification for all sufficiently large $i$. At the first node on a path with actual radius $r\ge m+1$, where $m$ steps remain, replace the whole continuation by straight steps. This can only lower the moment. Indeed $h(x)=(a_i+x^2)^{s_i}$ is increasing and concave on $[1,\infty)$ once $a_i<1-2s_i$, by differentiation. For $r\ge m+1$ the function $\mathbb E h(r+S_m)$ is increasing and concave there. Inductively the child continuation costs are given by this formula with $m-1$, concave also in the squared child radius by composition with the increasing concave square root. Both child radii are at least $m$. The smallest average is therefore at the largest spread, $u=1$. This argument applies at all descendants since a step decreases the current radius by at most one. It places no constraint on the controls at earlier nodes.

Pass again to a convergent subsequence of the modified policies. The same return rigidity applies since their moments still beat the reference. At a first exit of the limiting reference path the radius equals the reference value $j\ge m+2$ by parity. In the sequence the replacement must therefore have taken effect at or before this node for all sufficiently large indices. Consequently the entire limiting tree is straight away from returns and $D=0$. Again (1) contradicts improvement. This proves the theorem.


## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091658/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16485)

[1] S. Bugu, [Quantum learning of multiqubit coherence with adaptive local measurements](https://arxiv.org/abs/2612.37583), for the problem setting and asymptotic comparison.

[2] D. Titov, [Fixed-X optimality at the pure endpoint and eventual exactness at fixed noise](https://github.com/DTitovAI/physics-commons-research/blob/9946fd50d273aae4838936c5e1e5c56f65f70310/pc-91658/proof.md), §§1–3 for the kernel and the pure-state inequalities used here, §4 for the previous mixed regime.

[3] [Problem proposal #16485](https://github.com/OpenRSI-Foundation/physics-commons/issues/16485), including the endpoint convention.

## Prior work on this problem

Bugu [1] gives equality of the large-size limits. [Titov, #16775](https://github.com/OpenRSI-Foundation/physics-commons/issues/16775) proves the comparison at the pure endpoint and under a large-floor condition, hence for all sufficiently large even sizes at fixed coherence. I use his pure-state comparisons and kernel. His mixed-state criterion does not reach arbitrarily small positive floors at fixed size.
