# A depolarizing exclusion through 0.153353

This is the preliminary comparison. See [the refinement to 0.153355](more/proof.md) and [the stronger penalty](penalty.md) for the final results.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This is a partial answer to [PC-90483](https://github.com/OpenRSI-Foundation/physics-commons/issues/3562). It builds on Yueheng Shi's [0.15335174 proof](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/proof.md). The new part exploits a quadratic remainder over an interval where the old comparison was tight to first order at a vertex of the prior simplex. It pays for more informative binary observations there. Only two bounds on the live binary histories are needed on this interval.

## Statement

For independent depolarizing noise with **total** error probability $0<p\le153353/10^6$, any isotropic binary Pauli space $S$ of rank $r$ generated at weight at most $w\ge1$ satisfies, in bits,
$$
 H(E\mid E+S)+H(Y)-r\le-\eta r,\qquad
 \eta=10^{-8}(2/5)^{w-1}.
$$
Here $E$ is the Pauli error, $E+S$ is its coset, and $Y$ is its syndrome in an independent check basis. Consequently reliable codes of this bounded weight have
$$
 \limsup k/n\le1-H_2(P_p)/(1-\eta)<1-H_2(P_p),
 \qquad P_p=(1-p,p/3,p/3,p/3).
$$
No degree bound is required. By the finite-gain characterization of [Qian and Yu](https://github.com/QingyunQian/OpenProblemHunter/blob/92b5e63c200d7548b704010964418ff5cb7bf5da/problems/PC-090483-ldpc-hashing-transition/proof.md) this gives $p_c\ge0.153353$. The actual $p_c$, attainment at that transition and a classification for general Pauli noise remain open.

## Inputs and notation

The argument below uses earlier comparison results. The precise dependencies are listed here to distinguish the new inequality from the previously certified controls. All links to Shi's materials refer to revision `32e36a3cfa630e470a7671759de48cf1d97a43eb`.

* [Lyu and He, Lemma VI.2](https://arxiv.org/pdf/2612.20408#page=16) lower bounds syndrome deficit in bits by expected dimension of the intersection with an independent product of local subspaces. In the symmetric law the probability of containing a specified nonzero letter and the mean dimension are respectively $m_*=1-h_2(2p/3)$ and $d_*=2-H_2(P_p)$.
* Shi's [hybrid process](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0011/hybrid/report.md), [binary jump](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0012/switch/report.md) and [joint sign averaging](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0032/global-remainder/report.md) give the entropy comparison described below.
* For the vertex inequality we use the tail equalization and convexity conclusions of [Shi, round 26](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0026/sharp-prior/report.md), including its sign certificate. The signed polynomial comes from [round 38](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0038/odd-cohort/report.md).
* The high region uses the finite and signed controls of [Shi's ordered proof](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/index.md) including the [final envelopes](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0058/history-envelope/report.md) and [audit](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0058/history-envelope/audit.md). This imports their mathematical inequalities, beyond the numerical table. The integrated terminal margins here are new.

Use nats in the comparison. Start at $V=\sqrt{3(1-p)/p}$ for $p=153353/10^6$. Put
$$
 a=\ln v,\quad y=a/2,\quad b=\tanh a,\quad
 z=(v^2-1)/(v^2+3),\quad \lambda=(1+z)/2,\quad
 T=ab,\quad d(g)=g\operatorname{atanh}g+\tfrac12\ln(1-g^2).
$$
Here $v$ decreases from $V$ to 1 with $\dot y=-y$. An intact site has Pauli noise proportional to $(v^2,1,1,1)$. The current ambiguity is entropy of the uniform input in the remaining subspace given all noisy observations. It equals the error entropy conditional on the corresponding coset. Site histories are independent.

For $0\le F\le z$ write $x=z-F$. A jump at rate $yx$ per character discloses that input character, restricting the site to the corresponding line after translation. Give the binary site a symmetric observation of half log odds $u$, bias $g=\tanh u$. Its half log odds subsequently decay at rate $\dot u=-u$ and the remaining bit is disclosed at rate $u\tanh u$. Alternatively disclose the entire intact site at rate $2yF$. Binary survival to terminal time has probability $\operatorname{sech}u$ at birth. Let $P,J$ denote the terminal probabilities of the entire plane and of one specified line. If expected ambiguity is nondecreasing then initial ambiguity in bits is at most the expected dimension of the intersection with the surviving product of subspaces. The two statistics of this product are $P+J$ and $2P+3J$.

### What must be proved at one time

Freeze all histories except at a chosen site, leave that site unrestricted and condition on all other observations of the uniform input. Write $w_i$ for its four prior masses, using the subscript to index letters here. Define $\mathcal J_g$ as the sum over the six unordered pairs of
$$
 (w_i+w_j)\big[d(g)-d(g(w_i-w_j)/(w_i+w_j))\big].
$$
Terms with zero total mass vanish. Write $D$ for the sum of pair masses times binary entropies of the normalized pairs minus the full input entropy. Let $I$ be mutual information through the intact channel of bias $z$. All these functions extend homogeneously to nonnegative weights. The local excess divided by $y$ is
$$
 \mathcal E=F(D+I)+x\mathcal J_g-\lambda\mathcal J_b.                 \tag{1}
$$
Indeed the posterior version of $D$ averages to $D+I-\lambda\mathcal J_b$. Given each character, the old within-pair observation is informative with probability $\lambda$ with bias $b$, otherwise fair. Substituting this identity in the binary jump comparison gives (1).

In addition the derivative has the joint odd remainder. For each odd $j\ge3$ the weighted sum of $X-X^j$ over all site characters is nonnegative in expectation. The weights are $y$ for each intact sign and $u$ for each binary sign, and $X$ is the posterior mean of the **error** sign. For fixed histories and a fixed coset, let $r_0$ be its joint posterior. The odd convolution $s=r_0^{*j}$ remains on the coset. Expanding the Gibbs log density gives the weighted sum as $H(s)-H(r_0)+D_{\rm KL}(s\Vert r_0)\ge0$. The coefficient of order $j$ in the derivative is $1/((j-1)j)$ by the odd expansion of the binary entropy score.

Use
$$
 \phi(X)=2(X-X^3)-(X-X^5)/2=X(1-X^2)(3-X^2)/2 .
$$
Let $A$ sum the three expectations of $\phi$ on the intact site, and let $C_u$ sum the six binary expectations weighted by the corresponding prior pair masses. If the current intact probability is $P_v$ and the current live binary measure on **one specified line** is $Q_v(du)$, set
$$
 dM=\frac{u}{yP_v}\,Q_v(du),\qquad R=A+\int C_u\,dM .
$$
These functions use the same unrestricted prior. The binary terms are obtained by revealing the input character and averaging its values. The conditioned input is uniform on a translate of the restricted space, and translating the output accordingly preserves the error signs. This justifies averaging over the currently missing site history before the remaining histories.

It suffices to show for every such prior
$$
                    \mathcal E+\theta R\le0                       \tag{2}
$$
with a common scalar $0\le\theta\le1/10$ depending on time. After restoring the common factor $P_v y$, the derivative contains minus the excess and the full odd remainder. By (2) the resulting lower bound has cubic coefficient $1/6+2\theta$ and quintic coefficient $1/20-\theta/2$. Both are nonnegative. This is Shi's signed comparison.

## New estimate on $1.30\le v<1.90$

Choose the exact zero-tangent vertex control
$$
 C_0=\frac{2(\ln2-\lambda d(b))}{1+d(b)/T},\quad
 X_0=(1-z)T,\quad F=\frac{X_0}{C_0-X_0},\qquad x=z-F .
$$
The certificate checks $0<F<z$ here. Start with $g=b$ in (1). Let $L_0$ be the largest prior mass, $B$ the sum of the other three, and $s=B/L_0\in[0,3]$. A point mass is immediate. Put
$$
 W_0=12(\lambda-x)d(b)-4F\left(\ln2+\ln(1-z)+\frac{(1+3z)a}{2}\right),
 \qquad G(s)=\frac{5-s/3}{(3+s)^2}.
$$
Then
$$
                       \mathcal E_b\le -W_0 B s G(s).             \tag{3}
$$
To see this, $\mathcal E_b/F$ is exactly $U$ in Shi's round 26 with tangent payment zero. There $U$ increases weakly on equalizing the three lighter masses. For $D_0(q)=-U(1+q,1-q,1-q,1-q)$ the convexity of $D_0(q)/(1-q)^2$ (using the corrected Taylor weight in [equation (7)](more/proof.md)) and its slope at zero give the lower bound $D_0(0)(1+3q/2)$ for this quotient. Uniform substitution gives $F D_0(0)=W_0$. Substitute $q=(3-s)/(3+s)$ and multiply by the homogeneity factor $(3L_0+B)/6$. This yields (3), retaining the linear tangent in $q$.

### Pricing the signs

For a binary prior sign event let $h$ be posterior probability of the input sign opposite to that of the largest letter. Let $d_0=\pm1$ be the relative output sign. Then $X=d_0(1-2h)$ and
$$
 \phi(X)\le 4d_0h + {\bf1}_{d_0=-1}\,\frac{6h^2}{1-h},\qquad
 |\phi(X)|\le4h(1-h).
$$
For the first bound, with $t=h/(1-h)$ the correction $4h-\phi(1-2h)$ divided by $h^2/(1-h)$ is $4(t^3+5t^2+9t+1)/(1+t)^4$. It lies in $[0,6]$, since the difference after clearing denominators is $6t^4+20t^3+16t^2-12t+2$, positive for $0\le t<1/10$ and equal to $2(1-3t)^2+2t^2(3t^2+10t-1)$ otherwise. The second bound follows from $|X|(3-X^2)\le2$.

For each intact sign, $\mathbb E d_0h$ equals $-z$ times the corresponding opposite prior mass. Every lighter letter contributes to two such masses. Write $q_0=v^2$ and $D_1=q_0+3$. At the two negative outputs of one sign with opposite masses $m,n$ the opposite joint masses are $(q_0m+n)/D_1,(m+q_0n)/D_1$ and the matching joint mass is at least $L_0/D_1$. Sum the squared numerators over all three pairs of lighter letters. The result is at most $2(q_0^2+1)B^2$ by expansion. Hence
$$
 A\le -8zB+\frac{12(q_0^2+1)}{q_0+3}Bs,\qquad A\le8B .
$$
For the three binary pairs containing $L_0$ the same bound gives a linear contribution $-4\tanh(u)B$ and quadratic cost at most $6\rho^2 Bs/(1+\rho)$ with $\rho=e^{2u}$. On the three remaining pairs the expectation of $\phi$ per unit pair mass is at most $3\tanh(u)/2$. Indeed the two posterior error means are $(g'\pm q)/(1\pm g'q)$ with probabilities $(1\pm g'q)/2$, where $g'=\tanh u$ and $q$ is the absolute prior bias. The plus value is nonnegative, at least as large in magnitude as the minus value and at least as probable. Thus $2X^3-X^5/2$ has nonnegative expectation by oddness and monotonicity. Since $\mathbb E X=g'$, the bound follows. Those three masses sum to $2B$, leaving a nonpositive linear term. Also the three dominant pairs cost at most $4B$ in absolute value by the second sign bound, and the others at most $2B$. We conclude
$$
 C_u\le 6\rho^2 Bs/(1+\rho),\qquad C_u\le 6B .                  \tag{4}
$$


### Two history bounds and the improved binary jump

We use the following bounds, justified for the complete numerical schedule below. Except for births in $[1.94,1.96316)$, the live binary histories on the new interval satisfy $u/a\le1.45$. The exceptional histories have $u/a\le1.8$. Their respective $M$ masses are bounded by
$$
 M_1=.67\cosh(1.5a),\qquad M_2=.03.
$$
Use $\rho_1=v^3,\rho_2=v^4$ in (4) as upper bounds. Define
$$
 C=\frac{12(q_0^2+1)}{q_0+3}+\sum_{j=1}^2\frac{6M_j\rho_j^2}{1+\rho_j},
 \qquad N_0=8+8z+6(M_1+M_2).
$$
The estimates on $A,C_u$ imply $R+8zB\le B\min(Cs,N_0)$. Upper estimates for $C,N_0$ can be used. Let $s_0=N_0/C$ with these estimates. For $0\le s\le3$, $G(s)$ decreases and $sG(s)$ increases up to $15/7$ and then decreases. In using the minimum at the two ends of $[s_0,3]$ we therefore require $s_0G(s_0)\le 3G(3)$. This follows here from $s_0\le1$ and $G(1)=7/24<3G(3)=1/3$. Indeed on $[1.30,1.50]$ the formulas give $C>15.8$ and $N_0<15.1$. On $[1.50,1.90]$ they give $C>24$ and $N_0<18$. For these crude bounds use the left endpoint for $q_0,\rho_1$, omit the positive exceptional term and take $M_1\ge.67$ in $C$. In $N_0$ use the right endpoint for $z,M_1$. The bounds have ample room for the directed rounding in the certificate.

Choose
$$
              0<\theta\le W_0G(s_0)/C,\qquad
              0\le\Delta\le\frac{8z\theta}{3x},\qquad
              u\tanh u=T+\Delta .                               \tag{5}
$$
Enforce $\theta\le1/10$. The bound gives $\theta (R+8zB)\le W_0 Bs G(s)$. Indeed use $Cs$ for $s\le s_0$ and $N_0$ for $s\ge s_0$.

For $t=g\operatorname{atanh}g$, the derivative of $d(g)-d(gq)$ with respect to $t$ is at most $(1-q^2)/2$. Expand numerator and denominator before differentiating in $g$. Their ratio after differentiation is a weighted mean of $(1-q^{2k})/(2k)$ with nonnegative weights. Thus the extra pair cost through (5) is at most $2\Delta mn/(m+n)$ on each pair $m,n$. The three pairs with $L_0$ cost at most $2\Delta B$ and the other three cost at most $\Delta B$. Consequently
$$
 \mathcal E+\theta R
 \le -W_0 BsG(s)+3x\Delta B+\theta R\le0.
$$
This proves (2).

## Schedule and terminal estimates

Read from high $v$ to low $v$. The order matters because the comparison on a high interval depends only on earlier births at still higher $v$.

1. For $v\ge1.96316$ take $F=0$, $u\tanh u=a+\delta_{\lfloor1000v\rfloor}$ with the **unchanged** round 58 signed increments from Shi. The proof in that reference allows any switch in the cell beginning at $1.963$ and $4.06\le V\le4.07$. The mandatory portions of the cohorts are above the current cell, so truncation of the first cell is allowed. The terminal endpoint lies in that range.
2. For $1.94\le v<1.96316$ use $g=.83$ and the finite jump of [Shi, round 30](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0030/jump-integral/report.md) as used in [round 34](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0034/strong-moments/report.md). Here
$$
 x=\frac{\lambda(T+d(b))-z(\ln2+za)}
 {g\operatorname{atanh}g+d(g)-\ln2-za},\qquad F=z-x .
$$
3. On $[1.30,1.90)$ use the improved comparison above, with the exact $F$ there and the cellwise lower increment of [check.py](check.py).
4. For other $1<v<1.94$ use the vertex control of [Shi, round 27](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0027/integrated-prior/report.md). Let $h=.02$ for $v<1.28$, zero otherwise. With $P_0=a/(a+b/(1-b^2))$, replace $C_0$ by $C_0+2h(1+P_0)/(1+d(b)/T)$. Use the certified cellwise lower value of $\min(z,X_0/(C_0-X_0))$ with this modified $C_0$ and $u\tanh u=T+h F/x$ for $h>0$, otherwise $u=a$. When $h>0$ the control has $F<z$ in the interior. This case permits downward rounding of $F$.

Only case 3 needs the two new history bounds. For all times the intact survival to that time satisfies
$$
 P_v\ge f(v)/f(V)>2/5,\qquad f(v)=(v^2+3)/\sqrt v,
$$
since the total intact hazard per unit decrease of $v$ is $(3z-F)/(2v)\le f'(v)/f(v)$. For the lower bound use $f(1)/f(4.07)$. At strong births $\delta\le.03$, so $u/a\le1.45$ by testing $1.45a\tanh(1.45a)\ge a+.03$ at $v=1.963$ and using monotonicity after division by $a$. At ordinary births above 1.30 the ratio is one, and at improved births the numerical certificate checks this upper bound using only the specified controls. At finite births $\operatorname{atanh}(.83)/\ln(1.94)<1.8$. The ratio stays fixed afterwards.

The terminal bound $J<.091$ follows by integrating the specified hazards, irrespective of whether the entropy comparison has yet been proved. Each live nonexceptional history survives with probability at least $1/\cosh(1.45a)$, hence its total live probability on a specified line is at most $.091\cosh(1.45a)$. The $M$ mass is at most $2.9\cdot.091\cosh(1.45a)/.4\le M_1$. On the exceptional interval the per-line birth hazard is at most $.43/(2\cdot1.94)$ and the interval has width below $.024$. Thus its $M$ mass is at most $3.6\cdot.024\cdot.43/(2\cdot1.94\cdot.4)<M_2$. This completes the history estimate without using the conclusion of the entropy comparison.

[Directed verification](certificate.md) gives
$$
 P\le .43310035122698179,\qquad J\le .09085746089651194,\qquad
 m_*-P-J>10^{-8},\quad d_*-2P-3J>2\cdot10^{-8}.
$$
Promote $10^{-8}$ probability mass from zero to plane independently at each site. Both statistics still fit the syndrome comparison. To compare the two expected dimensions, fix all restrictions but one. The projected space there is zero, a line or the plane. The corresponding expected dimension of its intersection depends only on zero, the containment probability, or the mean dimension. This justifies replacing one local law at a time.

On any active site choose a generator through it of weight at most $w$. Each promotion there gains at least one dimension whenever its other sites all have planes. By telescoping over sites this gives expected gain at least $10^{-8}(2/5)^{w-1}$ per active site. Isotropy gives at least $r$ active sites. This proves the entropy inequality at the indicated $p$. For smaller $p$ additional depolarizing noise degrades the observation of the uniform stabilizer word and adds independent syndrome noise. Thus ambiguity increases and deficit decreases with $p$. Finally the coherent information identity and recovery bound of [Qian and Yu, §1](https://github.com/QingyunQian/OpenProblemHunter/blob/92b5e63c200d7548b704010964418ff5cb7bf5da/problems/PC-090483-ldpc-hashing-transition/proof.md) give $k\le n(1-H_2(P_p))-\eta(n-k)+o(n)$ for any reliable family, which proves the claimed strict rate exclusion.
