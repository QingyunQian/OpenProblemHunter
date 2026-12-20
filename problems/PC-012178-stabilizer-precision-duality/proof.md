# A variational formula for the precision tradeoff and a finite-block test for a strict stabilizer-rank exponent gap

Qingyun Qian and Huai-Ming Yu

## Variational theorem

Take $x_n=|H\rangle^{\otimes n}$ and use base-two logarithms. Write $\chi$ for exact stabilizer rank and $\chi_\delta$ for approximate rank with unrestricted normalization. Put
$$
E=\lim_n n^{-1}\log\chi(x_n),\qquad
\Gamma(c)=\limsup_n n^{-1}\log\chi_{2^{-cn}}(x_n)\quad(c>0).
$$
For $0\le\lambda\le2$, set $\theta=2/(2+\lambda)$ and define a cost over finite **exact** decompositions into arbitrary nonzero vectors of the same register:
$$
A_\lambda(x)=\inf_{\sum v_i=x}
\left[\sum_i(\chi(v_i)\|v_i\|^\lambda)^\theta\right]^{1/\theta}.
$$
Then
$$
\boxed{\quad a(\lambda):=\inf_{n\ge1}\frac{\log A_\lambda(x_n)}n
=\sup_{c>0}\{\Gamma(c)-\lambda c\}\quad} \tag{1}
$$
for $0<\lambda\le2$. At zero $a(0)=E$ and we make no exchange of the zero-slope limit with exact precision. The infimum on the left is a limit by submultiplicativity under tensor products. For unit targets $A_\lambda\ge1$ since $0\le\lambda\theta\le1$ and the triangle inequality applies. Subadditivity of exact rank gives $A_0=\chi$. In fact (1) works for powers of any fixed single-qubit unit vector.

In particular each finite exact decomposition supplies an affine upper bound
$\Gamma(c)\le n^{-1}\log A_{\rm trial}+\lambda c$,
where the trial cost is the displayed expression without the infimum. The optimized intercept is sharp at each slope. Taking the infimum over the lines gives a concave majorant. We do not assume that $\Gamma$ is concave.

## The finite dimensional inequalities

For an arbitrary unit $n$-qubit vector $x$, let
$M=\sup_{0<\delta<1}\chi_\delta(x)\delta^\lambda$.
We prove
$$
M\le 4^{1/\theta} A_\lambda(x),\qquad
A_\lambda(x)\le (1+n)^{1/\theta}\,12 M . \tag{2}
$$

**Sampling.** Fix a decomposition, $r_i=\chi(v_i)$, $z_i=\|v_i\|/\sqrt{r_i}$ and $q=\lambda\theta\in(0,1]$. Write $C=\sum_i r_i z_i^q$, the trial cost to the power $\theta$. Sample independent indicators $B_i$ with probabilities $p_i=\min(1,z_i/t)$ and use $y=\sum_i B_i v_i/p_i$. Then
$$
\mathbb E\chi(y)\le\sum_i r_i p_i\le Ct^{-q},\qquad
\mathbb E\|y-x\|^2=\sum_i r_i z_i^2(1/p_i-1)\le Ct^{2-q}.
$$
Indeed for $z_i<t$, $z_i/t\le(z_i/t)^q$ and $tz_i\le t^{2-q}z_i^q$. Larger terms have zero variance. Cross terms vanish by independence and centering, without orthogonality. Take $t=(\delta^2/(4C))^{1/(2-q)}$. Markov's inequality for cost and squared error gives a realization of error at most $\delta$ and rank at most $4Ct^{-q}=4^{1/\theta}C^{1/\theta}\delta^{-\lambda}$. This yields the first inequality.

**Reverse decomposition.** For $0\le j\le n$, take a best approximant $y_j$ of rank at most $2^j$ by projection onto a best stabilizer span. There are finitely many spans, $\|y_0\|\le1$, and $y_n=x$. Let $e_j=\|x-y_j\|$. If $e_j>0$, taking $\delta\uparrow e_j$ from below gives $2^j e_j^\lambda\le M$. This remains true for zero error. Now telescope from $y_0$ through the increments $y_{j+1}-y_j$. Each nonzero increment has rank at most $3\cdot2^j$ and norm at most $2e_j$, so its rank times its norm to power $\lambda$ is at most $12M$. The first vector costs at most $1\le M$ in this convention. This proves (2).

## Passing the supremum through the exponent

By (2) the limit of $n^{-1}\log M_n$ exists and equals $a(\lambda)$. Each fixed $c>0$ gives one direction of (1). For the other write $f_n(c)=n^{-1}\log\chi_{2^{-cn}}(x_n)$, nondecreasing in $c$ and bounded by 1. It is enough to maximize $f_n(c)-\lambda c$ for $0<c\le 2/\lambda$ since larger $c$ gives a negative value and the supremum is nonnegative. Round $c$ up on a fixed finite grid with mesh at most $\epsilon$. This costs at most $\lambda\epsilon$. The limsup of a finite maximum is the maximum of the limsups. Sending $\epsilon$ to zero proves (1), including sequences with $c$ approaching zero.

## The H endpoint and the original existential question

For unit $v$ write $F(v)=|\langle x_n,v\rangle|^2$. Then
$$
A_2(x_n)=\min_{F(v)>0,\ \|v\|=1}\frac{\chi(v)}{F(v)}=:T_n. \tag{3}
$$
The minimum exists by projecting onto finitely many spans. The lower bound follows by pairing any exact decomposition with $x_n$ and using $|\langle x_n,v_i\rangle|\le\sqrt{\chi(v_i)/T_n}\|v_i\|$. Conversely the uniform average of tensor products of local identity and Hadamard gates is $|x_n\rangle\langle x_n|$. Average their images of $v$ and divide by $\langle x_n,v\rangle$. This exact decomposition costs at most $\chi(v)/F(v)$, proving (3).

The Clifford averaging mechanism and its application to fidelity bounds are prior work (see sources, especially Sec. 5.3 of arXiv:2612.22763). For clarity, the finite formula gives
$$
(1-\delta^2)T_n\le\chi_\delta(x_n)\le 16 T_n/\delta^2.
$$
The first bound follows by normalizing a best projection, the second from (2). Thus the fixed-error exponent exists, equals $a(2)$ for every $0<\delta<1$, and
$$
a(2)\le\Gamma(c)\le\min(E,a(2)+2c).
$$
Any rate below $a(2)$ forces exponentially small squared fidelity by $T_n\ge2^{na(2)}$. In particular a strict gap in the question exists **if and only if** some finite $m$ and unit $v$ satisfy $\chi(v)/F(v)<2^{mE}$. In the affirmative case every $0<c<(E-a(2))/2$ works. This reduction does not by itself determine the unknown strict comparison.

## Sources

- [PC-12178](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12178)
- [Bravyi et al., low-rank stabilizer decompositions](https://arxiv.org/abs/1808.00128)
- [Stabilizer Ranks, Barnes Wall Lattices and Magic Monotones, Theorem 8](https://arxiv.org/abs/2503.04101)
- [Exponential lower bounds on approximate stabilizer rank from planar tensor stability, Sec. 5.3](https://arxiv.org/abs/2612.22763)
- [Related fixed-error criterion for general targets](https://hexagonmath.org/pdf/2612.04009v1)
