# Two-term laws for squashed entanglement on Bell edges

For [PC-90560, proposal #4121](https://github.com/OpenRSI-Foundation/physics-commons/issues/4121) let $E(c)$ be the unrestricted squashed entanglement of the Bell distribution $((1+c)/2,(1-c)/2,0,0)$ **in nats**. Divide all results by $\ln 2$ for bits. Bell permutations are local-unitary equivalent (Pauli translations and the single-qubit Clifford action on the three nonidentity Paulis generate all permutations).

For $a=c^2/4$, $L=\ln(1/c)$ we obtain

$$
E(c)=a\big(\ln(1/a)+1\big)+O\left(a\,\frac{\ln L}{L^{1/3}}\right),\qquad c\downarrow0.
$$

For $\epsilon=1-c$ we obtain

$$
E(c)=\ln 2-\frac{\epsilon}{4}\big(\ln(4/\epsilon)+1\big)
+O(\epsilon^{11/10}\ln(1/\epsilon)),\qquad c\uparrow1.
$$

Both constant coefficients after the logarithms matter. The first expansion matches the formation bound through order $c^2$. The second matches the pure-signal trial through order $\epsilon$. Neither equality with a finite trial is asserted at a fixed interior point.

## Inputs and normalization

We use [Ahmed and Smith, Section 2](https://arxiv.org/pdf/2609.14031v2) and [Zhang, Section 5 and Proposition 2, version 1](https://yuxuanzhang1995.github.io/assets/pdf/agentic/squashing-a-dephased-bell-pair-v1.pdf). We give the reduction to fix factors. For a purification on $ABEF$, support on $00,11$ writes the state as $(|00\rangle|M\rangle+|11\rangle|N\rangle)/\sqrt2$ with normalized matrix amplitudes of overlap $c$. Half the conditional mutual information is the average of the two binary conditional entropies on $E,F$. Take densities $A=(MM^\dagger\oplus M^\dagger M)/2$ and $B$ analogously for $N$. Their binary conditional entropy is this same average, and their affinity $\operatorname{Tr}\sqrt A\sqrt B\ge c$ by Cauchy–Schwarz on singular-vector overlaps as in Ahmed and Smith. Conversely any densities of affinity $c$ give a trial via $M=\sqrt A,N=\sqrt B$.

Let $R=\operatorname{diag}(A,B)/2$, let $K$ swap blocks and write $r_i$ for the eigenvalues of $R$ in a block-adapted basis. Set $P_s=R/(R+sI)$ and $U_s=\sqrt{P_s}K\sqrt{P_s}$. In these coordinates define a probability law on ordered pairs by $w_{ij}=r_i|K_{ij}|^2$, with random variable $t=2\sqrt{r_i r_j}/(r_i+r_j)$, ignoring zero mass. Its mean is the affinity. Write $f$ for the trial entropy. Zhang's representation is

$$
f=\sum_{m\ge1}\frac1{2m}\int_0^\infty\operatorname{Tr}U_s^{2m}\,ds
\ \ge -\tfrac12\int_0^\infty\ln(1-\mathbb E k_u(t))\,du,\quad
k_u(t)=\frac{t^2}{4u+(1-u)^2t^2}.\tag{1}
$$

Indeed $f=S(R)-S(R+\sqrt R K\sqrt R)$ since the latter matrix has the nonzero spectrum of $(A+B)/2$. Integrating the log determinant ratio of the shifted matrices and using the paired spectrum of $U_s$ gives the series. Jensen on the diagonal of $U_s^2$, substitution $s=r_i u$, then Jensen with weights $r_i$ gives the bound after averaging the two orientations. For $m=1$ these steps are equalities. All the series terms are nonnegative.

## Weak coherence

The first term is $\mathbb E g(t)$ with

$$
g(t)=\tfrac12\int_0^\infty k_u(t)\,du
=\frac{t^2}{2\sqrt{1-t^2}}\ln\frac{1+\sqrt{1-t^2}}{t}.
$$

Use continuous endpoints. Commuting signals with diagonals $(p,1-p),(1-p,p)$, $p=(1-\sqrt{1-c^2})/2$, give the binary entropy $h(p)=a(\ln(1/a)+1)+O(a^2 L)$. We need only consider $f\le h(p)$.

**Concentration under the ordered-pair law.** At zero $g(t)=\frac12t^2\ln(2/t)+O(t^4\ln(1/t))$, $g'(t)=t\ln(2/t)-t/2+O(t^3\ln(1/t))$ and $g''(t)=\ln(2/t)-3/2+O(t^2\ln(1/t))$ by direct differentiation. Thus for small $c$ the tangent at $c$ supports $g$ on the full interval. Indeed $g$ is convex on a fixed neighborhood of zero and elsewhere has positive minimum while this tangent tends uniformly to zero. On $[0,2c]$ the second derivative is at least $L/2$. Outside that interval the tangent deficit stays at least $c^2L/4$ by convexity until the end of the neighborhood and by positivity thereafter. Consequently for $0<\eta<1$,

$$
\Pr(|t/c-1|>\eta)\le
\frac{4(h(p)-g(c))}{\eta^2 c^2L}=O((\eta^2 L)^{-1}).
$$

This uses $\mathbb E t\ge c$ and $g'(c)>0$. Take $\eta=L^{-1/3}$. On the good event the smaller-to-larger eigenvalue ratio is $t^2/(1+\sqrt{1-t^2})^2=a(1+O(\eta))$. The orientation with smaller first eigenvalue has only $O(a)$ mass on this event by the weight ratio. In particular a set of ordered pairs of weight $1-O(\eta)$ has $d a\le r_j/r_i\le 2a$ where $d=1-O(\eta)$ is positive and at most one.

**Retaining both copies of the singular spectrum.** This step improves on scalar Jensen for the higher terms of (1). At each $s$ split the indices into high $r_i>s/c$ and low $r_i\le s/c$. Dropping the two diagonal blocks of $U_s$ contracts every Schatten norm (average $U_s$ with its negative conjugated by the block sign). Both off-diagonal blocks have identical singular values. Jensen on the high side therefore gives

$$
\operatorname{Tr}U_s^{2m}\ge 2\sum_{i\ {\rm high}}
\left(\frac{r_i}{r_i+s}\sum_{j\ {\rm low}}|K_{ij}|^2\frac{r_j}{r_j+s}\right)^m.
$$

Substitute $s=r_i a v$ separately in each row. On $2c\le v\le1/c$ all the selected pairs have high first and low second index. The product of the two rational factors is at least $(1+av)^{-1}d/(d+v)$. Jensen over the rows with weights $r_i$ shows that the integrated trace is at least

$$
2a\int_{2c}^{1/c}\left(\frac{b}{1+v}\right)^m dv,\qquad b=1-O(\eta),\quad 0<b\le1,
$$

with the same $b$ for all $m$. One can take $b$ equal to the selected mass times $d/(1+c/4)$.

Summing only $m\ge2$ in (1), the resulting bound divided by $a$ is at least

$$
\sum_{m\ge2}\frac{b^m}{m(m-1)}-O(c\ln(1/c))
=b+(1-b)\ln(1-b)-O(c\ln(1/c)).
$$

Indeed at $b=1$ the summed integrand is $\ln(1+1/v)-1/(1+v)$, controlling both omitted tails. This supplies $a(1-O(\eta\ln(1/\eta)))$ beyond $g(c)=a\ln(1/a)+O(a^2 L)$, as required. In comparison the scalar right side of (1) at the point mass $t=c$ supplies only $a/2+o(a)$ beyond $g(c)$, by integration with the two denominator roots of $k_u$.

## Nearly pure pairs

Use the tangent to $-\ln(1-x)$ in (1) at $x=c k_u(1)$. The reference integral equals $J_c=\ln2-h((1-\sqrt c)/2)$ by differentiation in $c$ and the value at zero. This is also a feasible upper bound using two pure signals of squared overlap $c$. The lower bound is

$$
f\ge J_c+\tfrac12\mathbb E B_c(t),\quad
B_c(t)=\int_0^\infty
\frac{(1-t)-(1+t)(1-t)4u/[4u+(1-u)^2t^2]}{u^2+2u+\epsilon}\,du.
$$

Here we discarded a nonnegative term proportional to $\mathbb E t-c$. The numerator is $(k_u(t)-t k_u(1))/k_u(1)$.

For $t\ge\epsilon^{1/10}$ the numerator is at least $3(1-t)/4$ on $0\le u\le t^2/32$, since $4u+(1-u)^2t^2\ge t^2$. Elsewhere it is at least $-(1-t)$. Hence

$$
B_c(t)\ge (1-t)\left[\tfrac14\ln\frac{t^2}{32\epsilon}-\tfrac12\ln(1+64/t^2)\right]\ge0
$$

for all sufficiently small $\epsilon$, using $u^2+2u+\epsilon\le3u+\epsilon$ in the first interval. Below the cutoff the numerator is at least $-t$, so $B_c(t)\ge-O(\epsilon^{1/10}\ln(1/\epsilon))$. This event has probability at most $\epsilon/(1-\epsilon^{1/10})$ by the mean constraint. This proves the second expansion by expanding $J_c$.

## Scope and verification

Zhang's parity flag comparison in Section 5 also passes either expansion to four-label distributions with mass $1-\delta$ on the stated pair and the same conditional weights, at an additional error at most $h(\delta)+\delta\ln2$. Thus the constant terms persist for $\delta=o(c^2/\ln(1/c))$ and $\delta=o(\epsilon/\ln(1/\epsilon))$, respectively. The interior simplex and exact edge values at fixed mixed entanglement remain open.

Run `python3 check.py` with Python 3.11+ for illustrative high-precision comparisons, a log-mesh integral check on the commuting example and the near-pure cutoff test. The proof is uniform over all finite conditioning dimensions and uses no numerical extrapolation.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
