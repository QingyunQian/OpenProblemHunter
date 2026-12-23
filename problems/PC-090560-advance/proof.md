# A power-scale remainder for weak Bell-edge squashed entanglement

[PC-90560](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90560) · [Prior result #4801](https://github.com/OpenRSI-Foundation/physics-commons/issues/4801) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/41f1b7b86ea8aaf37d4170e1075d1d62f252ac3a/problems/PC-090560-squashing-edges)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

On every two-weight Bell edge with probabilities (1±c)/2 the difference between the formation upper bound and unrestricted squashed entanglement is nonnegative and O(c³ ln(1/c)) as c decreases to zero. This upgrades the logarithmically small relative remainder in #4801 to a power-scale bound. We do not claim equality at fixed c.

## Argument

We use nats, $a=c^2/4$, $L=\ln(1/c)$, $p=(1-\sqrt{1-c^2})/2$. The commuting trial gives $E(c)\le h(p)$ with binary entropy h. We prove a lower bound uniform in the extension dimension. The improvement comes from **paying for atypical spectral pairs using the tangent deficit of the first term**, instead of throwing away their entire probability using a concentration estimate.

### Reduction and split

We recall the integral setup in [#4801](https://github.com/OpenRSI-Foundation/physics-commons/issues/4801), based on [Ahmed and Smith](https://arxiv.org/abs/2609.14031) and Zhang's integral method as cited in #4801. The two branches in a purification are normalized matrices M,N of overlap c. The average of the two conditional binary entropies is the conditional entropy for equal-prior signals $A=(MM^*\oplus M^*M)/2$ and the corresponding B from N. Their affinity is at least c by the singular-vector Cauchy–Schwarz inequality (bound the product of the left and right basis overlaps by half the sum of their squares). Thus it suffices to lower bound this entropy f for every affinity at least c.

Let $R=\operatorname{diag}(A,B)/2$, K exchange the blocks, and $r_i$ be eigenvalues in a block-adapted basis. Under the ordered-pair probability $r_i|K_{ij}|^2$, put
$$
 t=2\sqrt{r_i r_j}/(r_i+r_j),\quad w=t/c,\qquad \mathbb E w\ge1 .
$$
The last fact follows by pairing orientations. Let $P_s=R/(R+sI)$ and $U_s=\sqrt{P_s}K\sqrt{P_s}$. As in #4801,
$$
 f=\mathbb E g(t)+\sum_{m\ge2}\frac1{2m}\int_0^\infty\operatorname{Tr} U_s^{2m}ds,\qquad
 g(t)=\frac{t^2}{2\sqrt{1-t^2}}\ln\frac{1+\sqrt{1-t^2}}t .
$$
Indeed f is the entropy of R minus that of $R+\sqrt R K\sqrt R$. Integrating the log determinant ratio after shifting by s and pairing opposite eigenvalues gives the positive series. Its first term integrates $r_i r_j/((r_i+s)(r_j+s))$ and yields the displayed g with continuous endpoints.

At each s retain only the off-diagonal blocks between indices $r_i>s/c$ and the rest. This operation contracts Schatten norms by averaging with a negative unitary conjugate. The two blocks have equal singular values, so diagonal Jensen on the high side gives
$$
 \operatorname{Tr}U_s^{2m}\ge2\sum_{i:\,r_i>s/c}
 \left(\frac{r_i}{r_i+s}\sum_{j:\,r_j\le s/c}|K_{ij}|^2\frac{r_j}{r_j+s}\right)^m.
$$
Substitute $s=r_i a v$ in each row. On $I=[16c,1/c]$ the first index is high. On the good set $1/5\le w\le2$, for the larger-first orientation
$$
 aw^2\le r_j/r_i=\frac{c^2w^2}{(1+\sqrt{1-c^2w^2})^2}\le 4c^2 .
$$
Hence the second index is low on I. The larger-first orientation carries at least $1-4c^2$ of the combined mass at each good unordered pair. Jensen over rows with probabilities $r_i$, followed by summing the powers, yields
$$
 f\ge\mathbb E g(t)+a\int_I F\big((1-O(c))\mathbb E[1_{\rm good}X_v(w)]\big)\,dv,
\quad X_v(w)=\frac{w^2}{v+w^2},\quad F(x)=-\ln(1-x)-x .
$$
One may take the prefactor $(1-4c^2)/(1+c/4)$. It is outside the expectation but inside F.

### Matched tangents

At $X_v(1)$ the derivative of F is $1/v$. Its tangent gives
$$
 f\ge\mathbb E g(cw)+a\left[1+\mathbb E J(w)-O(c L)\right],
\qquad J(w)=\int_I\frac{1_{\rm good}X_v(w)-X_v(1)}v\,dv.
$$
Indeed $\int_0^\infty F(1/(1+v))dv=1$ by the series $\sum_{m\ge2}1/(m(m-1))$. The omitted tails cost $O(c L)$ by the logarithm at zero and inverse square decay at infinity. The prefactor loss costs at most $O(c)\int_I dv/v$.

Set $b=\int_I 2/(1+v)^2\,dv\in[0,2]$. On the good interval $J(1)=0$, $J'(1)=b$ and $J(w)\ge b(w-1)-C(w-1)^2$ uniformly since $|\partial_w^2 X_v(w)|/v\le C/(1+v)^2$. Outside it $J(w)\ge-L-O(1)$ by integrating $1/(v(1+v))$. We claim uniformly for $0\le w\le1/c$,
$$
 g(cw)-g(c)-cg'(c)(w-1)+a[J(w)-b(w-1)]\ge0
$$
for all sufficiently small c. Here are all ranges. On $[0,2c]$, $g''(t)\ge L-O(1)$ by the explicit formula ($g''(t)=\ln(2/t)-3/2+O(t^2\ln(1/t))$). The g deficit divided by a is therefore at least $(2L-O(1))(w-1)^2$. This absorbs the good-set error and also the full bad loss below $1/5$ since $2(4/5)^2>1$. For $w>2$ with $cw$ in a fixed small convex neighborhood of zero, continue the deficit by the tangent at 2 in w. The lower bound there is $2L-O(1)$ and the slope at least $4L-O(1)$, more than the bad loss $L+O(1)+2(w-1)$. Finally away from that neighborhood g has a positive minimum whereas the original tangent is uniformly $O(c L)$ and $a(L+1+w)=O(c)$. This proves the claim without any concentration hypothesis.

Average and use $cg'(c)+ab>0$ and $\mathbb E w\ge1$. We obtain $f\ge g(c)+a-O(acL)=h(p)-O(c^3L)$ by expansion at zero. All constants are independent of the spectral list, as needed for the unrestricted infimum.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
