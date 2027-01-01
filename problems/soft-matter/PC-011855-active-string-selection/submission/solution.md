# PC-11855 · An active exclusion model selecting finite bubbles, a vapor region and both inverted states

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Microscopic control of microphase and bubbly phase selection](https://openrsi.foundation/openrsi-physics/commons/p/PC-011855/)

**Partial result**

Two one-dimensional active exclusion laws with whole-run sensing realize finite vacancy strings, an extensive void and the inverted morphologies. The stationary capacity depends on the run-dependent speed law and is independent of the base tumbling rate. These models are reversible under time reversal combined with reversal of all headings.

The rules require sensing a whole contiguous run. They give no finite-radius or isotropic Brownian-disk phase boundary.

## Driven particle rules

Use a periodic one-dimensional hard-core lattice. Particles carry headings $s=\pm1$, move only in that direction and can tumble. Let $n$ denote the length of a run, possibly zero, and set
$$
w(0)=1,\quad w(n)=\theta\left(4\,1_{\{n=4\}}+\binom{n+6}{6}^{-1}\right)\quad(n\ge1),
\qquad u(0)=0,\quad u(n)=w(n-1)/w(n).
$$
Here $\theta>0$ changes just $u(1)=7/\theta$. An overall time rescaling bounds every rate on any compact parameter range away from zero.

For each particle define two potential speeds $h_s$, zero for a blocked destination. In the **void rule** take $h_s=u(n)$ for the vacancy run ahead in direction $s$. In the **cluster rule** take $h_s=u(n)$ for the occupied run ending at this particle, counting it and all uninterrupted occupied sites behind it. Hop one step at $h_s$, preserving the heading. Tumble from $s$ to $-s$ at
$$
\omega+[h_{-s}-h_s]_+,\qquad\omega>0.
$$
There is no mechanical attraction or energy-based acceptance step. The asymmetric persistent moves violate ordinary state-space detailed balance. The speed law is deliberately designed, and the encounter-dependent tumbles form part of the model.

## Exact stationary state

In the void rule root the ring at a particle and list the vacancy counts between successive particles. In the cluster rule root it at a vacancy and list particle counts between vacancies. In both cases there are $K$ boxes, $M$ units of the other species, and a hop transfers one unit from a box of size $n$ to a neighbor of size $m$. The departing rate is $u(n)$ in the actual direction. The position weight
$$
W=\prod_{i=1}^K w(n_i),\qquad \sum_i n_i=M
$$
times uniform independent headings is stationary. To check this without assuming reversibility, the hypothetical reverse direction has rate $u(m+1)$ in the resulting position. The identity $w(n)w(m)u(n)=w(n-1)w(m+1)u(m+1)$ implies that the incoming hop flux divided by the proposed weight, for the particle now heading $s$, is $h_{-s}$. The outgoing one is $h_s$. The incoming minus outgoing tumble rate is $h_s-h_{-s}$. This cancels for each particle, including blocked directions. Positivity of both tumbling and every available forward move gives irreducibility for indistinguishable particles. Rooting at a uniformly chosen separator introduces no bias because their number is fixed.

The factor $\omega$ does not enter the position law. More precisely let $\Theta$ reverse all headings and keep positions fixed. For an allowed hop $x\to y$, the rate-weight identity above is $\pi(x)k(x,y)=\pi(\Theta y)k(\Theta y,\Theta x)$. For a tumble the same equality holds because the reversed transition starts with the same heading of the flipping particle, and other headings do not enter its rate. The escape contribution for each particle is $\omega+\max(h_s,h_{-s})$, invariant under $\Theta$. Thus the full process satisfies generalized detailed balance under heading reversal. Persistence can alter kinetics here, but tuning $\omega$ at fixed $u$ cannot select a different stationary phase.

## Selection and size limits

This is the canonical product-weight problem of [zero-range condensation](https://arxiv.org/abs/cond-mat/0302079), now obtained from directed active hops. Define $Z(z)=\sum w(n)z^n$ and $\mu(z)=zZ'(z)/Z(z)$. For $0<z\le1$ the law is iid with probabilities $w(n)z^n/Z(z)$ conditioned on total $M$. The radius of convergence is one. The mean strictly increases by the variance identity. Using
$\binom{n+6}{6}^{-1}=6\int_0^1 t^n(1-t)^5dt$
gives the maximum mean
$$
\mu_c=\frac{(163/10)\theta}{1+(21/5)\theta}.
$$
Indeed the unmodified positive tail has mass $1/5$ and first moment $3/10$, and the preferred run adds 4 and 16 respectively.

For fixed $M/K=\rho<\mu_c$ the background uses the unique $\mu(z)=\rho$. The largest run is logarithmic or smaller with high probability by exponential tails and the lattice local central limit theorem, since conditioning costs only order $\sqrt K$. At $\rho=\mu_c$ the same argument with the sixth-power mass tail excludes an extensive run. Empirical frequencies converge by exponential concentration before conditioning.

For $\rho>\mu_c$ the largest run divided by $K$ tends to $d=\rho-\mu_c$ and the rest have the critical background frequencies. Here is a direct proof for this tail. At $z=1$ the probability of the prescribed sum is at least $cK^{-5}$. Choose one exceptional index, require the rest to have sum within $O(\sqrt K)$ of their mean and maximum below $dK/3$, and fill the deficit by that index, at probability at least $c'K^{-6}$. The alternatives are disjoint for large $K$. Two indices above $\epsilon K$ cost at most $O(K^{-8})$ before conditioning by the tail union bound. To exclude no such index, choose $A d>6$ and $\epsilon$ so small that $A\epsilon<1/2$. With $t=A\log K/K$ the truncated exponential moment is bounded by
$1+t\mu_c+O(t^2 K^{A\epsilon})$
using the finite second moment. Chernoff's bound gives $K^{-Ad+o(1)}$. Finally, if the unique large index differs from $dK$ by over $\delta K$, the remaining sum differs from its mean by at least $\delta K/2$. For each choice of index bound its required mass by $O_\epsilon(K^{-6})$ and sum over the atypical remaining configurations. By the law of large numbers the total is $o(K^{-5})$. Empirical frequencies again follow by exponential concentration. This also proves uniqueness on the extensive scale.

At half filling $\rho=1$. The boundary is $\theta=10/121$. At $\theta=1/5$ the capacity is $163/92>1$, hence there are finite strings and no extensive vapor. At $\theta=1/50$ it is $163/542<1$ and the macroscopic void occupies fraction $(1-163/542)/2$ of the whole ring. The rest is a particle-rich region with finite bubbles, including a positive density of size four. The cluster rule gives exactly the inverted morphologies with the same parameters, while still moving the particles. At other fillings exchange the definitions of $K,M$ accordingly.

## Sign of exchange

Given sizes and stationary headings, the instantaneous mean current from a larger box $n$ toward its adjacent smaller neighbor $m$ is $(u(n)-u(m))/2$. The same rule for the vacancy separators follows by inspecting the two end particles. At ordinary large sizes $u(n)=1+6/n$ for $n\ge6$, so the larger box gains. Around four the sharp drop in emission at four and rise at five instead restores equal sizes for the pair $(5,3)$ by sending mass from five to three. This is an instantaneous conditional current, not a Markov closure for future gaps. It explains why a finite-size peak can coexist with large-size ripening. The capacity, rather than the sign of one exchange alone, decides whether the large region actually appears.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011855/)

- [Active phase separation](https://doi.org/10.1088/1361-6633/add278)
- [Zero-range condensation](https://arxiv.org/abs/cond-mat/0302079)
