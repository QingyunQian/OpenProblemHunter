# Polynomial gains beyond the square root for Haar products by a uniform subspace tube bound

Qingyun Qian and Huai-Ming Yu

## A uniform estimate

Take independent Haar unit vectors $x,y$ in $\mathbb C^D$. Fix a complex linear space $L\subset\mathbb C^D\otimes\mathbb C^D$ of dimension at most $r<D^2$ and let $Q$ project onto its orthogonal complement. Put $k=\lfloor\sqrt r\rfloor+1$. For $0<\delta<1$,
$$
\Pr\{\|Q(x\otimes y)\|\le\delta\}
\le 2^D\big[(k^2\delta)^{D-k+1}+\delta^{D-k+1}\big]. \tag{1}
$$
There is no assumption on bases for $L$, or on coefficients in an approximant.

For a unit vector $x$, write $T_x y=Q(x\otimes y)$. Call $x$ exceptional if $T_x^\dagger T_x$ has at least $k$ eigenvalues at most $\delta$. Outside the exceptional set, the event in (1) requires the squared norm of the projection of $y$ on a fixed (conditional on $x$) subspace of dimension $D-k+1$ to be at most $\delta$.

**Exceptional fibers.** All exceptional vectors lie within distance $k\sqrt\delta$ of a single space of dimension at most $k-1$. This is immediate if their span has dimension less than $k$. Otherwise choose $k$ of them maximizing the positive volume $\sqrt{\det X^\dagger X}$ of the column matrix $X=[x_1,\ldots,x_k]$. Compactness follows by continuity of the ordered eigenvalues. For each $i$ take an isometry $U_i$ from $\mathbb C^k$ onto a small-eigenvalue subspace of $T_{x_i}^\dagger T_{x_i}$. Set
$$
M(z_1,\ldots,z_k)=\sum_i x_i\otimes U_i z_i.
$$
The map factors as a block isometry followed by $X\otimes I$, so $\|Mz\|\ge\sigma_{\min}(X)\|z\|$. Also $\|QMz\|\le\sqrt\delta\sum_i\|z_i\|\le\sqrt{k\delta}\|z\|$. Because $k^2>r$, some unit $z$ is killed by $(I-Q)M$. Hence $\sigma_{\min}(X)\le\sqrt{k\delta}$.

In a least right singular unit vector of $X$ choose an entry $i$ of modulus at least $1/\sqrt k$. Dividing the corresponding linear combination by that entry shows that $x_i$ has height at most $k\sqrt\delta$ above the span of the other columns. Replacing this column by any exceptional vector cannot increase volume. The base is unchanged and has positive volume, proving the assertion for the entire set.

The squared projection length of a complex Haar vector onto an $a$-plane has distribution $\mathrm{Beta}(a,D-a)$ for $0<a<D$, by normalizing independent complex Gaussians. Integrating the density up to $u\le1$ and dropping the factor $(1-t)^{D-a-1}$ gives at most $\binom{D-1}{a}u^a\le2^D u^a$. The weaker bound holds also for $a=D$ by determinism and for $u>1$. Applying it first to exceptional $x$ and then conditionally to $y$ proves (1).

## Consequences for the question

There are at most $2^{b}$ stabilizer rays on $n$ qubits with $b=(2n+1)n$, by choosing $n$ signed Pauli generators. A rank at most $r\ge1$ approximant lies in one of at most $2^{br}$ spans, padding with repeated generators of the span. For even $n$, $D=2^{n/2}$, and $\delta=2^{-p}$, (1) gives a failure probability for the strict lower bound $\chi_\delta(x\otimes y)>r$ of at most
$$
2^{br+D+1-(p-n)(D-\lfloor\sqrt r\rfloor)}. \tag{2}
$$
Here $k^2\le D^2$. This also applies when some stabilizer vectors in a chosen span are dependent.

Take any fixed polynomial $p=p(n)\ge n^3$ eventually. With $r=\lfloor Dp/(16n^2)\rfloor$, we have $\sqrt r=o(D)$ and $br\le(2+1/n)Dp/16$. The exponent in (2) is at most $-Dp/2$ for all sufficiently large even $n$. Integrality and the computational basis upper bound on each factor give, off that failure set,
$$
\chi_\delta(x\otimes y)>\frac{Dp}{16n^2}
\ \ge\ \frac{p}{16n^2}\sqrt{\chi_\delta(x)\chi_\delta(y)} .
$$
Thus the gain over the square root can be any prescribed polynomial by choosing $p$. The exponential number of bits that would be needed to get a fixed exponent gain from this estimate is outside the question.

Finally keep $n$ fixed, set $r=D^2-1$ and send $\delta$ to zero in (1) after the finite union. Exact rank is $D^2$ almost surely. Each factor likewise has full exact rank $D$ by the finite union of proper subspaces. This answers the exact entry point.

## Sources

- [PC-2389](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2389)
- [Quadratic lower bounds on the approximate stabilizer rank](https://arxiv.org/abs/2305.10277)
