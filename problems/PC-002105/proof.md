# A positive-coefficient test for collapse below the inverse square-root scale

Let $p$ be a prime congruent to $5$ or $23$ modulo $24$, $n=p+1=6m$. My results are a dimension-explicit lower bound, an equivalence for small thresholds and obstructions to a uniform subsequence. They leave existence of that subsequence open.

## The tilted distribution

Use the extended Hermitian self-dual quaternary QR code with enumerator $W$. I use the transitivity, shortening relation, M3 signs and positive endpoint of [Zurel, Jana and de Silva](https://mzurel.github.io/files/papers/2603.18560.pdf), in particular their Theorem 4. Fix the invariant normalization
$$
 W=\sum_{j=0}^{m} a_j (x^2+3y^2)^{3j}\,[y^2(x^2-y^2)^2]^{m-j}.
$$
This choice of generators specifies the $a_j$ even if a different invariant convention is used. They are integers by successively matching $y^{2k}$ in $W(1,y)$ starting with $k=0$ (the system is unit triangular in reverse order).

On the extended stabilizer state measure every qubit in the T eigenbasis, writing $A_k$ for the probability of exactly $k$ minus outcomes. With $z=\epsilon/(2-\epsilon)$ define
$$
 A(z)=\sum A_k z^k=2^{-n} W(1+z,i(1-z)/\sqrt3)
 =\sum_{j=0}^m a_j(-1/108)^{m-j} z^{3j}(1-z^3)^{2(m-j)} .
$$
Indeed the one-site test is $|T+\rangle\langle T+|+z|T-\rangle\langle T-|$. In the stabilizer expansion a word of weight $w$ has sign $(-1)^{w/2}$ and every nonidentity local Pauli has the same expectation on $T+$. Substitution gives the second equality. In particular all coefficients are nonnegative, $A_k=0$ unless $3\mid k$, and
$$
 A_0=(-1/108)^m a_0\ge108^{-m},\qquad A_3/A_0=-2m-108a_1/a_0.
$$
Nonvanishing follows from the positive endpoint result in Theorem 4 (or the congruence argument there).

The extended state is the maximally entangled purification of the shortened rank-two code projector divided by two. Indeed tracing out the extra coordinate keeps exactly the shortened stabilizers and the one-site reduction is maximally mixed. Thus applying the input density as a test on the other $p$ coordinates gives the decoded state on the last coordinate up to a fixed transpose and basis change, since contraction with a maximally entangled state transposes the compressed input. The pure-input plus outcome there is certain since $A_1=0$ and $A_0>0$. This fixes the target axis under that identification. The T twirl leaves its two probabilities unchanged.

Coordinate transitivity gives the fraction $k/n$ of weight-$k$ mass with the final coordinate minus. Equivalently, the signed test polynomial for each distinguished coordinate is the same by the one-coordinate design property of the extended code. Nonzero field multipliers simply permute X,Y,Z in the sign convention. Thus output odds are $A'(z)/(nA(z)-zA'(z))$. Success is positive for noisy inputs by full rank. Strict improvement is exactly
$$
 (1+z^2) A'(z)<n z A(z).                                     \tag{1}
$$
Let $z_*$ denote the threshold in odds. The conversion back to the problem is $\epsilon_{\rm th}=2z_* /(1+z_*)$.

## A scalar with no coefficient cancellations

Define
$$
 F(z)=\sum_{k\ge3}\frac{k A_k}{n A_0}z^{k-2},\qquad F(r)=1 .
$$
There is a unique positive root $r$ since $A_n=A_0>0$. Inequality (1) becomes
$$
 \sum_{k\ge3}\frac{k A_k}{n A_0}z^{k-2}
 \left(1-\frac{n-k}{k}z^2\right)<1.                          \tag{2}
$$
Hence $z_*\ge\min(r,1)$. If $nr^2\le 1/4$ then
$$
 r\le z_*\le (1+nr^2)r .
$$
In fact write $u=nr^2$ and evaluate at $z=(1+u)r$. The left of (2) is at least $(1+u)(1-u(1+u)^2/3)>1$ because $(1+u)^3<3$. Thus on **any** prime subsequence
$$
 \sqrt n\,\epsilon_{\rm th}\to0\quad\Longleftrightarrow\quad
 \sqrt n\,r\to0,
 \qquad \epsilon_{\rm th}\sim2r\quad\text{in this regime}.
$$
For example, writing $R=A_3/A_0$, if $R> n\sqrt{n-3}/2$, then at $z=1/\sqrt{n-3}$ the cubic term alone exceeds one in (2) and all others are nonnegative. In particular $R/n^{3/2}\to\infty$ forces $z_*\le(1+o(1))n/(3R)$ by $r\le n/(3R)$.

## Uniform-subsequence constraints and an unconditional bound

If $z_*\ge z_0>0$, (1) forces $A(z)/(1+z^2)^{n/2}$ to decrease up to $z_0$. For every $0<k<n$ with $k/(n-k)\le z_0^2$, evaluate at $z=\sqrt{k/(n-k)}$ and retain one coefficient. With $h$ the natural binary entropy,
$$
 A_k/A_0\le\exp\big((n/2)h(k/n)\big).
$$
This tests a whole linear range of weights. At the small-weight edge the cubic test above is stronger.

For an unconditional quantitative guarantee, each individual T outcome string has probability at most $2^{-n/2}$. To see this, bound its stabilizer expansion by $2^{-n}\sum_{v\in C}3^{-|v|/2}$ for the extended code $C$. The two halves in a systematic generator $[I\ M]$ are both information sets since Hermitian self-duality gives $M\bar M^t=I$. Cauchy–Schwarz over codewords with these two halves bounds the sum by $(1+3/3)^{n/2}$. Consequently $A_k\le\binom nk 2^{-n/2}$. Setting $B=108^m 2^{-n/2}=(27/2)^m$ gives
$$
 F(z)\le B\sum_{k\ge3}\binom{n-1}{k-1} z^{k-2}
 \le B(n-1)^2 z e^{(n-1)z}/2.
$$
In particular $z_*\ge [B(n-1)^2]^{-1}$, since the last exponential is less than two at that argument. This is exponentially small. It upgrades a nonvanishing statement to an explicit bound but cannot establish a positive asymptotic floor.

## Checks

The accompanying script reconstructs the two extremal enumerators at lengths 6 and 30 from the distance data, independently expands the measured polynomial, tests positivity and the cubic identities, and isolates the first loss of improvement with a Bernstein positivity bound on the whole preceding interval. The threshold examples check the convention against the published table. They are not new records.
