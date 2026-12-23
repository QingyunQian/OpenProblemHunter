# PC-9138 | The sign of the heat remainder and a quantized Fourier tail

Let $V\ne0$ be real, bounded and compactly supported, as in the question. Write $d=2m+5$, $m\ge0$, and use the unitary Fourier transform. The following conclusions concern poles in the wavenumber plane.

* **Every such potential has infinitely many distinct poles if $d=5,9,13,\ldots$.**
* In dimensions $7,11,15,\ldots$, finitely many poles require $V\in H^m$ and

  ```math
  \lim_{R\to\infty} R\int_{|\xi|>R}|\xi|^{2m}|\widehat V(\xi)|^2\,d\xi
  \ \in\ c_d\{1,2,3,\ldots\},\qquad
  c_d=\frac{(4\pi)^{d/2}\prod_{j=0}^{m-1}(\alpha-j)}
  {\sqrt\pi\int_0^1 [u(1-u)]^\alpha\,du},\quad \alpha=m+\tfrac12 .
  ```

  In particular $`H^{(d-4)/2}`$ suffices here. For each fixed nonzero potential of the stated class, all nonzero real couplings multiplying it give infinitely many poles except possibly a locally finite set.

This leaves open the exceptional tails in the second assertion.

## The finite-pole expansion

Use [Smith and Zworski, *Heat traces and existence of scattering resonances for bounded potentials*](https://arxiv.org/pdf/1411.5420), abbreviated SZ. Their result gives infinitely many poles with $H^{m+1}$ regularity and at least one for general $V$. We retain the **sign** of the first nonintegral power one step earlier in the regularity argument.

Assume finitely many poles. They have finite multiplicities. Write $H=-\Delta+V$. Then

$$
 F(t)=(4\pi t)^{d/2}\operatorname{tr}(e^{-tH}-e^{t\Delta})
     =P(t)+A t^{m+5/2}+o(t^{m+5/2}),\qquad
 A=(4\pi)^{d/2}N/2,\quad N\in\mathbb N_{>0},
 \tag{1}
$$

where $P$ is a polynomial of degree at most $m+2$ without constant term.

Here are details of the input from SZ §§2.2–2.4. Use the finite factorization preceding (2.11) and the relative trace formula (2.9). The polynomial phase derivative is even of degree at most $d-1$, giving integer powers after Gaussian integration and normalization. The constant term vanishes since $`F(t)=O(t)`$ by the heat series. The remaining derivative is integrable by (2.11), so its integral with the Gaussian tends to (2.12). Adding the negative eigenvalues and threshold contribution gives, in the counting notation there, with $`m_0`$ denoting their threshold index,

$$
 N/2=K-K'/2+m_0/2+J_1/2+J_2.
$$

Here $K'\le K$, and the remaining counts are nonnegative. In particular if this vanished, there would be no bound-state terms, threshold term or remaining factors, and the normalized trace would be exactly polynomial. The inverse direction of SZ Theorem 3 would give arbitrarily high Sobolev regularity, contradicting their infinite-pole theorem under the finiteness assumption. This derivation of (1) uses no a priori Sobolev hypothesis.

## Isolating the signed term

Equation (1) has the expansion through $t^{m+1}$ with a bounded $`O(t^{m+2})`$ remainder. SZ Theorem 3 gives $V\in H^m$ (automatic for $`m=0`$). In their Duhamel series the linear term is exactly linear after normalization. All terms of order $k\ge3$ together give a polynomial through degree $m+2$ with error $`O(t^{m+3})`$. Indeed for $3\le k\le m+2$ apply Proposition 3.2 with $m+3-k\le m$ derivatives. For $k\ge m+3$ use (3.7).

The normalized quadratic term, by convolution of the two free kernels or the proof of SZ Proposition 3.1, is

$$
 \frac{t^2}2\int_0^1\int_0^\infty e^{-t u(1-u)y}\,d\mu(y)\,du,\qquad
 \mu=(|\xi|^2)_*(|\widehat V(\xi)|^2\,d\xi).
$$

The factor $1/2$ comes from reflecting the time difference $u$ to $1-u$. Set

$$
 R_j(z)=(-1)^{j+1}\left(e^{-z}-\sum_{\ell=0}^j(-z)^\ell/\ell!\right),\quad
 B(t)=\int R_m(ty)\,d\mu(y),\qquad
 G(t)=\int_0^1 B(tu(1-u))\,du .
$$

$`R_0(z)=1-e^{-z}`$ and $`R_j'=R_{j-1}`$ for $j\ge1$. Thus all these remainders are nonnegative and increasing on the positive axis. Also $`R_m(z)=o(z^m)`$ at zero and $`R_m(z)\le C_m z^m`$ globally. The finite $`m`$th moment and dominated convergence give $`G(t)=o(t^m)`$. By uniqueness the integer coefficients just obtained coincide with $P$. Subtract them from (1) and divide by $t^2/2$ to get

$$
 (-1)^{m+1}G(t)=2A t^\alpha+o(t^\alpha).
$$

For $m$ even this is impossible. In particular in dimension five the normalized quadratic correction after its leading term is nonpositive, and the cubic term is already too small to offset the positive $t^{5/2}$ term.

## The other parity

Let $m$ be odd and put $`b=\int_0^1[u(1-u)]^\alpha du`$. We first recover $`B(t)\sim (2A/b)t^\alpha`$. Indeed changing variables on either side of $u=1/2$ gives

$$
 \int_0^s \frac{B(y)}{\sqrt{s-y}}\,dy=2\sqrt s\,G(4s).
$$

Applying the same integral operator again gives $`\pi\int_0^s B(y)\,dy`$ by Tonelli and the elementary beta integral. The right side before this second integration is asymptotic to the corresponding expression for $`B_*(y)=(2A/b)y^\alpha`$. Positivity of the kernel preserves this equivalence since the relative error is uniformly small on $`(0,s]`$. Thus the primitives are equivalent. Bounding the derivative by the two secants on $`[(1-\varepsilon)s,s]`$ and $`[s,(1+\varepsilon)s]`$, then sending $\varepsilon\downarrow0$, proves the assertion by monotonicity.

The same secant argument applies $m$ more times. For $0\le j\le m$ differentiation gives $`B^{(j)}(t)=\int y^j R_{m-j}(ty)\,d\mu`$, increasing, with differentiation justified by the moment bound. Hence

$$
 B^{(m)}(t)=\int (1-e^{-ty})y^m\,d\mu(y)\sim C\sqrt t,\qquad
 C=(2A/b)\prod_{j=0}^{m-1}(\alpha-j).
$$

For $`U(s)=\int_{y>s} y^m\,d\mu(y)`$, Tonelli now gives $`\int_0^\infty e^{-ts}U(s)\,ds=B^{(m)}(t)/t`$. For completeness the measures $`\sqrt L\, U(Lx)\,dx`$ therefore have Laplace transforms converging to $C/\sqrt t$ for every $`t>0`$ as $L\to\infty$. This implies convergence on compact intervals of $`(0,\infty)`$ to $`(C/\sqrt\pi)x^{-1/2}dx`$. Indeed multiply by $e^{-x}$ and push to $`[0,1]`$ by $x\mapsto e^{-x}$. All polynomial moments, including total mass, converge to those of the indicated tilted limit. Polynomial approximation proves weak convergence and we may undo the tilt on compact intervals. Monotonicity of $U$ and one-sided averages next to $x=1$ yield $`\sqrt L\,U(L)\to C/\sqrt\pi`$. Take $L=R^2$ to obtain the claimed normalization.

For $V\in H^{m+1/2}$ the displayed tail tends to zero by comparison with the tail of the integrable next half-order weight. Finally, scaling $V$ by a real nonzero number scales the limit by its square, preserving existence or nonexistence of a finite positive limit. This proves the coupling assertion.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [redacted original session record](trace/session_trajectory_redacted.jsonl) and [research summary](trace/log.md).
