# The cost of a macroscopic angular momentum deficit in the bosonic LLL

Use analytic functions times $e^{-|z|^2/2}$ with ordinary area measure. Write $E$ for the expectation of $\sum_{i<j}\delta^{(2)}(z_i-z_j)$ restricted to the LLL, $L$ for mean angular momentum, and $\rho$ for particle density. Then $\int |x|^2\rho(x)\,dx=L+N$. Constants rescale with the contact convention.

**Theorem.** For any sequence of states, including mixtures,
\[
 E=o(N)\quad\Longrightarrow\quad \liminf L/N^2\ge1.
\]
Thus for $0<c_1\le L/N^2\le c_2<1$ both the exact sector minimum and the convexified yrast curve are $\Theta_{c_1,c_2}(N)$. In particular there is no zero specific energy interval extending to any fixed filling above $1/2$. Conversely the specific energy vanishes when $L/N^2\to1$. No uniform many-body spectral gap is an input.

## 1. An estimate restricted to a disk

Use a disk of radius $R$ with center $x$, area $A=\pi R^2$, in magnetic translation coordinates $z$ about $x$. Split the particle configuration into $k$ particles in the disk and the rest outside, with the usual binomial weight. Integrating out the exterior gives a positive operator of trace $\Pr(N_D=k)$ on the symmetric disk Bargmann space (the Gaussian remains in the norm). Indeed for each fixed exterior configuration the analytic part after magnetic translation is analytic separately in the interior variables. This restriction of wavefunctions requires no hard boundary condition on a Hamiltonian.

Use $W=\sum_{i=1}^k e^{-s|z_i|^2}$ on the disk with fixed $s>0$, compressed to analytic functions. Its eigenvalues on symmetrized monomials are sums of
\[
 w_m=\frac{\int_0^{R^2}v^m e^{-(1+s)v}dv}{\int_0^{R^2}v^m e^{-v}dv}
 \le q^{m+1}+\epsilon_R,\qquad q=(1+s)^{-1},\qquad A\epsilon_R\to0 .
\]
For $m\le\lfloor R^2/2\rfloor$ the missing gamma tail is at most $e^{-R^2/2}2^{m+1}$ by the exponential moment. For larger $m$ use the monotone decrease of $w_m$ by likelihood ratio ordering and its exponentially small bound at the cutoff. Thus the error is uniform.

Let $H_D$ count contact pairs inside the disk by the positive diagonal restriction form on these wavefunctions. Both $H_D$ and $W$ preserve total angular degree. In each finite homogeneous block every kernel polynomial of $H_D$ is divisible by $\prod_{i<j}(z_i-z_j)^2$, by analyticity and exchange symmetry. For every monomial in it the sum of the exponents on **any** $h$ variables is at least $h(h-1)$ by the internal pair factors. Consequently, for sorted exponents $m_i$,
\[
 \sum_i q^{m_i+1}\le\sum_{i=1}^k q^{2i-1}\le B_s=\frac{q}{1-q^2}.
\]
Indeed $\sum_i(u-m_i)_+=\max_h(hu-\sum_{i\le h}m_i)$ is bounded by the same expression on $0,2,\ldots,2k-2$. Integrate against the positive second derivative of $q^{u+1}$ on $u\ge0$. Monomial orthogonality now gives $W\le B_s+k\epsilon_R$ in expectation on the kernel.

Restrict temporarily to $k\le K$ and total degree $\le KM$ with $K,M$ fixed positive integers. For every $\eta>0$ one has as quadratic forms on these blocks
\[
 W\le (B_s+\eta)I+\epsilon_R k+C(R,K,M,\eta)H_D .
\]
In fact let $P$ project onto the kernel in a block. Bound the cross term by $\eta\|P\psi\|^2+(K^2/\eta)\|(1-P)\psi\|^2$. The orthogonal complement has a positive minimum eigenvalue when present, and there are finitely many blocks. This is the only gap estimate needed.

## 2. Integrable errors on translating the disk

All integrals below over $x$ are over the entire plane. Use $E_D(x)$ for the local pair form averaged over all sectors. Then $\int E_D(x)dx=AE$ by counting centers containing the coincident point. Also $\int\mathbb E N_D(x)dx=AN$.

For the discarded high counts one needs uniform integrability. With the plane projected field $\psi(y)$ write $n(y)=\psi^\dagger(y)\psi(y)$ and $T_D=\int_D n(y)dy$. The projection of the one-body disk indicator is a positive contraction $B$, so the physical count second moment is $\langle T_D^2+d\Gamma(B-B^2)\rangle$. This follows by separating the terms in the two counts on the same particle. It is at most $\langle T_D^2+T_D\rangle$. By vector Cauchy–Schwarz and $[\psi(y),\psi^\dagger(y)]=1/\pi$,
\[
 \int\mathbb E N_D(x)^2 dx
 \le AN + A^2\int\langle n(y)^2\rangle dy
 = AN+A^2(2E+N/\pi).
\]
The contribution to the integral of $W$ from $k>K$ is therefore at most this quantity divided by $K$.

For the remaining discarded degree blocks with $k\le K$ and degree $>KM$, some orbital has $m>M$. Their probability is bounded by the expected number in the high disk modes. The latter is at most $b_M$ times the expected number in the concentric disk of radius $2R$, where
\[
 b_M=\sup_{m>M}\frac{\int_0^{R^2} v^m e^{-v}dv}{\int_0^{4R^2}v^m e^{-v}dv}\to0 .
\]
This follows by expanding just one variable in a power series with all other coordinates unrestricted, applying angular orthogonality on each disk and summing over particles. For example bounding the denominator on $[2R^2,3R^2]$ gives geometric decay for fixed $R$. Restriction to the small disk of the other particles and summation over counts gives the same one-particle expectation. Since $W\le K$ here the integrated cost is at most $4K b_M AN$.

## 3. Sharp density cap after smoothing

Set $w(x)=\int_{|y-x|<R}e^{-s|y-x|^2}\rho(y)dy$ and $Z=\pi(1-e^{-sR^2})/s$. Applying Section 1 on the retained blocks and keeping the positive errors in Section 2 gives
\[
 \int (w-B_s-\eta)_+ dx
 \le \epsilon_R AN + C A E+
 \frac{AN+A^2(2E+N/\pi)}K+4K b_M AN .
\]
This use of the positive part avoids integrating a constant on the plane. The density $w/Z$ has mass $N$ and second moment at most $L+N+NR^2$. Clip it at $(B_s+\eta)/Z$. The mass loss is bounded by the displayed right side divided by $Z$. Any density of mass $m$ bounded by $D$ has second moment at least $m^2/(2\pi D)$ by filling a centered disk.

Take the lower limit as $N$ tends to infinity with $E/N\to0$, then $M\to\infty$ and $K\to\infty$ in that order. The finite-block constant need never be uniform in these cutoffs. We obtain
\[
 \liminf\frac L{N^2}\ge
 \left(1-\epsilon_R A/Z\right)_+^2\frac{Z}{2\pi(B_s+\eta)} .
\]
Send $R\to\infty$, $\eta\downarrow0$, then $s\downarrow0$. The last ratio becomes $(1+q)/2\to1$. This proves the theorem's lower bound by contradiction for any fixed $c_2<1$ and works directly for the convex hull.

## 4. Upper bounds and the endpoint

For fixed $c_1>0$ choose an integer $h$ with $1/(2h)<c_1$. Fill successive orbitals with up to $h$ particles each, giving angular degree $N^2/(2h)+O(N)$. Move one particle from the highest occupied orbital up by the required nonnegative integer deficit to reach the sector. Its Fock state has $\rho\le h/\pi$ by the plane kernel, and $E\le\int\rho^2\le hN/\pi$ by the direct and exchange terms. Interpolation gives the convex version.

For a sharper upper bound near the Laughlin endpoint put $n$ particles in orbitals $0,\ldots,n-1$, one each, and the other $M'=N-n$ in a Laughlin state multiplied by $\prod_i z_i^n$. These factors use disjoint orbital spaces. The outer contact energy vanishes and its density is at most $1/\pi$ since $\langle n(y)\rangle^2\le\langle n(y)^2\rangle=\langle n(y)\rangle/\pi$ there. The inner energy is at most $n/\pi$ and the cross term $2\int\rho_{\rm in}\rho_{\rm out}$ at most $2n/\pi$. The angular deficit below $N(N-1)$ is $nN-n(n+1)/2$. For any target deficit $o(N^2)$ take the smallest covering $n=o(N)$, then raise the angular momentum by pure center-of-mass excitation without increasing energy. Explicitly decompose into center powers and relative states, choose a nonzero component of no larger Rayleigh quotient, and attach the required normalized center power. Contact is identity on the center factor. Above the endpoint ordinary Laughlin multiples suffice. This proves the stated vanishing.

The bounds match in order of growth. They leave the specific energy function, individual cusp locations and identification of topological phases open.
