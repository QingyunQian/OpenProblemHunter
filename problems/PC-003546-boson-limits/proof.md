# Two orders of the semiclassical limit give different connected form factors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

## Result

[PC-3546](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3546) allows a choice of interacting boson family, spectral diagnostic and normalization. Here is an exactly computable example. For a fixed nonzero real $u$, our dimension-normalized connected spectral form factor obeys
$$
\begin{aligned}
 \lim_{N\to\infty}\lim_{M\to\infty}K_{M,N}(u)&=1+\frac1{\sqrt{1+4u^2}},\\
 \lim_{M\to\infty}\lim_{N\to\infty}K_{M,N}(u)&=1,\\
 \lim_{N,M\to\infty,\ N/M\to\rho}K_{M,N}(u)&=
 1+\frac1{\sqrt{1+4u^2(1+\rho)^2}}\qquad(0\le\rho<\infty).
\end{aligned}
$$
Here $\varepsilon=\hbar/S=1/M$ and $M$ is odd. The excess over one comes entirely from **distinct occupation states**. It survives subtraction of the disconnected term. The family is integrable and the diagnostic probes a weakly split reversal symmetry at a specified spectral scale. This example does not assert universal behavior of classically chaotic rays or a local spacing law.

## A particle Hamiltonian and its field limit

Take $N\ge 2$ identical bosons on the circle of length $2\pi$. In units of a fixed action $S$, momenta in the invariant band $|p|<S/2$ are $x_j=j/M$ for $-m\le j\le m$, $M=2m+1\ge5$. This is the band of plane waves $\exp(ij\theta)$ at $\hbar=S/M$. Work in its full symmetric $N$-particle space of dimension $D=\binom{N+M-1}{N}$. Every function of the momenta preserves this band. Energies are in a fixed unit $E_0$.

Let $W$ be a real, symmetric, dimension-independent random pair kernel invariant under simultaneous reversal $(x,y)\mapsto(-x,-y)$. A specific smoothness choice is given below. With $T=D/N$ put
$$
 H/E_0=\sum_{a=1}^N x_a^2+
 \frac{1}{N-1}\sum_{a\ne b}
 \left[W(x_a,x_b)+\frac{u}{T}\sin(2\pi(x_a+x_b))\right],
 \qquad x_a=p_a/S .
 \tag{1}
$$
Here the sum is over ordered distinct particles. In (1) particle labels index operators, whereas $j$ indexes modes. The random kernel gives a genuine order-one interaction per particle in both limits. The sine term explicitly breaks reversal and is scaled to resolve the splitting. Both limits use the same rule $u/T=uN/D$. The dimensionless observation time is $E_0t/\hbar=T$, the inverse of the nominal full-band spacing $N/D$ in these units. Define the global connected statistic by
$$
 Z=\mathrm{Tr}\,e^{-iT H/E_0},\qquad
 K_{M,N}(u)=D^{-1}(\mathbb E_W |Z|^2-|\mathbb E_W Z|^2).
$$
This convention uses no fit to the sample density. It specifies a global inverse-spacing time and no individual-level unfolding.

At fixed $N$ this is the quantization of a particle action Hamiltonian on a momentum band of fixed width. The grid spacing tends to zero, the typical wavelengths are $O(M^{-1})$, and the principal classical flow keeps momenta constant and translates angles with velocities given by the momentum derivatives of the limiting symbol. At fixed $M$ the mean-field symbol in normalized amplitudes $\sum_j|a_j|^2=1$ is
$$
 h(a)=\sum_j x_j^2 |a_j|^2+\sum_{j,k}W(x_j,x_k)|a_j|^2|a_k|^2.
$$
Indeed a product condensate has ordered pair counts $N(N-1)|a_j|^2|a_k|^2$ in expectation. Dividing its energy by $N E_0$ gives the displayed limit. The rescaled mode operators have commutators $\delta_{jk}/N$ and the classical field evolves by $i\dot a_j=\partial_{\bar a_j}h$ in single-particle time units. The vanishing probe does not alter either principal symbol. It changes accumulated phases at the specified observation time.

## Selecting the coherent pairs

For definiteness start with a centered real Gaussian field $G$ on the two-torus with covariance
$$
 \mathbb E G(x,y)G(x',y')=
 \sum_{a,b\in\mathbb Z}(1+a^2+b^2)^{-8}
       e^{2\pi i(a(x-x')+b(y-y'))}.
$$
This may be realized by conjugate-paired Gaussian Fourier coefficients. Expected absolute summability after up to five derivatives follows by summing $O((1+|a|+|b|)^{-3})$. Average over interchange and simultaneous reversal to obtain $W$. The same field law is used on all grids.

A Fock state is a weak composition $n$ of $N$ into $M$ modes. Set
$$
 Q(n)=nn^t-\operatorname{diag}n,\qquad
 Rn=(n_{-j})_j,\qquad Q_+(n)=(Q(n)+Q(Rn))/2 .
$$
The random energy in that state is $\langle G,Q_+(n)\rangle/(N-1)$ using the grid pairing. Two compositions have the same $Q_+$ precisely when they coincide up to reversal. In fact, its row sums recover $(N-1)e$ with $e=(n+Rn)/2$. Subtracting $ee^t-\mathrm{diag}(e)$ recovers the outer product of $(n-Rn)/2$, which determines this real vector up to sign.

If the matrices differ, their difference $C$ has a half-integer entry of modulus at least $1/2$. Using only the Fourier modes $-m\le a,b\le m$ in the covariance and applying finite Parseval gives
$$
 \mathrm{Var}\langle G,C\rangle\ge c M^{-16}\,M^2\sum_{j,k}|C_{jk}|^2
 \ge c' M^{-16}.
$$
The same lower bound holds for a single $Q_+(n)$. The Gaussian characteristic function thus bounds the sum of the unwanted normalized terms, including the disconnected term, by
$$
 2D\exp[-c''D^2/(N^4 M^{16})].
$$
This vanishes at fixed $N\ge9$ as $M\to\infty$, and at fixed $M\ge5$ as $N\to\infty$. Only a tail of the fixed-$N$ limits is needed. In the simultaneous limits $N\le C M$, eventually $D\ge\binom{M+11}{12}$ and $\log D=O_C(M)$, which also suffices.

Write $F_j=\sum_\ell n_\ell e^{2\pi i j\ell/M}$. The dimensionless odd pair observable is
$$
 B(n)=\frac{\operatorname{Im}(F_1^2-F_2)}{N-1}.
$$
The self-pair subtraction is essential. The kinetic energies agree on reversal and $B(Rn)=-B(n)$. Uniform expectation over compositions, denoted $\mathbb E_n$, therefore gives
$$
 K_{M,N}(u)=1+\mathbb E_n e^{-2iuB(n)}-\Pr_n(n=Rn)+o(1).
 \tag{2}
$$
This avoids double-counting diagonal terms. There are $\binom{\lfloor N/2\rfloor+m}{m}$ fixed compositions, by choosing equal occupations on paired modes and allocating the remainder to mode zero. The square of this count is at most $D$ by Vandermonde's identity. The correction vanishes.

## Three limit calculations

**Short wavelengths first.** At fixed $N$, the probability of no repeated mode is $\binom{M}{N}/D\to1$. Conditional on this event the modes are an unordered sample without replacement. Their phases converge to those of $N$ independent uniform circle points. Now let $N$ tend to infinity. By the two-dimensional central limit theorem $F_1/\sqrt N$ converges in law to a circular Gaussian $Z_0$ of mean square modulus one. Also $F_2/N\to0$ in probability. Hence $B$ converges in law to $\operatorname{Im}Z_0^2$.

**Joint scaling.** A convenient exact sampler first takes independent mean-one exponentials $E_j$ and puts $p_j=E_j/\sum E_\ell$. Then sample $N$ modes independently with probabilities $p$. Integrating the multinomial mass over the uniform simplex gives $N!(M-1)!/(N+M-1)!$ for every composition. Write $z_j=e^{2\pi i j/M}$ and $\mu=\sum p_j z_j$. The centered independent summands $(E_j-1)z_j$ give
$$
 \sqrt M\,\mu\ \Longrightarrow\ Z_1,\qquad
 \sum p_j z_j^2\ \longrightarrow\ 0\quad\text{in probability}.
$$
Here $Z_1$ has the same circular law as $Z_0$. The real covariance follows from $\sum z_j=\sum z_j^2=0$, the denominator obeys the law of large numbers and the exponential tails imply Lindeberg's condition. Conditional on $p$, the centered sampling noise $(F_1-N\mu)/\sqrt N$ tends to an independent copy $Z_2$. More explicitly its summands before scaling have modulus at most two, conditional real covariance tending in probability to $I_2/2$, and the conditional characteristic function tends in probability to the deterministic Gaussian characteristic function by Taylor expansion with remainder $O(N^{-1/2})$ for each fixed frequency. Boundedness gives joint convergence with $\sqrt M\mu$ and independence in the limit. The conditional variance of $F_2/N$ is at most $1/N$. Thus
$$
 F_1/\sqrt N\Longrightarrow Z_2+\sqrt\rho\,Z_1,\qquad
 B\Longrightarrow(1+\rho)\operatorname{Im}Z_0^2 .
$$
For independent standard real normals $X,Y$ one has $\operatorname{Im}((X+iY)/\sqrt2)^2=XY$. Conditioning on $X$ gives $\mathbb E e^{-ivXY}=(1+v^2)^{-1/2}$. Bounded continuous convergence in (2) gives the first and third formulas.

**Many particles first.** Keep odd $M\ge5$ fixed. Freeze occupations except at modes zero and one, and vary $l=n_1$ with $n_0+n_1$ fixed. The phase $-2u B(n)$ is a quadratic in $l$ with leading coefficient $a/(N-1)$, where $a=-2u\operatorname{Im}(z_1-1)^2\ne0$. The sum of the exponentials over any such interval is $O_{u,M}(\sqrt N)$ uniformly in the other occupations. To see this, successive phase increments are an arithmetic progression of step $2a/(N-1)$ spanning a bounded interval. Excise increments within $N^{-1/2}$ of $2\pi\mathbb Z$. This discards $O_{u,M}(\sqrt N)$ terms. On each remaining interval telescope by dividing the successive exponential differences by $e^{i\Delta}-1$. The endpoint magnitudes and total variation of this reciprocal are $O(\sqrt N)$, using its constant real part and monotone cotangent imaginary part between poles. There are only $O_{u,M}(1)$ intervals. There are $O_M(N^{M-2})$ frozen choices while $D$ has order $N^{M-1}$. The average in (2) therefore tends to zero. This proves the second formula.

## Check without a reversal symmetry

Use just the interchange average of $G$, retaining no reversal constraint, and compare traces for the **same** sample at probe values $+u$ and $-u$. For the connected cross form factor replace $|Z|^2$ by $Z(+u)\overline{Z(-u)}$ and subtract the corresponding product of means. Now the row sums of $Q$ itself determine $n$, so only equal occupations survive the Gaussian bound. The result is $\mathbb E_n e^{-2iuB(n)}+o(1)$, hence the three answers above minus one. This gives a separate parametric diagnostic with no reversal doublets.

The mechanism in both calculations is the sum of two independent fluctuation sources. Sampling the particles supplies unit variance. Fluctuations of the occupation weights supply the additional $\rho$. These alter the spectral phase difference even though the probing term vanishes in the limiting energy per particle.
