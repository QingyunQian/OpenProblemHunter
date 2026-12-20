# PPT dilution distinguishes spectra of two-qubit Bell mixtures

Qingyun Qian and Huai-Ming Yu

## 1. Statement

Write $P=\Phi_2$, $Q=(I\otimes Z)P(I\otimes Z)$, and $D=(I-P)/3$. Put $q=1-F$ and

$$
\rho=(1-q)P+qQ,\qquad \iota=(1-q)P+qD .
$$

Let $E$ denote the cost in [PC-90454](https://github.com/OpenRSI-Foundation/physics-commons/issues/3591). Thus the error is the trace norm on the **whole** block of $n$ pairs and tends to zero. Both the channel and its conjugate by Bob's input and output partial transposes must be CPTP. We use $\Gamma$ for partial transpose, $\ln$ for natural logarithms and $h_2$ for binary entropy in bits.

**Theorem.** For every $0<q\le 1/16$,

$$
 E(\rho)-E(\iota)>\frac{11q}{480\ln 2}.
$$

In particular, at $F=97/100$,

$$
 E(\iota)\le 1-\tfrac12(h_2(q)+q\log_2 3)
 < 1-\frac{\ln 8+1/2}{32\ln 2}\le E(\rho).
$$

The two expressions differ by more than $0.00467825$ ebits per pair. For **every** Bell spectrum with largest entry $1-q$, uniformly as $q\downarrow0$,

$$
 E(\rho_{\mathbf p})=1-\tfrac q2\log_2(1/q)+O(q).
$$

This answers Question 2. We leave the exact costs in Question 1 open. Sections 2–5 give a direct proof from the channel definition. Section 6 supplies a separate finite witness at the same fidelity in the broadcast linear program suggested in the question.

## 2. A converse from one boundary derivative

Let $\omega_n$ be the output on a maximally entangled state of Schmidt rank $M=2^{\lceil rn\rceil}$. The input partial transpose is the swap divided by $M$, of trace norm $M$. Trace-norm contraction on Hermitian operators under the conjugated channel gives

$$
 \|\omega_n^\Gamma\|_1\le M.
$$

This uses the actual output. Taking the partial transpose of a small approximation error could incur an exponential loss.

For the dephased target put $H=Q$. For the general Bell target with dominant projector $P$ put $H=I-P$. In both cases the target has probabilities $1-q,q$ on the orthogonal projectors $P,H$ and lies in their joint span of ranges. Define

$$
 G(z)=\operatorname{Tr}\big[\omega_n(P+zH)^{\otimes n}\big].
$$

The coefficients are nonnegative, $G(1)\le1$ and $G(1)\to1$. Moreover

$$
 q_n=\frac{G'(1)}{n G(1)}\longrightarrow q .
$$

Indeed the coefficient effects are orthogonal projectors for the error count on the retained subspace. Their sum and their weighted sum with weights $k/n$ both lie between zero and the identity. On the target the expectations are $1,q$, so ordinary vanishing trace error suffices. We impose no product, symmetry or support restriction on $\omega_n$.

Let $S$ swap one pair. Then $P^\Gamma=S/2$ and $Q^\Gamma=(Z\otimes Z)S/2$. For real $t$,

$$
 \|P^\Gamma+itH^\Gamma\|_\infty=\tfrac12\sqrt{1+c t^2},\qquad
 c=1\ (H=Q),\quad c=9\ (H=I-P).
$$

In the first case the two involutions commute. In the second the eigenvalues are $(1+it)/2$ and $(-1+3it)/2$. Trace duality therefore gives $|G(it)|\le M 2^{-n}(1+ct^2)^{n/2}$.

For all sufficiently large $n$ define, in the unit disk,

$$
 u(z)=\frac{\ln G(1)-\ln|G(z)|}{n},\qquad
 \lambda_n=\ln 2-\frac{\ln M}{n}+\frac{\ln G(1)}{n}.
$$

Coefficient positivity gives $u\ge0$. It is harmonic except at zeros where it diverges to $+\infty$. We have

$$
 u(it)\ge\lambda_n-\tfrac12 c t^2,\qquad
 \lim_{x\uparrow1}\frac{u(x)}{1-x}=q_n .
$$

We next translate the lower barrier on an imaginary segment to a lower bound on the real boundary slope.

## 3. Slit comparison

Choose $0<a<1$, set $A=ca^2/2$ and use the semicircle probability measure

$$
 d\mu(t)=\frac{2}{\pi a^2}\sqrt{a^2-t^2}\,dt,\qquad -a\le t\le a .
$$

Its mean is zero and its second moment is $a^2/4$ by $t=a\cos\theta$. The Green potential

$$
 v(z)=A\int\ln\left|\frac{1+itz}{z-it}\right|d\mu(t)
$$

vanishes on the unit circle and is harmonic off $i[-a,a]$ in the disk. It is continuous across the slit including its endpoints. Indeed the numerator stays away from zero and a bounded density makes the local logarithmic singularity uniformly integrable, with contribution $O(\delta|\ln\delta|)$ from a neighborhood of radius $\delta$.

For $|y|\le a$,

$$
 -\int\ln|y-t|d\mu(t)=\ln(2/a)+\tfrac12-y^2/a^2 .
$$

To verify this, take $y=a\cos\phi$ and $t=a\cos\theta$. The measure becomes $(1-\cos 2\theta)d\theta/\pi$ on $[0,\pi]$. Factoring the cosine difference into two sines gives the Fourier expansion

$$
 -\ln|\cos\phi-\cos\theta|=\ln 2+2\sum_{j\ge1}\frac{\cos(j\phi)\cos(j\theta)}{j}.
$$

For integration first insert $s^j$, $0<s<1$, by expanding $-\ln|1-se^{iw}|$ at $w=\phi\pm\theta$. As $s\uparrow1$, the squared modulus is $(1-s)^2+4s\sin^2(w/2)$, giving an integrable logarithmic bound for $s\ge1/2$, even at $\phi=0,\pi$. Only the second harmonic contributes beyond the constant, giving $-\cos(2\phi)/2$. This proves the identity.

Jensen's inequality gives $\int\ln(1-ty)d\mu(t)\le0$. Hence

$$
 v(iy)\le A(\ln(2/a)+1/2)-\tfrac12 c y^2 .
$$

If $\lambda_n\ge A(\ln(2/a)+1/2)$, then $u\ge v$ on the slit and the outer circle. The minimum principle gives $u\ge v$ inside as well, by removing small neighborhoods of any zeros of $G$ where $u-v$ diverges. Along the real radius both vanish at one. Differentiating the kernel there is legitimate since the slit is separated from one. Thus

$$
 q_n\ge A\int\frac{1-t^2}{1+t^2}\,d\mu(t)
 \ge A(1-a^2/2).
$$

Whenever $q<A(1-a^2/2)$ this is impossible for all sufficiently large $n$. Taking the limit of $\lambda_n$ and then the infimum of feasible rates proves

$$
 \boxed{\displaystyle E\ge1-\frac{A}{\ln2}\big(\ln(2/a)+1/2\big)
 \quad\text{if}\quad A=ca^2/2,\quad q<A(1-A/c).}
$$

For $\rho$, take $a=1/4$, $A=1/32$. The threshold $31/1024$ strictly exceeds $3/100$.

## 4. A channel for typical error counts

We first record a sufficient condition for preparing a state $\sigma$. Suppose

$$
 Y\ge0,\quad Y^\Gamma\ge0,\quad -Y\le\sigma^\Gamma\le Y,\qquad T=\operatorname{Tr}Y.
$$

For integer $M\ge T+1$ measure $\{\Phi_M,I-\Phi_M\}$ and prepare $\sigma$ on success and $Y^\Gamma/T$ otherwise. This channel is CPTP and maps $\Phi_M$ to $\sigma$. After conjugating with the two partial transposes the measure-and-prepare expression can be regrouped by the symmetric and antisymmetric input swap projectors. The corresponding output operators are

$$
 \frac{\sigma^\Gamma+(M-1)Y/T}{M},\qquad
 \frac{-\sigma^\Gamma+(M+1)Y/T}{M}.
$$

Both are positive and have trace one, proving complete PPT preservation on arbitrary inputs.

Take $W(z)=P+zD$ for the isotropic state. The normalized state conditional on exactly $k$ errors is

$$
 \sigma_{n,k}=\binom nk^{-1}[z^k]W(z)^{\otimes n}.
$$

For any $N>n$, let $\zeta$ range over the $N$th roots of unity and fix $0<t\le1$. Write $R(z)=|W(z)^\Gamma|$ for the positive matrix modulus. Use

$$
 \sigma_{n,k}^\Gamma=\frac{\sum_\zeta \zeta^{-k}(W(t\zeta)^\Gamma)^{\otimes n}}
 {N\binom nk t^k},\qquad
 Y=\frac{\sum_\zeta R(t\zeta)^{\otimes n}}{N\binom nk t^k}.
$$

The first equality is exact coefficient extraction. The matrices $W(z)^\Gamma$ are diagonal in one swap eigenbasis, with symmetric and antisymmetric eigenvalues $(1+z/3)/2$ and $(-1+z)/2$. The scalar triangle inequality in that tensor basis proves $-Y\le\sigma_{n,k}^\Gamma\le Y$.

Let $d_+,d_-$ be the respective moduli. Then

$$
 R(z)^\Gamma=\tfrac12(d_++d_-)I+(d_+-d_-)P\ge0,
$$

since $3d_+\ge(3-t)/2\ge(1+t)/2\ge d_-$ for $|z|=t\le1$. This proves $Y^\Gamma\ge0$. By Cauchy–Schwarz,

$$
 \operatorname{Tr}R=3d_++d_-\le2\sqrt{3d_+^2+d_-^2}=2\sqrt{1+t^2/3}.
$$

Consequently $T\le [2\sqrt{1+t^2/3}]^n/(\binom nk t^k)$.

Choose $t=\sqrt{3q/(1-q)}$ for $0<q\le1/4$. Draw $k$ from $\mathrm{Bin}(n,q)$ conditioned on $|k/n-q|\le n^{-1/3}$ and apply the channel for that $k$. This is a convex combination of completely PPT-preserving channels with the **same** input rank, taking $M$ at least $1+\max_k T$ over the retained counts. The full trace norm error is at most twice the discarded probability, tending to zero by Chebyshev's inequality. Stirling's formula gives $n^{-1}\log_2\binom nk=h_2(q)+o(1)$ uniformly over these counts for fixed $q$. Substitution gives

$$
 E(\iota)\le 1+\tfrac12\log_2(1+t^2/3)-q\log_2t-h_2(q)
 =1-\tfrac12\big(h_2(q)+q\log_2 3\big).
$$

Any strictly larger rate supplies the required $M=2^{\lceil rn\rceil}$ eventually. For finitely many initial blocks an arbitrary product-state channel suffices.

For $\rho$ use $W(z)=P+zQ$ instead. Its partial transpose is $S(I+zZ\otimes Z)/2$. The modulus is diagonal in the computational basis with eigenvalues $|1\pm z|/2$ each twice, so is unchanged by $\Gamma$. All partial transposes share a joint eigenbasis. Their modulus has trace at most $2\sqrt{1+t^2}$. Taking $t=\sqrt{q/(1-q)}$ gives $E(\rho)\le 1-h_2(q)/2$.

## 5. Comparing the bounds

For $0<q\le1/16$ put $b=4q/3$, $A=q(1+b)$ and $a=\sqrt{2A}$. We have $a<1$ and $A(1-A)>q$ since $(1+b)^2\le(13/12)^2<4/3$. The dephased converse with $c=1$ and the isotropic protocol give

$$
 \frac{2\ln2}{q}\big(E(\rho)-E(\iota)\big)
 \ge \ln(3/q)-\frac{1-q}{q}\ln(1-q)
 -(1+b)\big(\ln(2/q)+1-\ln(1+b)\big).
$$

Using $-\ln(1-q)\ge q$ and $(1+b)\ln(1+b)\ge b$ bounds the right side below by

$$
 \ln(3/2)-q-\tfrac43 q\ln(2/q)
 > \tfrac25-\tfrac1{16}-\tfrac1{12}\cdot\tfrac72
 =\tfrac{11}{240}.
$$

Here $q\ln(2/q)$ increases up to $1/16$ on this interval, $\ln(3/2)>2/5$ by the first term of the inverse hyperbolic tangent series, and $\ln32=5\ln2<7/2$ by the first four terms of the exponential series for $e^{7/10}$. This proves the interval claim.

At $q=3/100$ the choice $a=1/4$ in Section 3 simplifies the logarithm and gives the pointwise lower bound in Section 1. The strict comparison reduces to

$$
 100^{12}(100/97)^{388}>8^{25}\exp(25/2).
$$

The left side even exceeds $8^{25}(11/4)^{13}$ by integer arithmetic, and $e<11/4$ by its Taylor series. The code [verify.py](verify.py) also checks a lower bound on the gap by enclosing all logarithms. For $u=(x-1)/(x+1)$ and $x\ge1$ the tail after $m$ terms in $2\sum_{j\ge0}u^{2j+1}/(2j+1)$ is bounded by $2u^{2m+1}/((2m+1)(1-u^2))$.

Finally any Bell spectrum with dominant weight $1-q$ is obtainable from $\rho$ by mixing bilateral unitaries $U^*\otimes U$ that fix $P$ and conjugate $Z$ to a chosen Pauli, followed by a local relabeling if needed. These are completely PPT-preserving and hence the upper bound for $\rho$ applies. For the lower bound take $c=9$ and $A=q(1+q)$ in Section 3. The condition $q<A(1-A/9)$ holds for small $q$, and the loss in the lower bound is

$$
 \frac{A}{2\ln2}\big(\ln(18/A)+1\big)
 =\tfrac q2\log_2(1/q)+O(q).
$$

Together with $h_2(q)=q\log_2(1/q)+O(q)$ this proves the uniform expansion. All asymptotics here concern the cost after the block limit for each fixed spectrum.

## 6. A finite rational witness for the proposed broadcast test

This section gives a second way to certify the strict separation at $F=97/100$ using [Parentin and Ganardi, Lemma S5.1, equations (S282), (S285) and (S286)](https://arxiv.org/pdf/2612.27193). It is independent of the typical-count protocol. In the isotropic qubit convention, with $m=300$, put

$$
 B_{ij}=2^{-m}[z^i](1+z)^{m-j}(3-z)^j,\qquad 0\le i,j\le m.
$$

For $b(s)_j=\binom mj s^j(1-s)^{m-j}$, the binomial theorem gives $B b(s)=b(1/2-s)$ for $0\le s\le1/2$. Take

$$
 x=e_{291},\qquad
 y=\frac{2^{264}}{1000}\sum_{p\in\{3,4,5,6,8\}}L_p b((10-p)/20),
 \qquad (L_3,L_4,L_5,L_6,L_8)=(1,300,1300,300,1).
$$

Then $x$ is a probability distribution of mean $mF$, $y\ge0$, and $\sum_j y_j=1902\cdot 2^{264}/1000<2^{265}$. The inequalities $|(Bx)_i|\le(By)_i$ reduce to these 301 integer comparisons

$$
 1000\cdot20^{300}
 \left|\sum_{h=\max(0,i-291)}^{\min(9,i)}
 \binom9h\binom{291}{i-h}3^{291-i+h}(-1)^{i-h}\right|
 \le
 2^{564}\binom{300}i\sum_p L_p p^i(20-p)^{300-i}.
$$

They are all verified in [broadcast.py](broadcast.py). A separate matrix multiplication in the same file obtains both sides again, using the recurrence for the coefficients of $f_j=(1+z)^{m-j}(3-z)^j$ from $(3+2z-z^2)f_j'=(3m-4j-mz)f_j$. Thus the finite LP gives

$$
 E(\iota)\le E_\kappa^{(300)}(\iota)<265/300=53/60
 <1-\frac{\ln8+1/2}{32\ln2}\le E(\rho).
$$

The penultimate comparison follows already from $\ln2>15/22$, for example from the first two terms of the inverse hyperbolic tangent series at $1/3$. This LP certifies a slightly weaker upper bound than Section 4, with only five integer weights.
