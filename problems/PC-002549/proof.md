# Early AFL entropy from packets focused halfway through the experiment

Write $H_t$ for the entropy of the entire coherent record (natural logarithms). There are two different answers for the preparations in the question.

## Result

Let $F$ be a smooth area preserving diffeomorphism of the two-torus. Take the usual $N$ dimensional torus Weyl calculus and a unitary quantization with fixed-time Egorov error $O_b(N^{-1})$ in operator norm for the two coordinate characters $e_j(x)=\exp(2\pi i x_j)$, at each **fixed** integer time $b$ of either sign. Thus $U^{-b}W_jU^b=\operatorname{Op}(e_j\circ F^b)+O_b(N^{-1})$, $W_j=\operatorname{Op}(e_j)$. No estimates uniform in $b$ are assumed. Set
\[
 \chi=\lim_{b\to\infty} b^{-1}\log\max(1,\|DF^b\|_\infty,\|DF^{-b}\|_\infty).
\]
The limit exists by submultiplicativity. Let $P$ be a fixed finite partition satisfying the measurement condition below. For the normalized trace,
\[
 \sup_{1\le t\le c\log N}|H_t-H_{\rm Leb}(P^t)|/t=o(1)
 \qquad(c\chi<1).
\]
Here $P^t$ records $t$ consecutive iterates. Consequently along every such sequence $t\to\infty$ the answer is $h_{\rm Leb}(F,P)$. In particular it is zero for zero metric entropy, and is KS entropy for a generator. Subexponential uniform derivative growth allows every fixed $c$. A zero-entropy map with exceptional hyperbolic trajectories may still have $\chi>0$.

For a coherent family localized at one fixed center $x$ to order $N^{-1/2}$ as specified below, for Lebesgue almost every $x$, $H_t/t=o(1)$ uniformly for $1\le t\le c\log N$ with $2c\chi<1$, including in the positive entropy example below. This rules out the assertion for general initial states. These are sufficient windows. No optimal endpoint is asserted.

## Measurements

Define
\[
 D_x(\psi)^2=\sum_{j=1}^2\|(W_j-e_j(x))\psi\|^2
\]
on unit vectors. Require the wall set to have $r$-tube volume $O(r^\beta)$ for some $\beta>0$. Outside that tube, if $x\in P_i$, require the recording isometry $V\psi=\sum X^j\psi\otimes |j\rangle$ to satisfy, up to a common phase depending on $x$,
\[
 \|V\psi-\psi\otimes |i\rangle\|
 \le C r^{-s}(D_x(\psi)+N^{-\alpha})
\]
for some fixed $s,\alpha>0$ and $1/N\ll r\ll1$. For sharp position intervals or finite unions, the left side squared is twice the probability outside the prescribed cell. The chord distance there is at least a constant times $r$, even with grid rounding by $O(1/N)$. This proves the condition with $s=\beta=1$. The same reasoning works for momentum. An arbitrary nonlocal unitary following selection need not satisfy the condition.

## Fixed blocks of classical evolution

We justify the packet bound, including the exponent. For fixed smooth symbols the Weyl product rule has $O(N^{-1})$ operator norm error, uniformly in bounded smooth families. Indeed Fourier modes multiply with phase differing from 1 by at most $\pi |k||l|/N$ and the weighted Fourier series converge absolutely. For $\|a\|_\infty\le M$ one has $\|\operatorname{Op}(a)\|\le M+o(1)$ uniformly in such a family. Apply the same rule to $a$ and to $\sqrt{(M+\epsilon)^2-|a|^2}$ and add the two positive squares, then let $\epsilon$ decrease.

Fix $G=F^b$. Write
\[
 e_j(Gz)-e_j(Gx)=\sum_l a_{jl}(z,x)(e_l(z)-e_l(x)).
\]
Change one coordinate at a time and divide each difference by its corresponding chord. The quotient extends smoothly across equality by cancellation in a local real lift. The shorter arc divided by chord bounds the sup norm of each quotient by $(\pi/2)\|DG\|_\infty$. All derivative constants may depend on $b$. Quantizing with the chord on the right, using the norm estimate and Egorov, gives for sufficiently large $N$
\[
 D_{Gx}(U^b\psi)\le 8\max(1,\|DG\|_\infty)D_x(\psi)+C_b/N .
\]
Given $\epsilon>0$, choose the block length large enough that **both** multipliers are bounded by $e^{|b|(\chi+\epsilon)}$. Iterate, summing the geometric errors and absorbing the finitely many remainder maps. Thus for $D_x(\psi)\le C/\sqrt N$,
\[
 D_{F^j x}(U^j\psi)\le C_\epsilon e^{|j|(\chi+\epsilon)} N^{-1/2}.
\]
Large fixed-block symbol constants only change the threshold in $N$.

## From a packet to the entire register

An exact ensemble for $I/N$ is obtained by translating a single width-$\sqrt N$ lattice packet by the $N^2$ Weyl translations, with equal probabilities. For instance use a normalized smooth compactly supported bump sampled at lattice index divided by $\sqrt N$, centered away from the seam, modulated at a grid frequency. Adjacent differences have norm $O(N^{-1/2})$ by the mean value bound, and the position spread gives the other chord bound. Translation shifts both centers. The twirl kills off-diagonals by the clock sum and equalizes diagonals by the shift sum. Index the ensemble by continuous uniform $x$, rounding to the nearest center. The additional chord error is $O(N^{-1})$.

For a trace experiment beginning at iterate zero, evolve each member **backwards** by $m=\lfloor t/2\rfloor$ before using it. This leaves the ensemble density unchanged for every $t$. Ideal records now follow $F^{j-m}x$, $0\le j<t$, with the usual word distribution by invariance. If evolution precedes the first measurement use one more inverse step. The preceding bound gives $D\le C N^{-\delta}$ at every ideal observation for some $\delta>0$ since $c(\chi+\epsilon)<1$. A packet initially at $x$ instead follows the forward orbit, giving the same assertion with $2c(\chi+\epsilon)<1$.

Put $r=N^{-\eta}$ with $0<\eta<1$ and $s\eta<\min(\alpha,\delta)$. The exceptional centers have measure $O(tr^\beta)$. Else telescope the isometries, comparing at each step with the identity on the system and appending just the ideal letter with its phase. Earlier factors in each term are ideal so only the freely propagated packet enters. Later factors are isometries so no multiplicative loss occurs. The final norm error is at most $Ct r^{-s}(N^{-\delta}+N^{-\alpha})$. This bounds the half trace distance of the reduced register by contraction. Averaging and charging distance one on exceptional centers yields uniform $o(1)$ distance $d$ to the diagonal classical word law. Entropy continuity gives error at most $dt\log K+h_2(d)$.

For a fixed initial center take the union over the first $O(l)$ forward iterates and radius $2^{-\eta l}$ on $2^l\le N<2^{l+1}$. The exceptional measures are summable. Borel–Cantelli gives eventual avoidance for almost every center, so the reference register is one pure word. This also handles all windows at once. The trace entropy rate limit follows from classical subadditivity.

## A genuinely nonlinear family and symmetries

Take $p'=p+q+v(q)$ and $q'=q+p'$ modulo one, where $v$ is a nonconstant smooth periodic function of mean zero with $\|v'\|_\infty=\nu<1$. These are small smooth perturbations of the cat for sufficiently small amplitude. The recurrence below also gives strictly invariant expanding and contracting cones in successive position coordinates. An explicit quantization uses first the vertical shear and then the horizontal shear. On the periodic grid for even $N$, the former multiplies by $\exp(2\pi i N(q^2/2+V(q)))$ with $V'=v$. The latter multiplies by $\exp(-2\pi i N p^2/2)$ in Fourier representation. For odd $N$ add a half grid linear correction inside each quadratic phase (replace $N x^2/2$ by $N x^2/2+x/2$). This makes the chirp periodic and changes fixed-mode conjugations by $O(1/N)$. With positive momentum character acting by a forward argument shift, conjugation of a shift of $k$ sites takes the phase difference at distance $k/N$. Taylor's theorem gives the classical shear multiplier with error $O(k^2/N+|k|/N)$. The position character shifts the Fourier argument backwards, giving the stated horizontal sign. Weyl ordering costs the same order for a single mode by the midpoint formula. Summation against smooth Fourier coefficients and finite composition give the assumed fixed-time estimate, including inverses.

Use single position intervals of maximum length $w$ with $(5+\nu)w<1$. Two orbits in the same word have lifted within-cell differences $u_j$ with $|u_j|\le w$. Since $p_j=q_j-q_{j-1}$, the recurrence gives
\[
 u_{j+1}=(3+a_j)u_j-u_{j-1},\qquad |a_j|\le\nu.
\]
The possible integer discrepancy has modulus at most $(5+\nu)w<1$. For bi-infinite itineraries taking the supremum yields $(3-\nu)\sup|u|\le2\sup|u|$, proving generation. For a finite word at fixed $q_0$, $u_0=0$ and induction gives $|u_{t-1}|\ge (2-\nu)^{t-2}|u_1|$. The allowed $q_1$ have diameter at most $w(2-\nu)^{2-t}$. Since $(q_0,q_1)$ has uniform law, each word has mass at most $w^2(2-\nu)^{2-t}$ and the entropy rate is positive. This lower bound needs no Lyapunov formula.

For odd $v$ the classical map commutes with inversion. On even grids the stated quantum map commutes with parity. Symmetrically arranged intervals permuted by parity and generically shifted intervals both give the same early KS rate. If individual projectors must commute, merge parity pairs of intervals (with consistent boundary conventions, e.g. walls off grid or isolated fixed grid points). This coarse partition still satisfies the tube estimate. Its classical rate controls the result and merging at most two letters costs at most $\log 2$ per step. Choosing a kicked shear $p'=p+Lq+v(q)$ with integer $L\ge2$, replacing 3 by $2+L$ and shrinking $w$ accordingly, gives the strictly positive bound $\log(1+L-\nu)-\log 2$ even after merging for $\nu<1$. For an integrable comparison the linear shear $p'=p,\ q'=q+p$ has zero entropy and polynomial derivative growth, with the very same measurements. Symmetry can affect late saturation independently of this theorem. No conclusion here requires extrapolation to saturation.
