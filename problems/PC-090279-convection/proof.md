# Exchange at short wavelengths and uniform bounds in the thin unstable layer

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

Consider the exact rigid-wall problem of [PC-90279, proposal #2711](https://github.com/OpenRSI-Foundation/physics-commons/issues/2711). Measure depth downwards in units of the unstable layer, putting
$$
 x=(1-z)/d,\quad L=1/d>2,\quad Q=(kd)^2,\quad H=d^5R,\quad
 \alpha=d^2\omega,\quad\beta=d^2\omega/p .
$$
For the neutral equations eliminate the temperature, using $A=Q-\partial_x^2$ and subscript $D$ for the Dirichlet realization:
$$
 A(A+i\beta)w=H Q(A_D+i\alpha)^{-1}((1-x)w),
 \qquad w=w'=0\quad (0,L).                                  \tag{1}
$$
The boundary data in parentheses are imposed at both endpoints. The temperature inverse uses Dirichlet boundary conditions. The left side acts with clamped conditions. We may take $\alpha,\beta\ge0$ by conjugation. Write $H_s(Q,L)$ for the first stationary value at this fixed wave number, or infinity if absent.

**Results.**

1. Every neutral mode, including stationary ones, satisfies
$$
 H Q\ge (Q+c)^3+\alpha^2(Q+c),\qquad c=1/64.                   \tag{2}
$$
2. Let $\lambda_1<\lambda_2$ be the two lowest eigenvalues of $-3\partial_t^2+t$ on the Dirichlet half-line. Uniformly for $L>2$,
$$
 H_s(Q,L)=Q^2\left(1+\lambda_1 Q^{-1/3}+o(Q^{-1/3})\right)
 \qquad (Q\longrightarrow\infty).                            \tag{3}
$$
For any fixed $\lambda_1<S<\lambda_2$ and all sufficiently large $Q$, uniformly in $L>2$ and $p>0$, **every neutral mode** with
$$
 H\le Q^2/(1-SQ^{-1/3})
$$
is stationary. This excludes even a tie with the first stationary threshold at that wave number.
3. Consequently $0<C_1\le d^5R_s(d)\le C_2<\infty$ with absolute constants. For any neutral mode with $R\le R_s(d)$, $kd$ lies in a fixed compact subinterval of $(0,\infty)$ and both $d^2|\omega|$ and $d^2|\omega|/p$ are uniformly bounded. Section 5 gives a necessary half-line limit for sequences $d\downarrow0$.

This proof alone leaves the remaining wave numbers open. In particular, (3) concerns the **fixed-wave-number** stationary curve. It gives no Airy formula for the global minimum. [Zhang and Cui #2793](https://github.com/OpenRSI-Foundation/physics-commons/issues/2793) separately report a solution of the global question through the finite cap $H=1200$. The threshold in (3) eventually exceeds that cap.

## 1. Localization by the adjoint temperature response

Use unweighted $L^2$ norms and inner products linear in the first entry. Let $v=(A_D-i\alpha)^{-1}w$ and $E=|v'|^2+Q|v|^2$, $X=\int E$. Testing (1) with $w$ transfers the thermal inverse to the test function. Since $w=(A-i\alpha)v$, integration by parts gives
$$
 \begin{aligned}
 \|Aw\|^2 &=HQ\int(1-x)E,\\
 \beta\langle Aw,w\rangle &=
 HQ\left(-\operatorname{Im}\int v'\bar v-\alpha\int(1-x)|v|^2\right).
 \end{aligned}                                               \tag{4}
$$
Indeed the extra term from the linear multiplier is $-\int v'\bar v$, purely imaginary by the endpoint traces. Clamping justifies the first left side. In particular $\int x E<X$.

Set $D=\|v''\|^2+Q\|v'\|^2$. We claim $D/X\ge c$. For $L\le4$ use the Dirichlet sine expansion of $v$, which gives $D/X\ge\pi^2/L^2$. For $L\ge4$, the probability density $E/X$ is bounded by $1/L+2\sqrt{D/X}$, by integrating the absolute derivative of $E$ from a point at or below its average and using Cauchy–Schwarz. A density bounded by $M$ on the positive axis has mean at least $1/(2M)$, by integrating the lower bound $(1-Mx)_+$ on the survival function. Hence $1/L+2\sqrt{D/X}>1/2$, proving the claim.

In the sine basis of $A_D$ put probability weights $\nu_j=a_j|v_j|^2/X$ at its eigenvalues $a_j$. Their mean is $Q+D/X$. Since both $v$ and $w$ vanish at the ends, the sine expansion yields
$$
 \frac{\|Aw\|^2}{X}=\sum_j \nu_j(a_j^3+\alpha^2 a_j),\qquad
 \frac{\langle Aw,w\rangle}{X}=\sum_j \nu_j(a_j^2+\alpha^2).
$$
Applying Jensen to the first identity and (4) proves (2). From the second and the imaginary part of (4),
$$
 \beta(Q+c)^2\le HQ\left(\frac1{2\sqrt Q}+\frac{\alpha}{Q}\right).
 \tag{5}
$$
Here $\|v'\|\|v\|\le X/(2\sqrt Q)$ and each of $\int x|v|^2,\int |v|^2$ is at most $X/Q$.

## 2. The high-wave-number forms

Put $\epsilon=Q^{-1/3}$, $t=x/\epsilon$, $T=L/\epsilon$, $B=1-\epsilon\partial_t^2$, $r=H/Q^2$, $\tau=\alpha/Q$ and $\rho=\beta/Q$. Primes in §§2–4 refer to $t$. Write $P_\tau=(B_D-i\tau)^{-1}$. In these variables (1) becomes
$$
 B(B+i\rho)w=r (B_D+i\tau)^{-1}((1-\epsilon t)w)
 \quad (0<t<T).
 \tag{6}
$$
On $H^2_0(0,T)$, the space of clamped functions, define
$$
 \begin{aligned}
 b(w,k)&=\langle Bw,Bk\rangle,\\
 a(w,k)&=\epsilon^{-1}(b(w,k)-\langle w,P_0 k\rangle)
                  +\langle t w,P_0 k\rangle,\\
 a_s(w,k)&=a(w,k)-s b(w,k),\qquad s=(1-r^{-1})/\epsilon .
 \end{aligned}
$$
Thus the stationary weak equation is $a_s(w,k)=0$ for every test $k$. On each finite interval weak solutions solve (6) classically by ordinary one-dimensional regularity, first solving for the fourth derivative in $L^2$ and then iterating with the thermal equation.

Use $b[w]=b(w,w)$, $a_R[w]=\operatorname{Re}a(w,w)$ and the norm $\|w\|_*^2=b[w]+a_R[w]$. Writing $u=P_0 w$ gives
$$
 \begin{aligned}
 b[w]&=\|w\|^2+2\epsilon\|w'\|^2+\epsilon^2\|w''\|^2,\\
 a_R[w]&=2\|w'\|^2+\epsilon\|w''\|^2+\|u'\|^2+\epsilon\|u''\|^2
           +\int t(|u|^2+\epsilon|u'|^2).
 \end{aligned}                                               \tag{7}
$$
Indeed $\|w\|^2-\langle w,u\rangle=\epsilon\|u'\|^2+\epsilon^2\|u''\|^2$. In the last term of $a$, integration by parts, with $v=P_0 k$, gives
$$
 \langle t w,v\rangle=\int t(u\bar v+\epsilon u'\bar v')+\epsilon\int u'\bar v .
$$
Consequently the forms are uniformly bounded in this norm for bounded $s$ and $0<\epsilon\le1$, and
$$
 |a_s(w,k)-\overline{a_s(k,w)}|\le 2\epsilon\|w\|_*\|k\|_*
 \qquad(s\text{ real}).                                       \tag{8}
$$
The norm is equivalent to the usual clamped norm for fixed $\epsilon,T$. No uniform equivalence to that norm is needed.

## 3. Limit and real stationary root

Let $\mathcal E(f)=3\|f'\|^2+\int_0^\infty t|f|^2$ on the half-line, with Dirichlet trace at zero and finite energy. Its unit ball with an $L^2$ bound is compact in $L^2$ by local compactness and the moment bound. Thus the minima of the Rayleigh quotient and of the quotient orthogonal to a normalized real minimizer $\psi$ exist. Write them as $\lambda_1,\lambda_2$. The first eigenvalue is simple by ODE uniqueness at zero for solutions with a given initial derivative, so $\lambda_2>\lambda_1>0$. Smooth tests compactly supported in the open half-line are form dense by cutoff and Dirichlet approximation.

Take any sequence $\epsilon\to0$, $L>2$, $b[w]=1$, $a_R[w]$ bounded. Extend $w$ and $u=P_0w$ by zero to the half-line. From (7), both are bounded in $H^1$, $\|w-u\|=\epsilon\|u''\|=O(\sqrt\epsilon)$, and $\|w\|\to1$. The moment bound on $u$ gives strong $L^2$ convergence along a subsequence to the same unit vector $f$ for both. By lower semicontinuity,
$$
 \liminf a_R[w]\ge \mathcal E(f).
$$
In particular, for every small fixed $\eta>0$ and all sufficiently small $\epsilon$, uniformly over $L>2$,
$$
 a_R[w]\ge(\lambda_1-\eta)b[w],\qquad
 a_R[h]\ge(\lambda_2-\eta)b[h]\quad \text{if } \langle h,\psi\rangle=0 .
 \tag{9}
$$
Inner products against $\psi$ always use zero extensions. For each fixed smooth compactly supported test $\phi$, $a_R[\phi]\to\mathcal E(\phi)$ and $b[\phi]\to\|\phi\|^2$. Indeed $P_0\phi-\phi=\epsilon P_0\phi''$ tends to zero in $H^1$ by Dirichlet resolvent contraction, $\|(P_0\phi)''\|\le\|\phi''\|$, and one may use $\langle t\phi,P_0\phi\rangle$ directly for the last term.

Fix $0<s_-<\lambda_1<s_+<\lambda_2$. Take a real test $\phi$ with $\mathcal E(\phi)<s_+\|\phi\|^2$, so $\langle\phi,\psi\rangle\ne0$. On the closed real subspace $Y=\{h:\langle h,\psi\rangle=0\}$, $a_s$ is uniformly coercive in $\|\cdot\|_*$ for $s_-\le s\le s_+$ by (9). There is a unique $h=h(s)\in Y$ satisfying
$$
 a_s(\phi+h,k)=0\quad(k\in Y).
$$
This follows from the coercive form theorem. Boundedness and coercivity give $\|h\|_*=O(1)$ and continuity in $s$ by subtracting the equations at two values. Set $w=\phi+h$ and $F(s)=a_s(w,w)=a_s(w,\phi)$. At $s_-$ this is positive by (9). At $s_+$ use $a_s(\phi,h)=-a_s(h,h)$ and (8), giving
$$
 F(s_+)=a_{s_+}(\phi,\phi)-a_{s_+}(h,h)+O(\epsilon)<0
$$
for small enough $\epsilon$. A zero gives a nonzero stationary mode, since $Y$ and $\phi$ span the test space. By (9) all stationary roots satisfy $s\ge\lambda_1-\eta$, and the preceding construction works for arbitrarily close fixed brackets about $\lambda_1$. At fixed $Q,L$ the bounded stationary roots form a closed set by the finite-interval boundary determinant, with zero heating excluded by (2). Since $H=Q^2/(1-\epsilon s)$ increases in $s$ on the positive heating range, this proves (3).

## 4. Uniform exclusion of small nonzero frequencies

Fix $\lambda_1<S<\lambda_2$. Take any neutral solution (6) with $s\le S$, normalized by $b[w]=1$. Put $v=P_\tau w$, so $w=(B-i\tau)v$. Testing with $w$ gives
$$
 \begin{aligned}
 1/r&=\int(1-\epsilon t)(|v|^2+\epsilon|v'|^2),\\
 (\rho/r)\langle Bw,w\rangle+\tau\int(1-\epsilon t)|v|^2
       &=-\epsilon^2\operatorname{Im}\int v'\bar v .
 \end{aligned}                                               \tag{10}
$$
In particular, $\|w\|^2=\|Bv\|^2+\tau^2\|v\|^2$ gives the exact nonnegative decomposition
$$
 s=2\|w'\|^2+\epsilon\|w''\|^2+\|v'\|^2+\epsilon\|v''\|^2
 +\int t(|v|^2+\epsilon|v'|^2)+(\tau^2/\epsilon)\|v\|^2 .        \tag{11}
$$
Thus $0\le s\le S$, $\|w\|^2=1+O(\epsilon)$ and $\|v\|^2=1+O(\epsilon)$ by (10) and $\|v\|\le\|w\|$. The coefficients of both $\rho$ and $\tau$ on the second line of (10) are $1+O(\epsilon)$. In particular $\delta=\tau+\rho=O(\epsilon^2)$. It remains to exclude a smaller nonzero frequency.

Two uniform resolvent bounds will be useful. If $y=P_\tau f$, then
$$
 \|y\|\le\|f\|,\qquad
 \int t(|y|^2+\epsilon|y'|^2)\le\int t|f|^2 .
$$
The first follows by testing with $y$, the second by taking the real part against $ty$ and using Cauchy–Schwarz. The extra term $\epsilon\int y'\bar y$ is purely imaginary. Also $\|y'\|\le\|f'\|$ for Dirichlet $f$ by the sine expansion. Since $u=P_0w=v-i\tau P_0v$, these estimates and (11) give $\|w\|_*=O(1)$ using (7). For the second derivative the Dirichlet sine expansion gives $\|u''\|\le(1+\tau)\|v''\|$.

Writing the weak equation in terms of $a_s$, one has for all $k$
$$
 |a_s(w,k)|\le C\,(\delta/\epsilon)\|k\|_* .                  \tag{12}
$$
Indeed the inertial term has magnitude $\rho|\langle Bw,k\rangle|/(r\epsilon)$. In the thermal pairing replace $P_\tau k-P_0 k$ by $i\tau P_\tau P_0k$. The term without $t$ costs at most $(\tau/\epsilon)\|w\|\|k\|$. To bound the term with $t$, put $y=P_\tau P_0k$. Integration by parts gives
$$
 \langle t w,y\rangle
 =(1-i\tau)\int t v\bar y +\epsilon\int t v'\bar y'
      +\epsilon\int v'\bar y .
$$
This is $O(\|k\|_*)$ by (11) and the weighted bound applied to $P_0 k$. All constants are independent of interval length.

Choose the phase of $w$ so its imaginary part $w_I$ belongs to $Y$. Since $a_s$ is real on real inputs, (12) tested against $w_I$ and coercivity from (9) imply
$$
 \|w_I\|_*\le C\delta/\epsilon .
$$
Using $v=P_0w+i\tau P_0v$ and the derivative bound now shows $\|\operatorname{Im}v\|_{H^1}\le C\delta/\epsilon$. Hence $|\operatorname{Im}\int v'\bar v|\le C\delta/\epsilon$. Substitution back in (10) yields $\delta/2\le C\epsilon\delta$. For sufficiently small $\epsilon$ this forces $\delta=0$, uniformly even as the Prandtl ratio approaches zero or infinity. Together with (3) this proves the fixed-wave-number assertion.

## 5. Global scale and thin-layer limits

By (2), $H\ge(Q+c)^3/Q\ge 27c^2/4$ for every neutral mode. Fixing one sufficiently large $Q_0$ in (3) gives a stationary mode at $H\le 2Q_0^2$ uniformly for $L>2$. Thus
$$
 27c^2/4\le d^5 R_s(d)\le C_2=2Q_0^2.
$$
For $H\le C_2$ we have $c^3/C_2\le Q\le\sqrt{C_2}$, $\alpha^2\le C_2$, and (5) bounds $\beta$. At fixed $L$, compactness of the stationary parameters and continuity of the ODE boundary determinant show the global stationary infimum is attained.

For a sequence of neutral modes with $d\downarrow0$, $R\le R_s(d)$, pass to a subsequence along which $(Q,H,\alpha,\beta)$ converges. Return to $x$ and normalize $X=1$ in (4). The moment bound gives
$$
 \int_M^L(|v'|^2+Q|v|^2)\,dx\le1/M,\qquad
 \|Aw\|^2\le H Q .
$$
The latter controls $w$ uniformly in $H^2$ by the Dirichlet norm identity and the bounds on $Q$. From $Av=w+i\alpha v$ we then get a uniform $H^4$ bound for $v$ by the differential equation. Take local weak limits with local strong convergence in $H^1$ for $v$. The moment estimate prevents loss of its normalization at infinity. In particular $w$ cannot vanish identically at the limit since a Dirichlet $H^1$ solution of $(A-i\alpha)v=0$ on the half-line is zero.

Let $\Theta=(A_D+i\alpha)^{-1}((1-x)w)$ on each finite interval. The mechanical equation bounds $\Theta$ in local distributions via the bound on $w$. More explicitly, on any fixed $(0,M)$ take the particular solution of the thermal equation with both Cauchy data zero at zero. It is bounded in $H^2(0,M)$ by the bounded forcing and parameters there. The homogeneous remainder is a scalar multiple of the solution with value zero and derivative one at zero. This solution converges smoothly on compact intervals to a nonzero function. Testing on a fixed interior test of nonzero limiting pairing bounds the scalar by (1), integrated against that test. Thus one can pass to a limit locally up to the wall. The result is a nonzero solution on $x>0$ of
$$
 A(A+i\beta)w=H Q\Theta,\qquad (A+i\alpha)\Theta=(1-x)w,
 \qquad w(0)=w'(0)=\Theta(0)=0 ,
$$
with $w\in H^2$, $v\in H^4$, $v(0)=0$, $(A-i\alpha)v=w$, $\int E=1$ and $\int x E\le1$. The thermal field is asserted only locally. No assertion is made that nonzero finite-interval frequencies stay nonzero in the limit, or that half-line solutions can be continued back to finite intervals. This is a necessary compactness reduction.

The original question requires comparing oscillatory modes with the global stationary minimum. The argument leaves a bounded range of scaled wave numbers and permits frequencies tending to zero there. It does not settle the yes/no question.
