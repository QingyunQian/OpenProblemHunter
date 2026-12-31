# PC-91554 · An explicit positive time penalty for opposite three-cell shifts under measurable drives

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can opposite three-cell translations of two orbitals beat four coherent exchanges?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091554/)

**Partial result**

I prove $T_3\ge 3\pi/2+10^{-11}$. The size is conservative and independent of all time regularity and control discretizations. Both endpoint windows are forced near two-dimensional exchange subspaces. The coupling between these spaces is too small for the intervening arc to run at the required speed.

Zhang and Cui already proved a strict inequality by compactness. This proof gives a certified explicit gap as requested. I do not determine whether the full value is $2\pi$.

## Result and strategy

In the normalization in the question I obtain
$$ T_3\ \ge\ \frac{3\pi}{2}+10^{-11} . $$
Only the eight momenta $z^8=1$ are needed at the endpoint. The strength bound is on the full circle, and the controls may be merely measurable. This gives the requested quantitative lower milestone. The constant is chosen for a short certificate.

I use the ring cut of Zhang and Cui [1]. Their equality argument enforces a complete exchange at a first zero. To get an explicit number without assuming any bound on switching speed, I stop **before** such a zero, estimate a direction ratio by integration by parts, and do this separately from both ends. In the middle the two approximate endpoint spaces are orthogonal and the direct matrix element between them has magnitude at most $1/2$. A nearly shortest spherical arc cannot have that small a direct coupling.

## 1. The budget away from equality

Use the eight-cell ring with two orbitals at each site. Its Hamiltonian $\mathcal H$ has operator norm at most one by Fourier sampling. Let $J$ have sign $+$ on sites 0 through 3 and $-$ on the other four, and let
$$ W=J\mathcal U^\dagger J\mathcal U , \qquad W(T)=R=I-2P . $$
The input orbitals crossing between halves span $P$ of rank 12. The two disjoint cut bonds give $\|\dot W\|_1=8\|D\|_1$ (trace norm), a factor two from the sign difference and two directions on each bond. Moreover
$$ \|D\|_1^2+\|C\|^2\le1.                                                   \tag{1} $$
Indeed for $D=b\cdot\sigma$ in Pauli coordinates, its squared trace norm is $2(|b|^2+|b\cdot b|)$ by the determinant formula. This equals the maximum squared length of $2\operatorname{Re}(zb)$. Average the squared Bloch-vector lengths for $\pm z$ at a maximizer. Other matrix norms below are operator norms unless specified.

Write $d(V)=\operatorname{Tr}g(I-\operatorname{Re}V)$ for unitary $V$, with $g(s)=\arccos(1-s)$ and $\operatorname{Re}V=(V+V^\dagger)/2$. As in [1, §2], this sum of absolute principal angles between endpoints (applied to their relative unitary) is at most the trace length of any intervening path. For completeness, approximate the periodic absolute angle by its Fejér means. Their slopes are bounded by one. For a trigonometric polynomial $p$, differentiating its trace on a unitary path gives $\operatorname{Tr}(p'(\arg V)(-iV^\dagger\dot V))$ by cyclicity. Integrate, use trace duality and take the uniform limit after translating the initial unitary to identity.

Thus $12\pi\le 8\int\|D\|_1\le8T$. Suppose for contradiction
$$
 0\le T-3\pi/2\le\epsilon^2,\qquad\epsilon^2=10^{-11}.
$$
As $T<5$, (1) gives $\int\|C\|^2\le2\epsilon^2$ and $\int\|C\|\le\sqrt{10}\epsilon$.

At **each** intermediate time set $V=W(t)$, $X=I-\operatorname{Re}V$, $Y=I-\operatorname{Re}(V^\dagger R)$. Their compressions to $P$ add to $2I_P$, so the two compressed traces of $g$ sum to $12\pi$. Since $g'(s)\ge1$ on $(0,2)$, eigenvalue interlacing for compression, padding with zeros, gives
$$
 8\epsilon^2\ \ge\ d(V)+d(V^\dagger R)-12\pi
 \ \ge\ \operatorname{Tr}((I-P)(X+Y)).
$$
Indeed apply interlacing to the nondecreasing function $g(s)-s$ vanishing at zero. On a noncrossing basis state the expectation of $X+Y$ equals four times the probability of being in the wrong half at time $t$. In particular for $\mathcal U(t)A_0$ with cell vectors $x_j(t)$ we have
$$
 \|x_{-1}\|,\|x_{-2}\|\le\sqrt2\epsilon .                                \tag{2}
$$

## 2. A quantitative one-sided exchange estimate

Let $h=1/48$ and $t_*=\pi/2-h$. Up to $t_*$ put $a=(x_0)_A$, $q=(x_0)_B/a$. The real unit sphere speed bound gives $\operatorname{Re}a\ge\cos t$, and all cell derivatives have norm at most one almost everywhere. In particular $a$ never vanishes in this interval. I claim
$$
 |q(t)|\le14\epsilon\sec^2t.                                               \tag{3}
$$
Use the complex bilinear determinant of two columns. From the equations at 0 and $-1$, and tracelessness of $D^\dagger$,
$$
 i a^2\dot q
 =\det(x_0,Dx_{-1}+Cx_0)
  -\det(i\dot x_{-1}-Cx_{-1}-Dx_{-2},x_1).
$$
Except for the term with $\dot x_{-1}$ the right side is bounded by $3\sqrt2\epsilon+\|C\|$. After division by $a^2$ these terms integrate in absolute value to at most $3\sqrt2\epsilon\tan t+\sqrt{10}\epsilon\sec^2t$. Integrate the derivative term by parts against $x_1/a^2$. Its contribution in modulus is at most
$$
 \sqrt2\epsilon\left(\sec^2 t+\int_0^t(\sec^2 s+2\sec^3 s)\,ds\right)
 \le4\sqrt2\epsilon\sec^2t ,
$$
since $x_{-1}(0)=0$ and $\int_0^t\sec^3s\,ds\le\sec t\tan t$. This proves (3). No pointwise smallness of $\dot x_{-1}$ has been used.

Set $w=x_{-1}/a$. Rearranging the equation at $-1$ gives
$$
 D^\dagger A=i\dot w+e,\qquad |w|\le\sqrt2\epsilon\sec t,\qquad
 |e|\le19\epsilon\sec^2t .
$$
Indeed the remaining terms are $i x_{-1}\dot a/a^2-(Cx_{-1}+Dx_{-2})/a-qD^\dagger B$. Let $\mathcal H_0$ retain only $D_{BA}$ and its reverse hopping. This has norm at most one, with invariant pairs $(A_j,B_{j+1})$. The difference in the hopping Hamiltonians is a fixed real-linear map $\mathcal L$ of the vector $D^\dagger A$ with norm at most $2\sqrt2$. In fact after deleting the retained entry, $D^\dagger$ is of the form
$\left(\begin{smallmatrix}l&0\\s&-l\end{smallmatrix}\right)$ with first column $(l,s)^t$, so use the Frobenius bound and sum both directions.

Apply Duhamel's formula between the full propagator and that of $\mathcal H_0$. For $\mathcal L(i\dot w)$ integrate by parts between the two propagators, each having derivative norm at most one. The norm of the difference at $t_*$ is bounded by
$$
 \sqrt{10}\epsilon+
 2\sqrt2\left(|w(t_*)|+\int_0^{t_*}(2|w|+|e|)\right)
 \le \epsilon\left[\sqrt{10}+2\sqrt2\cdot50(3\sqrt2+19)\right]
 <3300\epsilon ,
$$
using $\sec t_*,\tan t_*<50$. All integrations by parts are for absolutely continuous functions. In particular, in real spherical angle the state is within $\theta=11/1000$ of some unit vector $x$ in $\operatorname{span}(A_0,B_1)$, since $3300\epsilon<2\sin(\theta/2)$.

Run the evolution backwards from $A_3$ and reflect sites by $j\mapsto3-j$. The reflected reverse Hamiltonian still satisfies every bound, with $C$ replaced by its time-reversed negative and $D$ by the time-reversed $-D^\dagger$. The endpoint is again the same opposite shift after reflection. Thus the forward state at $T-t_*$ is within angle $\theta$ of a unit vector $y$ in $\operatorname{span}(A_3,B_2)$.

## 3. The incompatible middle arc

Write $\psi(t)$ for the state on the middle interval, resetting its start to zero. Its length in time is $L=T-2t_*<1.62$. Put $\eta=L+2\theta-\pi/2<0.064$. Here $x,y$ are orthogonal, and
$$
 |\langle y,\mathcal H(t)x\rangle|\le1/2 .
$$
Indeed the only possible term joins $B_1$ to $B_2$ and $2|D_{BB}|\le\|D\|_1$ by tracelessness and diagonal pinching. Put $p=|\langle x,\psi\rangle|$, $q_1=|\langle y,\psi\rangle|$, $\rho=\sqrt{1-p^2-q_1^2}$. The speed bound from each end gives
$$
 p\ge\cos\min(\pi/2,t+\theta),\qquad
 q_1\ge\cos\min(\pi/2,L-t+\theta).
$$
If the two capped angles are $\alpha,\beta$, then $\alpha+\beta\le\pi/2+\eta$. Since $\cos^2$ is 1-Lipschitz, $\rho^2\le\eta$ by comparing $\beta$ with $\pi/2-\alpha$. Also
$$
 p\le\sin\min(\pi/2,L-t+\theta),\qquad \int_0^L p\,dt\le1+\eta ,
$$
by the second bound and elementary integration. In the derivative of the modulus $q_1$ the diagonal $yy$ term only changes phase. Thus $\dot q_1\le p/2+\rho$ almost everywhere, also valid at zeros wherever differentiable. Integration gives
$$
 0.999<\cos\theta\le q_1(L)
 \le\theta+(1+\eta)/2+L\sqrt\eta
 <0.954 .
$$
This contradiction proves the bound. All the numerical comparisons have rational slack, as checked in [verify.py](verify.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091554/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14058)

[1] X. Zhang and Z. Cui, [Two orbitals moving in opposite directions](https://github.com/DelicateNorman/opposite-shift-time/blob/400c65d376f3f0e950392aa3d5455b48bd68194b/proof.pdf), pp. 4–8, the original two-cut bound, interlacing argument, and rigidity at equality. The quantitative deficit and the comparison from both ends above extend these arguments.
