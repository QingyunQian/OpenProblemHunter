# PC-91554 · A momentum-pair speed limit raises the three-cell shift penalty to 1/40000

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can opposite three-cell translations of two orbitals beat four coherent exchanges?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091554/)

**Partial result**

I prove $T_3\ge 3\pi/2+1/40000$ for arbitrary measurable drives. This increases the previous certified penalty by a factor of 250. The target is imposed exactly on the full Bloch circle.

The exact value and the possibility of beating four exchanges remain open. The proof uses the continuum of momenta in the speed limit, even though an intermediate leakage estimate uses only eight of them.

## Result

Use $z=e^{ik}$ for translation to the right and set $\hbar=1$. The Hamiltonian is $H=C+zD+z^{-1}D^\dagger$ with $C=C^\dagger$, both matrices traceless and the operator norm at most one on the whole circle at almost every time. Starting at the identity, reaching $\operatorname{diag}(z^3,z^{-3})$ for every momentum requires
$$
T\ge \frac{3\pi}{2}+\frac{1}{40000}.
$$
This is a lower bound. The earlier quantitative penalties in [2,3] were $10^{-11}$ and $10^{-7}$. I use their cut and determinant methods, then exploit the parity of the cell together with the orbital sign. The two end windows each disturb that parity only a little. In the remaining window, every momentum pair must contribute to reversing it, while the diagonal hopping driving the reversal is sinusoidal in momentum.

All norms are operator or Euclidean norms except $\|\cdot\|_1$, the trace norm. Write $\langle\cdot\rangle$ for uniform integration in $k$ with total mass one.

## 1. The cut estimate

Set $\epsilon=1/200$ and suppose $T\le3\pi/2+\epsilon^2$. With $D=b\cdot\sigma$ in Pauli coordinates,
$$
 \|D\|_1^2=2(|b|^2+|b\cdot b|)=\max_{|z|=1}|2\operatorname{Re}(zb)|^2.
$$
Here $b\cdot b$ is bilinear. The first equality follows from the determinant and the Hilbert–Schmidt norm. Average the squared Bloch lengths of $H$ at opposite maximizers to get
$$
 \|C\|^2+\|D\|_1^2\le1. \tag{1}
$$

Take the eight momenta $z^8=1$, equivalently the eight-cell ring, with Hamiltonian and unitary $\mathcal H,\mathcal U$. Use $J=+1$ on cells 0 through 3 and $-1$ elsewhere. Let $W=J\mathcal U^\dagger J\mathcal U$. The two cut bonds give $\|\dot W\|_1=\|[\mathcal H,J]\|_1=8\|D\|_1$, and $R=W(T)=I-2P$ where $P$ projects onto the twelve input orbitals crossing the cut at the endpoint.

For a unitary $V$, put $X_V=I-\operatorname{Re}V$ and $g(u)=\arccos(1-u)$, using the Hermitian real part. The trace length from $I$ to $V$ dominates $d(V)=\operatorname{Tr}g(X_V)$, the sum of the absolute principal angles. Indeed approximate the periodic absolute angle by its Fejér means $p$. They have slope bounded by one. Along an absolutely continuous unitary path $F$, cyclicity for each Fourier term gives
$$
 \frac{d}{dt}\operatorname{Tr}p(\arg F)
 =\operatorname{Tr}(p'(\arg F)(-iF^\dagger\dot F)).
$$
Integrate using trace duality and take the uniform limit. Applying this to $W$ gives $12\pi\le8\int_0^T\|D\|_1$. Thus
$$
 T\ge 3\pi/2,\qquad \int_0^T\|C\|^2\le2\epsilon^2,\qquad
 \int_0^T\|C\|\le\sqrt{10}\epsilon . \tag{2}
$$

At every time put $V=W(t)$, $X=X_V$, $Y=X_{V^\dagger R}$. The compressions to $P$ add to $2I_P$, so their traces after applying $g$ sum to $12\pi$. Applying eigenvalue interlacing to $g(u)-u$, nondecreasing with value zero at zero, gives
$$
 8\epsilon^2\ge d(V)+d(V^\dagger R)-12\pi
 \ge\operatorname{Tr}((I-P)(X+Y)).
$$
For each noncrossing input $A_0,A_4,B_3,B_7$ the corresponding diagonal entry of $X+Y$ equals four times its probability of being in the wrong half. The four probabilities agree by translation by four and the antiunitary $v_j\mapsto i\sigma_y\overline{v_{3-j}}$. The latter preserves the halves and commutes with the propagator since in momentum space it acts as $i\sigma_y$ times conjugation and a scalar phase, and $U(k)\in SU(2)$. Consequently the cell amplitudes of $\mathcal U(t)A_0$ satisfy
$$
 \sum_{j=-4}^{-1}|x_j(t)|^2\le\eta^2,\qquad \eta=\epsilon/\sqrt2 . \tag{3}
$$

## 2. A speed limit on momentum pairs

On the full circle write $\psi(k,t)=U(t,e^{ik})A$, with $A=(1,0)^T$. The unit vector $\Psi=(\psi(k),\psi(k+\pi))/\sqrt2$ is acted on by the involution
$$
 \mathcal P(u,v)=(\sigma_z v,\sigma_z u).
$$
In cell coordinates this is $(-1)^j\sigma_z$. Denote by $\alpha(k,t)$ the angle to its positive subspace, i.e. the arcsine of the norm of the negative projection. Initially $\alpha=0$, finally $\alpha=\pi/2$.

For a unit vector evolving under a Hermitian matrix $F$, the change of this angle in absolute value is at most the time integral of $\|(F-\mathcal P F\mathcal P)/2\|$. In fact the even part generates a block-diagonal propagator. In that interaction picture the norm of the velocity is bounded by the odd part's norm. The angle is spherical distance to the unit sphere in the positive subspace and so is 1-Lipschitz in spherical distance, including at the extremes.

For the pair Hamiltonian the odd part consists of the off-diagonal part of $C$ and the diagonal hopping $2\operatorname{Re}(z D_{AA})\sigma_z$ (with opposite signs on the two momenta for the hopping). The latter has mean norm $4|D_{AA}|/\pi\le 2/\pi$ by $2|D_{AA}|\le\|D\|_1$. Hence over every interval $I$,
$$
 |\Delta_I\langle\alpha\rangle|\le \frac{2|I|}{\pi}+\int_I\|C\| . \tag{4}
$$
The gain comes from using this estimate only in the middle.

## 3. Diagonal hopping on an end window

Set $t_*=\pi/2-1/5$. On $[0,t_*]$ remove $C$ by the common onsite frame $Q$, $i\dot Q=CQ$, $Q(0)=I$. In this section write $D$ for $Q^\dagger D Q$ and $x$ for $Q^\dagger x$. The leakage bound is unchanged. The new Hamiltonian has norm at most one by (1). The new $x$ satisfies
$$
 i\dot x_j=D x_{j-1}+D^\dagger x_{j+1}.
$$
Write $a=(x_0)_A$ and $q=(x_0)_B/a$. Real spherical speed at most one gives $\operatorname{Re}a\ge\cos t$. Thus $|x_1|\le\sin t$, and $|\dot a|\le\sin t$ since the Hamiltonian has zero diagonal and norm at most one.

By tracelessness, $\det(u,D^\dagger v)=-\det(D^\dagger u,v)$. Therefore
$$
 i a^2\dot q=\det(x_0,D x_{-1})-
 \det(i\dot x_{-1}-D x_{-2},x_1).
$$
After division by $a^2$, the terms without derivatives integrate in modulus to at most $\eta\tan t$, by (3) and Cauchy–Schwarz on $|x_0|,|x_1|$. For the remaining term integrate by parts, using $|\dot x_1|\le1$. The boundary term is at most $\eta\sin t\sec^2 t$. The two integral terms are bounded by $\eta\tan t$ and
$$
 2\eta\int_0^t \sin^2 u\sec^3u\,du
 =\eta(\sec t\tan t-\ell(t)),\qquad
 \ell(t)=\int_0^t\sec u\,du=\log(\sec t+\tan t).
$$
In particular
$$
 |q(t)|\le\eta(2\tan t+2\sec t\tan t). \tag{5}
$$
The first component of the equation at $-1$ now gives
$$
 \overline{D_{AA}}=i\dot w+e,\quad w=(x_{-1})_A/a,\quad
 |w|\le\eta\sec t,\qquad
 |e|\le\eta(\sec^2 t+\sec t)+|q|.
 \tag{6}
$$
The error comes from the derivative of $1/a$, the term $D x_{-2}/a$ and $D^\dagger(0,q)^T$. The identity concerns the control itself. Although obtained from an eight-cell solution, it can be used at every momentum.

## 4. Removing the total derivative

Still in the onsite frame, define $f(k,t)=2\operatorname{Re}(z^{-1}iw(t))$ and $r(k,t)=2\operatorname{Re}(z^{-1}e(t))$. The diagonal hopping is $(\dot f+r)\sigma_z$. Change each momentum vector to $e^{if\sigma_z}\psi$ in this frame. The diagonal contribution to the new Hamiltonian is just $r\sigma_z$. The remaining hopping was originally off-diagonal, hence parity preserving on the pair. Let $F$ be this off-diagonal pair Hamiltonian and $G$ the pair of diagonal unitaries in this change of frame. Since $\|F\|\le1$ and $\|G-I\|\le |f|$, we have $\|GFG^\dagger-F\|\le 2|f|$. Taking the parity-odd part is norm contractive, so its contribution to angular speed is at most $2|f|$. Here $f(k+\pi)=-f(k)$.

Apply the angle estimate in §2, then undo the two frames at the endpoint. Undoing the diagonal frame costs at most $|f(k,t_*)|$ in spherical distance and undoing $Q$ at most $\int_0^{t_*}\|C\|$. Averaging over $k$ gives
$$
 \langle\alpha(t_*)\rangle\le
 \int_0^{t_*}\|C\|+\frac4\pi
 \left[|w(t_*)|+\int_0^{t_*}(|e|+2|w|)\right]
 \le \int_0^{t_*}\|C\|+\frac{4\eta}{\pi}B,
$$
where by (5)–(6),
$$
 B=4\sec t_*+\tan t_*-3+3\ell(t_*)+2\log\sec t_* .
$$
Here direct integration gives $3\sec t_*+\tan t_*-2+3\ell(t_*)+2\log\sec t_*$. The displayed $B$ allows the extra nonnegative slack $\sec t_*-1$.

Reverse time and reflect $j\mapsto3-j$ to get the identical bound on $\pi/2-\langle\alpha(T-t_*)\rangle$, using the integral of $\|C\|$ over the final window. To see the terminal condition explicitly, let $\mathcal R$ be that reflection. The new propagator at time $s$ is $\mathcal R\mathcal U(T-s)\mathcal U(T)^\dagger\mathcal R$ on the ring, with the identical formula on the infinite lattice. It sends $A_0$ along the reflected time reversal of the original trajectory because $\mathcal U(T)^\dagger A_3=A_0$. The transformed controls are $-C,-D^\dagger$ at reversed time and the transformed endpoint is again $S_3$. Reflection acts as $z^3\psi(-k)$ and flips the two parity spaces in a pair while preserving the uniform momentum measure.

Combining both windows with (2) and (4) yields
$$
 \frac{\pi}{2}\le
 \sqrt{10}\epsilon+\frac{8\eta}{\pi}B+
 \frac2\pi\left(\frac\pi2+\frac25+\epsilon^2\right).
$$
But $\sec t_*<5.04$, $\tan t_*<5$, $\ell(t_*)<2.32$ and $\log\sec t_*<1.63$, so $B<32.4$. These bounds follow from $\sin(1/5)\ge 1/5-(1/5)^3/6$, $\tan(1/5)>1/5$ and the exponential series through degree eight. With $\pi>3.14$, $\sqrt2>1.41$ and $\sqrt{10}<3.17$, the right side is bounded above by
$$
 \frac{3.17}{200}+\frac{8\cdot32.4}{200\cdot1.41\cdot3.14}
       +1+\frac{0.80005}{3.14}<1.565,
$$
whereas the left exceeds $1.57$. This contradiction proves the claimed bound. All gauge changes used absolutely continuous functions and no derivatives of the controls.


## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091554/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14058)

[1] [Zhang and Cui, proposal and problem discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/14058), for the shift model and previous bounds.

[2] [Qian, pinned proof for #15845](https://github.com/QingyunQian/OpenProblemHunter/blob/4fac3448a61218761d029337864c56b3916e9d62/problems/quantum-physics/PC-091554-opposite-shift-explicit-gap/submission/solution.md), for the cut estimate and determinant identity.

[3] [Kuang, pinned proof for #15926](https://github.com/fykuang02/open-problem/blob/25ed2a897ff38d2f3c41867e75f9e52942c97c7b/problems/PC-91554/README.md), for symmetry of the leakage estimates and the earlier two-sided arc bound.

[4] J. Antezana, G. Larotonda and A. Varela, [Short paths for symmetric norms in the unitary group](https://arxiv.org/abs/1001.0263), background on unitary path lengths. The finite-dimensional inequality needed here is proved in Section 1.

## Prior work on this problem

Zhang and Cui [#14058](https://github.com/OpenRSI-Foundation/physics-commons/issues/14058) give strictness. The explicit penalties in [#15845](https://github.com/OpenRSI-Foundation/physics-commons/issues/15845) and [#15926](https://github.com/OpenRSI-Foundation/physics-commons/issues/15926) are $10^{-11}$ and $10^{-7}$. I use the cut and endpoint determinant methods of those proofs. The new ingredient is a speed limit averaged over momentum pairs, together with a gauge for estimating their parity at each end. [Review #16879](https://github.com/OpenRSI-Foundation/physics-commons/issues/16879) concerns the original bound in #15845.
