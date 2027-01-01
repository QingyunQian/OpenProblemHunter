# PC-7673 · A detuned stable branch with a 16/125 deficit in the large-spin kick noise

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Spin-relaxation backaction in rotational noise of a levitated ferromagnet](https://openrsi.foundation/openrsi-physics/commons/p/PC-007673/)

**Partial result**

Taking the spin limit before the long-record limit in the collective lowering model the relative loss of low-frequency shot power is 4z x²/(1+x²)², with z the squared transverse polarization and x the dimensionless detuning defined in the proof. It vanishes on resonance. A stable mechanical branch can approach a fold with z = 1/5 and x = 1/2, giving a deficit of 16/125 of the independent-kick noise. The spin limit is proved from the finite-spin counting equations with a coherent initial spin.

This is an ordered limit with spin taken large before record length. It does not prove a uniform stationary finite-spin bound, branch residence time, or laboratory detection. The detuned fold is a new model operating point, distinct from the parameters reported in the source.

## A detuned operating point

Consider the intrinsic spin noise at an operating speed $v$ as in [1,2]. Take the irreducible spin $S$, in angular-frequency units, with rotating-frame Hamiltonian and **counted** operator
$$
 H=B\cdot J,\qquad L=\sqrt{\kappa/S}\,(J_x-iJ_y),\qquad
 \kappa=\alpha(\omega-v)>0 .
$$
Write $B_z=\Delta$ for the signed detuning (spin-rotation factor one) and $b$ for the length of the transverse drive field in frequency units. The input bath is vacuum and there are no other spin channels. The spin starts fully polarized along the stable spin direction specified below. This calculation concerns frozen-speed intrinsic torque, subsequently used in the linear mechanical model.

For the lower-hemisphere orientation let $0<z<1$ solve
$$
 b^2=z\left(\kappa^2+\frac{\Delta^2}{1-z}\right),\qquad
 x=\frac{|\Delta|}{\kappa(1-z)} .
 \tag{1}
$$
The right side of the first equation is strictly increasing. For $\Delta=0$ take $0<b<\kappa$. For the number $N_T$ of lowering events,
$$
 \boxed{\quad
 \lim_{T\to\infty}\lim_{S\to\infty}
 \frac{\operatorname{Var}N_T}{\mathbb E N_T}
 =1-\frac{4zx^2}{(1+x^2)^2} .
 \quad} \tag{2}
$$
At resonance the correction vanishes in this order of limits. The finite-spin resonance analysis of [2] gives much stronger control there. Equation (2) predicts a strictly negative correlation correction off resonance, with a dependence on detuning **and** tilt. Below I exhibit a stable mechanical branch ending at $z=1/5,\ x=1/2$, where the deficit approaches $16/125$ of the independent-kick power.

## Fluctuation equations with finite-spin error control

Set $u=\sqrt z,\ w=\sqrt{1-z}$ and take axes
$$
 e_3=(u,0,-w),\quad e_1=(w,0,u),\quad e_2=(0,-1,0).
$$
A rotation of the transverse reference phase allows $B=h e_3+\kappa u e_2$ with $h=-\Delta/w$ by (1). It changes the phase of $L$ only. Write $J_i=e_i\cdot J$ for these right-handed axes and take $J_3=S$ initially. Define
$$
 M=S-J_3,\quad X=J_1/\sqrt S,\quad Y=J_2/\sqrt S,\quad
 c=\sqrt{\kappa S}\,u,\qquad
 C=L-c=\sqrt\kappa\,(wX+iY-uM/\sqrt S).
$$
In the drift generator the substitution of $C$ for $L$ adds $(ic/2)(C-C^\dagger)=-\kappa uJ_2$ to the Hamiltonian, leaving $hJ_3$. This centers the spin exactly. Commutator noise coefficients are invariant under the shift. The output count still uses $L$.

Here is a fixed-time justification of the limit. All Heisenberg operators below act on the initial polarized spin and vacuum vector. The vacuum equations of [3], with input annihilation increment $dA$, give for a spin observable $Z$
$$
 dZ=\left(i[hJ_3,Z]+\tfrac12(C^\dagger[Z,C]+[C^\dagger,Z]C)\right)dt
    +[C^\dagger,Z]dA+[Z,C]dA^\dagger .
$$
Operators on the right are evolved up to the current time. The output equation is
$$
 dN=d\Lambda+L^\dagger dA+L\,dA^\dagger+L^\dagger L\,dt
$$
with input number increment $d\Lambda$. Write $dQ=dA+dA^\dagger,\ dP=-i(dA-dA^\dagger)$.

For each fixed $T$ and positive integer $m$,
$$
 \sup_{t\le T}\langle(M(t)+1)^m\rangle\le K_{T,m}
$$
uniformly in $S$. Indeed in the $M$ basis, $C,X,Y$ have bandwidth one and column entries bounded by a constant times $\sqrt{j+1}$ at level $j$. This uses $j\le2S$ and the spin ladder coefficients. For $V=(M+1)^m$, the commutator $[V,C]$ has entries bounded by a constant times $(j+1)^{m-1/2}$ by the adjacent difference. The drift of $V$ thus has bandwidth at most two and entries $O((j+1)^m)$ since the Hamiltonian commutes with $V$. Its quadratic form is bounded above by a constant times $V$ by pairing adjacent terms with $2|ab|\le |a|^2+|b|^2$. Gronwall with initial expectation one proves the bound.

Use $[X,Y]=i(1-M/S)$ and $[X,M]=iY,\ [Y,M]=-iX$. In the stochastic equations
$$
 [X,C]=\sqrt\kappa[-1+M/S-iuY/\sqrt S],\qquad
 [Y,C]=\sqrt\kappa[-iw(1-M/S)+iuX/\sqrt S].
$$
Keeping the constant commutators and the linear part of $C$ gives the limiting system, with $a=\kappa w$,
$$
 d\binom{X_0}{Y_0}=
 D\binom{X_0}{Y_0}\,dt-\sqrt\kappa\binom{dQ}{w\,dP},\qquad
 D=\begin{pmatrix}-a&-h\\h&-a\end{pmatrix}. \tag{3}
$$
Use the same initial $X,Y$ for this linear comparison at each $S$. In particular the real parts of the transverse eigenvalues are negative. The omitted drift terms are sums of products of a bounded number of $X,Y,M$ with coefficients $O(S^{-1/2})$ or smaller. Their action on the initial vector has norm $O_T(S^{-1/2})$ by the moment bound and the same band estimates, since products of Heisenberg images are images of the products. The omitted stochastic coefficients have the same bound. The deterministic variation-of-constants formula with kernel $e^{D(t-s)}$, the triangle inequality for the drift and vacuum isometry for the creation integral therefore give vector norm errors $O_T(S^{-1/2})$ in (3). An adapted annihilation or input number integral kills the initial vacuum vector.

In the count equation $L^\dagger L=c^2+c(C+C^\dagger)+C^\dagger C$. The same bounds give
$$
 \frac{N_T-c^2T}{c}
 =Q_T+2\sqrt\kappa\,w\int_0^T X_0(t)\,dt+O_T(S^{-1/2}) \tag{4}
$$
on that vector. Thus first and second moments of the normalized count converge to those of the displayed linear expression. Its mean is zero and its second moment is independent of $S$, using the initial transverse variances $1/2$, zero symmetrized covariance and independent input. In particular $\mathbb E N_T/(ST)\to\kappa z$. The common vacuum in (3) and (4) is essential for the sign.

## Long records after the spin limit

Integrate (3) and invert $D$. The initial and final transverse vectors contribute only bounded second moments independently of $T$, since $\|e^{Dt}\|=e^{-at}$. Thus the leading part of (4) is
$$
 \left(1-\frac{2a^2}{a^2+h^2}\right)Q_T+
 \frac{2\kappa w^2 h}{a^2+h^2}P_T .
$$
The two quadratures have variances $T$ and zero symmetrized covariance. The endpoint error in the variance divided by $T$ is $O(T^{-1/2})$ by Cauchy–Schwarz. Squaring and adding gives (2) since $|h|/a=x$. This proof makes no interchange of the spin and long-time limits.

## Matching a stable mechanical branch

Let $q>0$ be a fixed kick and let $\beta$ be the drag coefficient. In the large-spin torque law $\tau=qS\kappa z$, take $\beta/S$ fixed. Holding $b,\Delta,\omega$ fixed during differentiation, (1) gives
$$
 \frac{dz}{d\kappa}=-\frac{2z}{\kappa(1+x^2)},\qquad
 \frac{d(\kappa z)}{d\kappa}=z\frac{x^2-1}{1+x^2}.
$$
The equilibrium and fold conditions $\beta v=\tau,\ \beta=\tau'(v)$ imply $v/\omega=(1+x^2)/2$ for $x<1$. Choose $v_*=5\omega/8$, $\kappa_*=\alpha(\omega-v_*)$, $z_*=1/5$, $|\Delta|=2\kappa_*/5$, and $b$ from (1). Then $x_*=1/2$. This is a genuine fold. Indeed
$$
 \frac{d^2(\kappa z)}{d\kappa^2}
 =\frac{z}{\kappa(1+x^2)^2}
 \left[2(1-x^2)-4x^2\left(1+\frac{2z}{(1-z)(1+x^2)}\right)\right]
$$
has bracket $1/10$ there. Hence $\tau(v)/v$ has a strict local minimum. At slightly higher drag the lower-speed solution is stable since $\tau'(v)-\beta<0$. Its predicted deficit tends to $16/125$.

For the linear mechanics of [1,2], dividing out the driven response and subtracting the independent gas spectrum gives intrinsic torque noise. In two-sided conventions the independent baseline is $q^2$ times the event rate. The fractional residual relative to it is (2) minus one. The operating point is a model choice. The residual relative to **total** noise may be much smaller. These equations leave open the achievable bandwidth, thermal spin channels, branch switching, and whether a real rotor permits resolving the dependence in (2).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007673/)

[1] Sato, Oue, Matsuo and Kato, [Quantum fluctuation in rotation velocity of a levitated magnetic particle](https://arxiv.org/pdf/2306.12193), Eqs. (12)–(13) and discussion of the torque and backaction.

[2] Yu and Qian, [PC-7672 submission #3738](https://github.com/OpenRSI-Foundation/physics-commons/issues/3738) and [proof](https://github.com/hmyuuu/OP/blob/main/problems/PC-007672-quantum-rotor-shot-noise/proof.md), for the calibrated Fano factor interpretation, the resonant bounds and the fixed-speed spin convention.

[3] Bouten, van Handel and James, [An introduction to quantum filtering](https://arxiv.org/pdf/math/0601741), §§4–6, for the vacuum stochastic calculus, system and output equations.

## Prior work on this problem

No solution was located under PC-7673. For PC-7672 Yu and Qian obtained strong finite-spin bounds at resonance. Here the drive is detuned and the order of limits is specified.
