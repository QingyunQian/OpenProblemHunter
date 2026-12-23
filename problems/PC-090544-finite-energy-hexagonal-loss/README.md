# Finite-energy hexagonal packets attain the predicted loss exponent

For [PC-90544, proposal #3779](https://github.com/OpenRSI-Foundation/physics-commons/issues/3779), put $g=\gamma$ (loss probability). We exhibit one-mode isometries $V_g$ with code-averaged energy $O(g^{-3})$ and prove the **actual optimal-recovery** asymptotic

$$
1-F_e^{\rm opt}(g;V_g)=\left(\frac32+o(1)\right)
\exp\left(-\frac{1-g}{g}\frac{\pi}{\sqrt3}\right).
$$

In particular $c_*\ge\pi/\sqrt3$, four times the conservative achievable exponent in the question. The matching lower bound on error here is for these packets. A uniform converse for general encoders at this exponent is open.

The theta-series prediction, including the six shortest vectors and factor $1/4$, is prior work of [Zheng, He, Lee, Noh and Jiang, Eqs. (14), (15), (21), (22)](https://arxiv.org/pdf/2412.06715v1). We give a direct proof for finite-energy states on a single joint small-loss/large-energy path. The argument bounds relative operators on the environment in operator norm and uses one bounded test for the converse. It requires no truncation of a perturbative fidelity series.

## Extension to varying energy

The [energy-scaling theorem](energy.md) proves a joint formula for $0<1-t^2\le C_0g$ with fixed $C_0$. The same leading prefactor is achieved using $O(\log(1/g)/g^2)$ energy and the same exponent using $O(\log(1/g)/g)$ energy. At damping $1-t^2=cg$ for fixed $c>0$ the exact exponent for these encoders is $2A/(1+c+\sqrt{1+c})$. The proof uses a bounded thermal observable and a dimension-independent estimate on purification distance.

## Joint reference and input

Use $[Q,P]=i$ and $D(z)=\exp(z a^\dagger-\bar z a)$, so that $D(z)D(w)=e^{i\operatorname{Im}(z\bar w)}D(z+w)$. Write $A=\pi/\sqrt3$, $u=\sqrt A$, $v=u e^{i\pi/3}$. The qubit-oscillator operators $X\otimes D(u), Z\otimes D(v)$ commute. Write their products of integer powers as

$$
P_z\otimes D(z),\qquad z=ku+lv,\qquad P_z=e^{-i\pi kl/2} X^k Z^l.
$$

Then $P_{-z}=P_z^\dagger$, and $P_z$ is traceless for every shortest vector. The six shortest vectors have $|z|^2=A$ since $|z|^2/A=k^2+kl+l^2$.

Use a finite-energy version of the [GKP comb](https://arxiv.org/pdf/quant-ph/0008040). With $T=t^{\hat n}$, $0<t<1$, set

$$
J_t=\frac{1-t^2}{2}\sum_z P_z\otimes T D(z) T.
$$

This is an unnormalized positive rank-one operator. Here are details of the comb identity and convergence.

* First use square generators at $u_0=\sqrt{\pi/2}, v_0=i u_0$. On wavefunctions they translate by $d=\sqrt\pi$ and modulate by $e^{idx}$. In input qubit component $j$, summing modulations gives $\sum_l e^{il(dy+\pi j)}=2d\sum_m\delta(y-(2m+j)d)$ by Poisson summation. Translation by $kd$ changes qubit component to $i=j+k\bmod 2$. Thus the unsmoothed kernel in block $i,j$ is $2d$ times the outer product of the two corresponding combs. This is a distributional identity on Schwartz functions. The lattice sum against Schwartz tests converges since translation and modulation matrix elements decay rapidly.
* The real map from the two square generators to $u,v$ has determinant one. Its metaplectic implementation sends Weyl displacements accordingly and preserves Schwartz space, so the outer product identity persists. The oscillator heat kernel $T$ maps tempered distributions to Schwartz functions by exponential damping of their polynomially bounded Hermite coefficients. It is injective on them. This proves rank one and finite energy.
* For $r=t^2$, the useful identity

$$
T D(z)T=e^{-(1-r)|z|^2/(2(1+r))}
D(w)r^{\hat n}D(w),\qquad w=tz/(1+r)
$$

follows by normal ordering or the Bargmann kernel below. Hence summability holds even in trace norm, since the unitaries preserve singular values and $\operatorname{Tr}r^{\hat n}=1/(1-r)$.

Define $B=2\operatorname{Tr}_{\rm osc}J_t$. The thermal characteristic function gives

$$
B=\sum_z P_z e^{-(1+r)|z|^2/(2(1-r))}.
$$

Thus $B=I+O(e^{-c/(1-r)})$ for a constant $c>0$ as $t\uparrow1$. Apply $B^{-1/2}$ on the reference on both sides of $J_t$. The resulting pure density operator has reference marginal $I/2$, hence is an encoded Bell pair for an isometry. Choose **$1-r=g^3$**. Its mean energy is $O((1-r)^{-1})$: put $r'=(1+r)/2$, compare the same rank-one comb smoothed at $r'$ and $r$, and use $\sup_{n\ge0} n(r/r')^n=O((1-r)^{-1})$. The normalization ratio $(1-r)/(1-r')=2$, the trace at $r'$ stays bounded, and the reference filter has bounded norm.

## Exact loss identity

The complementary output of pure loss is an attenuator of transmissivity $g$ up to an irrelevant phase. Denote it by $\mathcal L_g$. Put

$$
h=1-(1-g)r,\qquad s=gr/h,\qquad \tau=(1-s)s^{\hat n}.
$$

For each summand one has exactly

$$
(1-r)\mathcal L_g(T D(z)T)
=e^{-(1-h)|z|^2/(2h)}
\sqrt\tau\,D(z/\sqrt h)\,\sqrt\tau.
$$

Indeed the kernel in unnormalized coherent variables $x,y$ of $TD(z)T$ is $\exp(-|z|^2/2+t z x-t\bar z y+rxy)$. Replace $x,y$ by $\sqrt g x+\sqrt{1-g}\bar w,\sqrt g y+\sqrt{1-g}w$ and integrate with $e^{-|w|^2}d^2w/\pi$ to trace the other port. Completing the square and including $1-r$ gives

$$
\frac{1-r}{h}\exp\left(-\frac{2-h}{2h}|z|^2+
\frac{\sqrt g\,t}{h}(zx-\bar z y)+sxy\right),
$$

the kernel on the right. In particular the relative series below converges in operator norm without multiplying an unknown remainder by an unbounded inverse.

## Six environment coherences

Write $\rho$ for the joint reference-environment state of this encoded Bell pair, $\omega=I/2\otimes\tau$, and set

$$
q=e^{-(1-h)A/(2h)},\qquad
S=\sum_{|z|^2=A} P_z\otimes D(z/\sqrt h).
$$

The identity just proved gives $\rho=\sqrt\omega(I+H)\sqrt\omega$, where

$$
I+H=(B^{-1/2}\otimes I)
\left[\sum_z q^{|z|^2/A} P_z\otimes D(z/\sqrt h)\right]
(B^{-1/2}\otimes I).
$$

Thus $H=q S+o(q)$ in operator norm. All terms beyond the first shell have total norm $O(q^3)$ by the convergent lattice sum at any fixed $0<q_0<1$. The filter changes the result by $O(e^{-c/g^3})$. We have $S=S^\dagger$, $\|S\|\le6$, $\operatorname{Tr}_{R} S=0$, and $\operatorname{Tr}\omega H=0$.

Two estimates give the needed constant:

$$
\operatorname{Tr}\omega S^2=6+o(1),\qquad
\operatorname{Tr}\sqrt\omega S\sqrt\omega S=6+o(1).
$$

For the first, opposite pairs give six identities. Every other pair has a nonzero displacement $w=(z+z')/\sqrt h$ and its thermal expectation has modulus $\exp(-(1+s)|w|^2/(2(1-s)))=o(1)$. For the second, $\|[\sqrt\omega,S]\|_2=o(1)$ in Hilbert-Schmidt norm. Indeed

$$
\operatorname{Tr}\sqrt\tau D(w)\sqrt\tau D(-w)
=\exp\left(-\frac{1-\sqrt s}{1+\sqrt s}|w|^2\right).
$$

This follows by taking the Hilbert-Schmidt overlap of two displaced normalized thermal Gaussians of parameter $\sqrt s$ and dividing by the undisplaced overlap. Equivalently integrate their characteristic functions by Weyl Parseval, using $\operatorname{Tr}[(1-b)b^{\hat n}D(y)]=e^{-(1+b)|y|^2/(2(1-b))}$, which follows from the coherent kernel trace. At $w=z/\sqrt h$ the exponent magnitude is $g^3 A/((1+\sqrt s)^2 h^2)=O(g)$. The squared commutator norm per summand is twice one minus the overlap. The two traces therefore differ by $o(1)$.

## Optimal recovery for these packets

By purification, optimal Bell fidelity equals the supremum over environment states $\xi$ of squared purification overlap between $\rho$ and $I/2\otimes\xi$. Indeed dilate recovery to an isometry on the surviving output. Projection onto the Bell pair leaves an arbitrary vector on environment and decoder garbage. Optimizing its normalized direction and the decoding isometry gives precisely this expression by Uhlmann's theorem. One may enlarge the garbage space freely and take suprema throughout.

For achievability take $\xi=\tau$. Hilbert-Schmidt amplitudes $\sqrt\omega\sqrt{I+H}$ and $\sqrt\omega$ purify the two states. Their overlap is

$$
\operatorname{Tr}\omega\sqrt{I+H}
=1-\tfrac18\operatorname{Tr}\omega H^2+O(\|H\|^3)
=1-(6/8+o(1))q^2.
$$

This Taylor remainder is uniform by bounded functional calculus for $\|H\|\le1/2$. Squaring gives error at most $(6/4+o(1))q^2$.

For the reverse direction take purifications $a,b$ of $\rho,I/2\otimes\xi$ with real nonnegative overlap within $o(q^2)$ of the optimal root fidelity. Then $\|a-b\|=O(q)$, and both reduced states are $O(q)$ in trace norm from $\omega$ since $\|\rho-\omega\|_1\le\|H\|$. Extend $S$ by identity on the purifying space. Its expectation on $b$ is zero for **every** $\xi$, while that on $a$ is $(6+o(1))q$ by the second trace estimate. Consequently

$$
(6+o(1))q\le\|a-b\|(\|Sa\|+\|Sb\|)
=(2\sqrt6+o(1))\|a-b\|.
$$

Here the first trace estimate and boundedness of $S$ control both norms. Since $1-|\langle a,b\rangle|^2=(1+o(1))\|a-b\|^2$, the converse for this family follows. Finally $h=g+(1-g)g^3$ implies $1/g-1/h=O(g)$, so $q^2=(1+o(1))e^{-(1-g)A/g}$ as claimed.

## Reproduction

Run **python3 check.py** with NumPy. It compares the thermal sandwich with direct loss Kraus sums in a 72-level compression at 18 settings, checks the projected joint comb for two dampings, and illustrates the shortest-shell trace and thermal overlap estimates. These finite floating-point tests are regression checks. Very small tails may underflow to zero. The asymptotic proof uses infinite-dimensional identities and operator bounds throughout.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
