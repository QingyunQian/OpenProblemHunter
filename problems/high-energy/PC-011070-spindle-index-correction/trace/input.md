# PC-11070 · Manuscript before final editing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This archived input documents development. Read the [final manuscript](../submission/solution.md) for the reviewed statement, attribution, sources and scope.

## What a spindle integral actually computes

There are two distinct sums over the poles. Localization of the ordinary integral uses the two tangent weights and inverse stabilizer orders. Projection of the quantum fields onto orbifold sections involves, in addition, nonidentity group elements. These operations can give different answers even for the coefficient of $N^2$. The distinction matters before attempting a $1/N$ expansion.

Write $m=n_-$, $n=n_+$, $a=1/n>b=1/m$, $x=c_1(R)$, $j=c_1(J)$, $p=p_1(T_{\rm base})$. Use the $J$ convention with tangent weights $aj,-bj$ and R restrictions $x+aj/2,x+bj/2$. Reversing $J$ reverses the off-diagonal coefficient below. A common additive shift of the R weights proportional to $j$ is a basis change and must be accompanied by the corresponding change of the trial mixing. The ordinary fiber integral of the R class is $(a-b)/2$ as required. Fractional weights here are Lie-algebra conventions. The combined spin, R, flavor and gauge lift must still exist.

Let $A={\rm Tr}_4R^3=16(5a_4-3c_4)/9$, $B={\rm Tr}_4R=16(a_4-c_4)$, with $a_4,c_4$ the exact four-dimensional anomalies. Set
$$U(z)=\frac A6(x+zj/2)^3-\frac B{24}(x+zj/2)(p+z^2j^2).$$
In Chern–Weil cohomology the vertical real tangent plane contributes the square of its Euler class to $p_1$. Ordinary equivariant localization with stabilizer factors $1/n,1/m$ therefore gives
$$I_4^{(1)}=\frac{U(a)-U(b)}{j}.$$
Indeed the tangent denominators are $aj$ and $-bj$ and precisely cancel the magnitudes of the stabilizer factors. This is a polynomial, including at $j=0$. Other background Chern classes can be inserted in the same difference formula with their corresponding pole lifts.

Use $I_4=k_{RR}x^2/2+k_{RJ}xj+k_{JJ}j^2/2-k_g p/24$. With $\Delta_l=a^l-b^l$ the identity part is
$$
k_{RR}^{(1)}=\frac{A\Delta_1}2,\quad
k_{RJ}^{(1)}=\frac{A\Delta_2}8-\frac{B\Delta_1}{24},\quad
k_{JJ}^{(1)}=\frac{A\Delta_3}{24}-\frac{B\Delta_2}{24},\quad
k_g^{(1)}=\frac{B\Delta_1}2.
$$
Dropping the vertical Pontryagin term misses both $B$ contributions to the mixing matrix. Its effect on the extremized value can be obtained without solving for the shift of the extremum at first order. For $\delta k$ the entire subleading anomaly change, the first variation of $c_R$ is $3(\delta k_{RR}+2\epsilon_0\delta k_{RJ}+\epsilon_0^2\delta k_{JJ})$.

For any **completed** matrix with only $J$ mixing and $k_{JJ}\ne0$,
$$\epsilon_*=-k_{RJ}/k_{JJ},\qquad c_R=3(k_{RR}-k_{RJ}^2/k_{JJ}),\qquad c_L=c_R-k_g.$$
These require a unitary $(0,2)$ fixed point, the correct R normalization, and no missing currents. For several mixing currents replace division by the inverse of their anomaly block on the nondegenerate subspace, checking separately that any null directions have vanishing mixed anomaly. When $B=0$ and there are no corrections, $\epsilon_0=-3(a+b)/(a^2+ab+b^2)$ and $c_R=3A(a-b)^3/[8(a^2+ab+b^2)]$. With $A=32a_4/9$ this is the stated large-rank value. This check fixes the factor of two in the mixed anomaly.

## Supplying the two missing characters

For a Lagrangian UV description consider each four-dimensional Weyl fermion, taking the positive internal Dirac index to give right movers. Reverse the sign for opposite chirality. On the complex spindle the index bundle is represented by the Dolbeault complex on $E=K_\Sigma^{1/2}\otimes V$ with the gauge and global couplings in $V$. Only the combination need be an honest orbibundle. In a pole chart of order $d$ choose a generator acting on the tangent by $\zeta=\exp(2\pi i/d)$. Denote the continuous tangent weight by $w$, and the combined actions on one fiber eigenline of $E$ by $\zeta^\ell$ and $\exp X$. Here $X$ includes the horizontal background classes and the lifted geometric rotation, including the half-canonical contribution $-w/2$. With the action on sections given by pullback by the inverse on the argument, the correction to the character is
$$C_d(E)=\frac1d\sum_{s=1}^{d-1}\sum_{\rm lines}
\frac{\zeta^{s\ell}e^X}{1-\zeta^{-s}e^{-w}}.$$
For nonabelian backgrounds use the corresponding equivariant trace. In the degree-four expression the inverse is expanded in $w$ only to second order. There is no pole in this expansion. The formula follows by averaging the cyclic projector and applying the fixed-point character on holomorphic jets at the origin, whose monomial of order $k$ carries factor $(\zeta^{-s}e^{-w})^k$. The identity term uses the global index integral instead. Equivalently its localized factor is $e^{-w/2}/(1-e^{-w})=1/w-w/24+\cdots$ times the character of $V$, explaining the vertical correction above.

Thus in the pure R and rotation background with trivial continuous color flux the full prescription is
$$I_4=I_4^{(1)}+\left[(1-p/24)\sum_{\rm fermions,\,poles} C_d(E)\right]_{4}
+I_4^{\rm loc}.$$
The subscript takes form degree four. $I_4^{\rm loc}$ includes genuine two-dimensional fields and inflow, distinct from projection. For nontrivial gauge bundles one must use the actual lifted identity term too, cancel the gauge anomalies, and retain all mixable global symmetries. The integers $\ell$ are chart weights of the full bundle, not choices independently adjustable at each pole of a fixed line. For example a line $\mathcal O(k)$ has weights given by the reduction of $k$ in homogeneous coordinates, converted to tangent generators by multiplying by the modular inverse of the other coordinate's weight.

## A check in maximal Yang–Mills

Take $m,n$ odd, coprime, with $m-n$ divisible by six, for example $(7,1)$ or $(11,5)$. Then the R line of unit charge is $\mathcal O((m-n)/2)$, since $\deg\mathcal O(1)=1/(mn)$. All fractional powers needed for maximal SYM exist. The canonical line is $\mathcal O(-m-n)$ by the weighted Euler sequence. Use trivial color bundle and no extra defects. The four adjoint fermions have R charges $1,-1/3,-1/3,-1/3$. Their index lines are exactly
$$\mathcal O(-n),\qquad \mathcal O(-(2m+n)/3)^{\oplus3}.$$
Both weights are strictly between $-m-n$ and zero. There are no global sections because a weighted polynomial cannot have negative degree. There is no $H^1$ either, by duality with the sections of $\mathcal O(-m-n-k)$ for a line of weight $k$. This proof can also be read from the two-chart Čech complex, in which the surviving Laurent monomials in degree one require both exponents strictly negative.

Consequently the entire equivariant index is zero, for every continuous lift. In this projection the summed pole terms are **exactly** $-I_4^{(1)}$ in the displayed background, with $A=8(N^2-1)/9$, $B=0$ for $SU(N)$. The cancellation is macroscopic. It is a check on the character formula and rules out assigning the holographic anomalies to the ordinary zero modes of that projection. A vanishing matrix cannot be used in the division formula for $\epsilon_*$. No supersymmetric flow for this projection was assumed.

## What is and is not fixed

For a proposed completion these formulas impose a matching condition. The sum of stabilizer, modified gauge-bundle and defect terms must restore the required leading matrix relative to the chosen UV projection. Even success at order $N^2$ cannot fix the order-one answer. For instance adjoining a decoupled neutral complex left-moving Fermi field at a pole shifts $k_g$ by $-1$ while leaving the R and rotation matrix unchanged when its superconformal R and rotation charges vanish. It contributes one to $c_L$ and zero to $c_R$. An independent compact supersymmetric torus sector with one complex boson and one complex fermion of each chirality instead adds three to each central charge when its R current is included. Neither changes the original four-dimensional anomaly polynomial or flux. These examples describe alternative pole definitions, without identifying them with the smooth IIB dual.

A unique finite-rank answer for that dual requires the chart representations of its microscopic fields, possible gauge-sector sums and localized or inflow anomalies. The calculation provides the part fixed by the bulk and a way to test the remainder once those data are supplied.
