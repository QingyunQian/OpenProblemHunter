# PC-91533 · Lieb-class ensemble representation of every spherical neutral-atom ground density, at arbitrary Z

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can a local potential in the Lieb class reproduce every neutral atom’s ground density with independent electrons?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091533/)

**Partial result**

I prove exact fixed-particle-number noninteracting ensemble representability for every spherical neutral-atom ground density. The representing potential is radial, is $-Z/r+O(1)$ at zero and is bounded at infinity. The construction proves the spectral filling inequalities as well as the orbital equations. It also gives a sufficient condition for general radial densities.

Nonspherical densities of degenerate atomic ground spaces remain open. Representing a rotational average does not represent the original anisotropic state. The proof is independent of the proposed larger-class representation theorem.

## Radial criterion

Let $w(r)=\sqrt{4\pi r^2\rho(r)}$, $\int_0^\infty w^2=N$ a positive integer. Suppose $w$ is positive and smooth for $r>0$, $w(r)/r$ is $C^2$ and strictly positive at zero, and for large $r$
$$
 -C\le w'/w\le-c<0,\qquad |w''/w|\le C.                         \tag{1}
$$
Then $\rho$ has the required fixed-$N$ representation. Writing $h=w/r$, the potential can be chosen so that
$$
 v(r)=\frac{h'(0)}{h(0)r}+O(1) \quad(r\downarrow0),\qquad v=O(1)\quad(r\to\infty).
$$
We first prove this criterion. We use twice the kinetic energy until the final division by two.

## 1. Constrained search and a finite active boundary

For $\ell=0,1,\ldots$ write $d_\ell=2(2\ell+1)$ and $L_\ell=\ell(\ell+1)$. Use real radial columns $u_{\ell j}\in H^1_0(0,\infty)$ in the measure $dr$, absorbing square roots of occupations into them. Collect the columns as a vector $u(r)$ in a real Hilbert space. Minimize
$$
 T(u)=\int \left(|u'|^2+\sum_{\ell j}L_\ell u_{\ell j}^2/r^2\right)dr,\quad
 |u|^2=w^2,\quad G_\ell=\int u_\ell u_\ell^t\,dr\le d_\ell I .
$$
Equivalently the radial density operator in channel $\ell$ is $\Gamma_\ell=\sum_j |u_{\ell j}\rangle\langle u_{\ell j}|$ and $0\le\Gamma_\ell\le d_\ell I$. These operators have total trace $N$. Equal occupation over the $d_\ell$ spin and angular states gives the required radial density by the addition formula.

Choose $s$ with $d_s>N$. All channels above $s$ can be moved into $s$ by concatenating their columns there, because the trace is below its cap. This preserves the density and decreases the energy if any were present. A single column $w$ in $s$ is feasible. In the finitely many retained channels there is a minimum. Indeed the trace tails in position are controlled by $w^2$ and kinetic traces are bounded along a minimizing sequence. To see trace-norm precompactness, choose a nonnegative locally bounded weight tending to infinity sufficiently slowly to have finite integral against $w^2$. The Dirichlet half-line Laplacian plus this weight has compact resolvent by local compactness and the tail bound. Projection on its first modes leaves uniformly small trace on the complement, with off-diagonal trace norm bounded by the square root of this trace times $\sqrt N$ by Hilbert–Schmidt factorization. The constraints pass to the trace-norm limit (test the density against bounded multipliers), and the energy is lower semicontinuous by spectral truncation. Diagonalize the minimizing $\Gamma_\ell$ to choose orthogonal nonzero columns. Let $A_\ell$ be the finite set of columns of squared norm exactly $d_\ell$. All remaining eigenvalues of $G_\ell$ are separated from the cap by a positive gap, by compactness.

## 2. Infinitesimal additions and the dual inequality

It is important to test new orbitals, since stationarity alone could give excited-state densities. Use any compactly supported $H^1$ vector $Y$ in the existing columns, supported away from zero and satisfying $Y\cdot u=0$. In addition choose finitely many arbitrary real smooth tests $g_{\ell a}$ supported away from both ends, as **new** columns, and put $b(r)=\sum g_{\ell a}^2$. For small $t>0$ use old columns and new columns respectively
$$
 u(t)=\sqrt{w^2-t b}\ \frac{u+tY}{|u+tY|},\qquad \sqrt t\,g_{\ell a}.
$$
The old derivative at zero is $V=Y-bu/(2w^2)$ in $H^1$ on the compact support. The energy increment to first order is
$$
 E=2\int (u'\cdot V'+Lu\cdot V/r^2)+
 \sum_{\ell a}\int \left(|g'_{\ell a}|^2+L_\ell g_{\ell a}^2/r^2\right),
$$
where $L$ acts diagonally. For each active channel the first-order cap test is the symmetric matrix on $A_\ell$
$$
 D_\ell=\int (V_Au_A^t+u_AV_A^t)+
 \frac1{d_\ell}\sum_a
 \left(\int u_A g_{\ell a}\right)\left(\int u_A g_{\ell a}\right)^t .       \tag{2}
$$
Here $A=A_\ell$. This follows by the Schur complement in $d_\ell I-G_\ell(t)$: coupling to new columns has order $\sqrt t$ with inverse gap $1/d_\ell$ on those columns, and coupling to old inactive ones has order $t$. The remainder is $o(t)$ in operator norm. Thus strict negativity on all active spaces suffices for feasibility.

The tuples $(E,(D_\ell))$ form a convex cone in finite dimension: concatenate new tests, scale them by square roots and add tangent vectors. By minimality it misses the open cone of strictly negative entries (negative definite for matrices). Finite-dimensional separation gives nonnegative multipliers for energy and positive semidefinite ones for the caps, not all zero. The energy multiplier is positive: take $Y=0$ and one new test in the slack channel $s$, positive on a sufficiently large compact subinterval. Then all active tests are strictly negative since the active columns in each channel are independent already on some compact subinterval, by convergence of their Gram matrices. This also covers the case of no active constraints by using just the energy multiplier.

Normalize the energy multiplier to one. Rotate the saturated columns to diagonalize their multipliers, writing the resulting entries as $B_j\ge0$ with angular index implicit, and zero off the saturated columns. Thus $E+\sum\operatorname{tr}(B D_\ell)\ge0$. Testing both signs of $Y$ with no additions gives
$$
 -u''+(L/r^2+B)u=\lambda u,\quad
 \lambda=-w''/w+|P'|^2+P^t(L/r^2+B)P,\qquad P=u/w.                 \tag{3}
$$
Indeed subtract the radial projection $(u\cdot Y)u/w^2$ from arbitrary compact tests, integrate by parts using $u\cdot u'=ww'$, and use $|u'|^2=(w')^2+w^2|P'|^2$. The coefficient starts in $L^1_{\rm loc}$ on the open half-line. The equation then gives $W^{2,1}_{\rm loc}$ regularity and bootstraps there, also for Hilbert-valued columns since $L,B$ are bounded. Only finitely many nonzero columns remain: for each $\ell$ the unsaturated columns solve one common scalar second-order ODE and are orthogonal, hence number at most two.

Taking a single new column $g$ with $Y=0$ and using (3) in the old derivative gives, in each channel,
$$
 \int \big(|g'|^2+(L_\ell/r^2-\lambda)g^2\big)
 \ \ge\ -\sum_{j\in A_\ell} B_j\,|\langle g,u_j/\sqrt{d_\ell}\rangle|^2.    \tag{4}
$$
All formulas so far are on the open half-line. For $\ell>s$ the same inequality without a right-hand sum follows from the slack channel $s$ by increasing the centrifugal term.

## 3. Boundedness at infinity

Put $D=L/r^2+B$, $a=|P'|^2$. The normalized equation implies
$$
 a'=-4(w'/w)a+2P'\cdot DP.
$$
For large $r$, $D$ is bounded. If $y=\sqrt a$ ever exceeds a sufficiently large constant there, $y'\ge -2(w'/w)y-\|D\|\ge -(3/2)(w'/w)y$ while above the constant. It then stays above and $y$ grows at least as a multiple of $w^{-3/2}$. This contradicts $\int w^2 a<\infty$. Thus $\lambda$ is bounded at infinity.

## 4. Behavior at the nucleus

Set $H_\ell=-\partial_r^2+L_\ell/r^2-\lambda$. We first justify using the occupied columns as form tests in (4) before knowing the precise singularity. By (3), $w^2|\lambda|$ is integrable: the kinetic and centrifugal terms are finite, $B$ is bounded, and $w|w''|$ is integrable by the hypotheses. Cut off occupied columns near zero and infinity. The cutoffs converge in $H^1_0$ (use the one-dimensional Hardy inequality near zero) and in the weighted $L^2$ norm with weight $|\lambda|$. Ordinary smoothing on compact subintervals suffices thereafter. Thus (4) and the form version of the occupied equations $H_\ell u_j=-B_j u_j$ hold for these tests, including absolute values in (4).

There is a nonzero zero-angular-momentum column. Otherwise $H_0\ge0$ in (4), while testing it on a higher occupied column and subtracting that column's positive centrifugal energy gives a strict negative value. In channel zero take a column with largest $B_j=b_0$. Inequality (4) implies $H_0\ge-b_0$ by orthonormality. Taking the absolute value of this real column preserves its energy and reaches the bound. By testing perturbations with compact support, the absolute value solves the same scalar equation and is strictly positive inside by ODE uniqueness. Orient the column as $u_0>0$.

Near zero $u_0\le w=O(r)$ and
$$
 u_0''=(b_0-\lambda)u_0\le (b_0+w''/w)u_0\le C,
$$
since $w''$ is bounded and $w$ comparable to $r$. Thus $u_0-Cr^2/2$ is concave there and $u_0'(0+)=\lim u_0(r)/r$ exists and is finite. For a general $h'(0)$, the following argument ensures this limit is positive. If it were zero, the inequality $u_0''\le (C/r)u_0$ integrated twice would give $\sup_{0<t\le r}u_0(t)/t\le (Cr/2)\sup_{0<t\le r}u_0(t)/t$, impossible. The integration follows first from a positive lower endpoint and then from convergence of $u_0'$ at zero. In particular $ru_0'/u_0\to1$.

For any occupied column put $z=u_j/u_0$, a bounded function near zero. Then
$$
 (u_0^2 z')'=(L_\ell/r^2+B_j-b_0)u_0^2z .
$$
The flux has limit zero since its derivative is bounded and a nonzero limit would contradict boundedness of $z$. At $\ell=0$ this gives $z'=O(r)$. For $\ell\ge1$, $|z|=O(r^{3/4})$. Indeed for the operator $\partial^2+2(u_0'/u_0)\partial-(L_\ell/r^2+B_j-b_0)$, both $r^{3/4}$ and $r^{-1/2}$ have strictly negative image near zero, since $\alpha(\alpha+1)<2$ for both powers. Its zero-order term is negative. Dominate either sign of $z$ by $C r^{3/4}+\delta r^{-1/2}$ at the outer and an arbitrarily small inner endpoint, apply the maximum principle and let $\delta\downarrow0$. Integrating the flux now gives $z'=O(r^{-1/4})$. Normalize the finite vector of ratios (containing the constant one) to recover $P$. Consequently $|P'|^2+P^t L P/r^2=O(r^{-1/2})$.

In fact the endpoint remainder can be improved to bounded. The preceding estimate in (3) yields $|\lambda|\le C/r$, hence $u_0''=O(1)$ in absolute value and $u_0'/u_0=1/r+O(1)$. For $\ell\ge1$ use instead the positive barrier $r-Ar^2$ for sufficiently large fixed $A$ on a smaller interval. When $L_\ell=2$ the extra term contributes $-4A+O(Ar)$ and the other error is bounded. When $L_\ell>2$ the leading term is $(2-L_\ell)/r$. The same inner-end argument gives $z=O(r)$ and the flux gives $z'=O(1)$. Therefore $-\lambda=w''/w+O(1)$ at zero.

## 5. Global filling

Take $v=-\lambda/2$. Since $w''/w=2h'(0)/(rh(0))+O(1)$ near zero and the tail is bounded, $v\in L^{3/2}+L^\infty$. The radial forms now have the standard Dirichlet realization by Hardy's inequality and approximation. Inequality (4) shows that on the orthogonal complement of the listed negative-energy columns there is no negative spectrum. The listed ones are eigenvectors and are fully occupied, including angular and spin degeneracy. Every remaining occupied vector has energy zero. Thus the occupations fill from the bottom. More explicitly, normalize each column, giving each of its $d_\ell$ spin-angular orbitals occupation $\|u_j\|^2/d_\ell\le1$. These numbers sum to the integer $N$. On the zero-energy orbitals they are a convex combination of zero-one lists of the same sum (a vertex with two fractional coordinates could be perturbed in opposite directions). With all negative orbitals filled this gives a mixture of $N$-electron ground determinants. The addition formula gives density $w^2/(4\pi r^2)$ pointwise. This proves the criterion.

## 6. Why the atomic data satisfy it

Neutral atoms are strictly bound by the standard atomic binding theorem and have finite ground multiplicity by the essential-spectrum threshold. The spherical average of each ground density is strictly positive including at zero by Fournais, Hoffmann-Ostenhof and Sørensen, and has the stated radial regularity by their derivative results. Their fixed spin-sector formulation applies by decomposing into spin sectors and, within one sector, retaining the component with spins in a prescribed order. Antisymmetry supplies the others by permutations and a nonzero component must minimize in that sector. The density cusp gives $h'(0)/h(0)=-Z$ in the present kinetic convention. Goto's Theorem 1.1 supplies a finite strictly negative limiting logarithmic derivative of the spherical density below threshold. A change from kinetic $-\Delta$ to $-\Delta/2$ only rescales lengths and constants. For a finite mixture the logarithmic derivative is a convex average at each radius, so (1)'s first bounds follow. For radial data spherical averaging leaves the density unchanged.

For completeness, the second bound of (1) follows from local estimates and the first. Combine the many-electron eigenfunctions with the square roots of the mixture weights and the factor $\sqrt N$, including spin summation. Let $U(r)$ be their restrictions at $x_1=r\omega$, multiplied by $r$, valued in the Hilbert space of $\omega$, all other positions, spins and the mixture label. Then $\|U(r)\|=w(r)$. On a shell of fixed width four centered at large $r$ the full $L^2$ mass in norm is $O(w(r))$ by the log derivative bound. On the concentric shell of width two the full $H^2$ norm is $O(w(r))$ as well. Indeed each nuclear or pair Coulomb factor has $L^2$ multiplication norm controlled by the gradient via Hardy in one variable. Its quadratic form has arbitrarily small relative gradient bound by Cauchy–Schwarz. Testing the eigen-equation with a squared shell cutoff gives the interior gradient estimate by absorption. Applying the full Laplacian to a second cut-off function times the wavefunction gives the $H^2$ estimate by the multiplier bound and the Fourier estimate for the Laplacian. All cutoff derivatives are uniform.

One-dimensional trace in the radius thus bounds the shell values of $U$, $U'$ and all full first derivatives of the wavefunctions multiplied by $r$ by $Cw(r)$ in the indicated Hilbert norm. The radial equation gives
$$
 \langle U,U''\rangle =
 \langle U,(-r^{-2}\Delta_{S^2}+2H_{N-1}-2E-2Z/r+
 2\sum_{j>1}|r\omega-x_j|^{-1})U\rangle .
$$
This identity holds in real part almost everywhere after integration in the other variables. Angular and remaining kinetic terms are bounded by the first-derivative traces. Each interaction involving $r\omega$ uses Hardy in $x_j$ with center $r\omega$, uniformly in the angle. Thus the absolute value is $O(w(r)^2)$. Differentiating the squared norm twice gives $|w''/w|\le C$. This finishes the atomic application. A rotational average of an allowed ensemble is itself an allowed ground ensemble by rotation invariance. The argument does not remove the spherical restriction.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091533/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15311)

[Goto, Theorem 1.1](https://arxiv.org/pdf/2611.17969) on logarithmic derivatives at infinity. [Fournais, Hoffmann-Ostenhof and Sørensen, Theorem 1.2](https://arxiv.org/pdf/math-ph/0608022) on positivity and [their work on derivatives at the nucleus](https://arxiv.org/pdf/math-ph/0607004). [Larger-class result, Statement 4](https://github.com/exact-orbitals/ks-molecules/blob/c6e21ada83b876769a2de361dc63a2053eec0c06/STATEMENT.md) for comparison.
