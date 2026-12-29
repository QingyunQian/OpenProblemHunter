# Bow and twist admit arbitrarily long line-tied force-free layers

## Result and scope

Yes for equilibrium **existence** with the specified lengths and field strengths as controls. The planar estimate $L_{\rm pl}\simeq 2\lambda G/S$ of Klimchuk et al. uses the curvature of a single in-plane guide arc, guide strength $G$ and upstream shear $S\ll G$. A normal force alone contributes zero on projection along the sheet. But a twisted, bowed strip permits a guide line to keep bending **toward the strip center within the surface** on each turn. It need not be a single arc of sag bounded by the half-length. I construct smooth force-free fields satisfying this geometry, with $L$ unbounded. The equilibrium has nonzero magnetic pressure drop from center to ends and does not use a compensating gas-pressure gradient.

For precision, length of a smooth current layer means the full width at half maximum of current magnitude along its reversal line in a transverse cut. Use $2a=\lambda$. The guide strength is measured along the local guide direction at either end and, in the upstream, averaged between the two sides. The reversing strength is the half-jump of the signed transverse component at the two upstream sampling points. The symmetric member has equal individual upstream magnitudes. These conventions specify measurable quantities for a finite-thickness layer. The ends are tapered, not imposed as exact discontinuous Y-points. The question fixes neither a Y-point topology nor the entire end-to-end map of an initially untwisted field. Such additional constraints would define a different existence problem.

## 1. Exact magnetic reduction

Let $\mathbf e_s,\mathbf e_n$ be orthonormal transverse vectors rotating through $qz$ about $\mathbf e_z$, and set
\[
 \mathbf X=s\mathbf e_s+n\mathbf e_n+z\mathbf e_z,\quad
 \mathbf K=\partial_z\mathbf X=\mathbf e_z+q(s\mathbf e_n-n\mathbf e_s),
 \quad h=|\mathbf K|^2=1+q^2(s^2+n^2),\quad H=1+q^2s^2.
\]
All scalar functions below are independent of the helical coordinate $z$. A helical flux representation is
\[
 \mathbf B={F(\psi)\mathbf K+\nabla\psi\times\mathbf K\over h}.
\]
It satisfies $\nabla\cdot\mathbf B=0$, $\mathbf B\cdot\nabla\psi=0$, and
\[
 \nabla\times\mathbf B-F'\mathbf B
 =\mathbf K\left({2qF\over h^2}
 -\nabla\cdot{\nabla\psi\over h}-{FF'\over h}\right).
\]
For example $\nabla\times(\mathbf K/h)=2q\mathbf K/h^2$ and $\mathbf K$ generates a Euclidean isometry preserving $\psi$, hence $[\mathbf K,\nabla\psi]=0$. These identities prove the reduction by the product rule. Set the parenthesis to zero. This enforces full three-component magnetic force balance with constant negligible plasma pressure.

Take the sheet core $n=d$ with $|d|\ll a$. Its guide vector is $\mathbf K/\sqrt h$. The through-sheet normal is $\mathbf N=(\mathbf e_n-qs\mathbf e_z)/\sqrt H$. The unit tangent perpendicular to the guide in the strip is $\mathbf T=(\mathbf e_s+qn\mathbf K/h)\sqrt{h/H}$ evaluated at $n=d$, and we use the same local frame on neighboring strips. The reversing component is
\[
 B_T={H\psi_n-q^2sn\psi_s\over\sqrt{hH}} .
\]

## 2. A localized thin solution that exists at positive thickness

Use a length $\delta>0$ and field constants $F_0,U>0$, with $U<F_0$. Put
\[
 m=(n-d)/\delta,\quad \psi=U\delta\phi,\qquad
 F^2=F_0^2-U^2(1-e^{-2\phi}).
\]
Take the positive root. Thus $FF'=-(U/\delta)e^{-2\phi}$. Prescribe analytic Cauchy data
\[
 \phi(s,0)=f(s)=b[1+((s/a)^2-1)^3],\quad
 \phi_m(s,0)={\delta q^2sd\over H} f'(s),\qquad b>0.
\]
Consequently $B_T=0$ on the core even for an offset strip. Also $f(0)=0$, $f(\pm a)=b$ and $f'$ vanishes at these three places. The guide is there the entire field.

The limit profile on each fixed compact $(s,m)$ rectangle is
\[
 \phi_0=f(s)+\log\cosh\left(m e^{-f(s)}/\sqrt H\right).
\]
It solves $H\phi_{0,mm}=e^{-2\phi_0}$ with the limiting data. Its first derivative changes sign across zero and the second derivative there is strictly positive. Thus $B_T$ reverses, with thickness of order $\delta$ at the center and peak current of order $U/(\mu_0\delta)$. For bounded $s,m$ these assertions persist for sufficiently small **positive** $\delta$.

Here are details ensuring the thin solution is more than a formal expansion. With $s=s_0+\delta\xi$ and $n=d+\delta m$ the exact flux equation is
\[
 \partial_i\left({g^{ij}\over h}\partial_j\phi\right)
 ={e^{-2\phi}\over h}+{2q\delta F\over U h^2},\quad
 (g^{ij})=\begin{pmatrix}1+q^2 n^2&-q^2sn\\-q^2sn&H\end{pmatrix},
 \qquad i,j=\xi,m .
\]
This follows from unit volume Jacobian and the gradients of $s,n$. Solve for $\phi_{mm}$, whose coefficient $H/h$ is positive. The rescaled equation and data are analytic through $\delta=0$. At zero the solution is independent of $\xi$ and is the displayed profile at $s_0$.

For clarity about the Cauchy problem for this elliptic equation, only **analytic existence**, not continuous dependence in Sobolev norms, is used. On a fixed compact range of $s_0,m$ the limiting solution and its first derivatives have uniform analytic neighborhoods and $F$ is bounded away from zero. Apply the analytic Cauchy–Kowalevski theorem with parameters to the first-order normal system for $(\phi,\phi_\xi,\phi_m)$ on tangential complex disks of radius one. The majorant bound gives a common positive normal step for data in a bounded analytic neighborhood of these limiting data, on disks shrunk by one half. To continue for $N$ such steps, start on a disk of radius $N+2$ in $\xi$, applying the same unit-disk estimate about every interior center. Shrink the available disk by one per step. The starting data converge uniformly on any such fixed larger disk as $\delta\to0$, since their argument is $s_0+\delta\xi$. At each step analytic dependence and compactness allow a further decrease of $|\delta|$ to stay in the same bounded neighborhood. Only finitely many steps are needed on a fixed rectangle. This proves existence, parameter dependence and convergence there, including derivatives on smaller rectangles. The local solutions agree by analytic uniqueness. Evaluating at $\xi=0$ with $s_0$ a parameter gives the required macroscopic $s$ derivatives as well.

## 3. Fixing the dimensions and strengths exactly

Let $h_c=1+q^2d^2$ and $h_e=h_c+q^2a^2$. Since $\mu_0|\mathbf j|=|F'||\mathbf B|$, on the core
\[
 \mu_0|\mathbf j|={U\over\delta}{e^{-2f}\over\sqrt h}
 \sqrt{1+|\nabla\psi|^2/F^2}.
\]
The square-root correction is $1+O(\delta^2)$, equal to 1 at center and ends. The leading expression decreases strictly for $s>0$ because $f'\ge0$ and $q>0$. It has strictly negative second derivative at 0. Reflection symmetry in $s$ and smooth convergence preserve this ordering on the finite cross section used below. Setting
\[
 e^{-2b}=\tfrac12\sqrt{h_e/h_c}
\]
therefore fixes the half-maximum locations at $\pm a$ exactly.

Fix the end guide magnitude $F(b)/\sqrt{h_e}=G$, writing $F(b)$ for $F$ at $\phi=b$. Take upstream at $s=0,m=\pm3$ and require the mean guide component $F/\sqrt h$ there to be $G$ and the half-difference in $B_T$ to be $S$. At $\delta=d=0$ in the scaled problem these four constraints are triangular after a change of variables. Write $t=\sqrt{1+q^2a^2}$. They give
\[
 U=S/\tanh3,\quad F_0^2=G^2+S^2,\quad
 G^2(t^2-1)=S^2-U^2+\tfrac12 U^2t,\qquad b=-\tfrac12\ln(t/2).
\]
For $0<S/G\ll1$ the last polynomial has a unique root between 1 and 2 since the left minus right is negative at 1, positive at 2 and has derivative $2G^2t-U^2/2>0$. All pivots, including $dt/dq$, are nonzero. The implicit function theorem now fixes $U,F_0,q,b$ at sufficiently small positive $\delta$ and small $d$, retaining **all four constraints**. For $d=0$ the solution is symmetric in $n$ and the two individual upstream guide magnitudes coincide. For small nonzero $d$ one can alternatively specify the guide and shear on the positive side alone by the same nonsingular limiting system.

At $S/G=.1$ the limiting $qa$ is .07045. One full turn already spans about $89.2a$ compared with the planar estimate $40a$. This ratio is only illustrative. Unbounded separation below is exact and independent of taking thickness to zero.

## 4. A finite tube and both kinds of curvature

For the lateral boundary choose the connected tube around the axis of the sheet given by $\phi\le c_*$, for example $c_*=4$. In the limiting profile this sublevel is compact in the scaled cross section since $f\to\infty$ and $\log\cosh$ grows with $|m|$ for bounded $s$. The level is regular because $\phi_{0,m}$ vanishes only at $m=0$ and there $f'=0$ only at levels 0 and $b$. It encloses the upstream points at $\log\cosh3<4$. Choose a slightly larger compact rectangle before applying the analytic existence argument. Regularity, enclosure and compactness persist. The lateral surface is magnetic and the solution extends through it locally. There is no material side force needed inside the smooth solution. For small $S/G$ the axial component is strictly positive throughout: $\mathbf K$ has bounded transverse magnitude $O(qa)$ on the compact section, $F$ is of order $G$, and $|\nabla\psi|=O(U)$ uniformly there. In particular every field line travels from one tied plate to the other without leaving the tube.

The guide curvature is
\[
 \boldsymbol\kappa_K=-{q^2(s\mathbf e_s+d\mathbf e_n)\over h},\quad
 \boldsymbol\kappa_K\cdot\mathbf e_s=-q^2s/h,\quad
 \boldsymbol\kappa_K\cdot\mathbf N=-q^2d/(h\sqrt H).
\]
Thus $d\ne0$ realizes normal bending **as well as** the persistent inward projection. On the strip $|\mathbf B|^2=(F^2+|\nabla\psi|^2)/h$. Its pressure decreases from center to ends. The term $-F^2 q^2 s/h^2$ in $\partial_s(|\mathbf B|^2/2)$ is exactly the projected guide curvature tension. The other terms, including the small cross-sheet field multiplying a large transverse derivative, are balanced by the full force-free equation. Dropping these terms would not be justified merely by the thinness. The construction does not attribute tangential balance to a perpendicular force.

Cut the same equilibrium by line-tied end planes $z=0,L$, with zero velocity and the equilibrium boundary flux fixed. The parameters, transverse length, thickness and field strengths do not depend on $L$. For $L=2\pi j/q$ with any positive integer $j$, even the entire field patterns at the plates coincide in the same Cartesian coordinates. The central line has precisely this endpoint separation. The intervening twisted field and full field-line mapping may change with $j$. Thus no finite upper bound follows from the three quantities in the question. For a simple untwisted cylindrical bow the projected tension may instead be unchanged or reduced. The result concerns existence, not ideal kink stability, reachability by a particular driver, or continuation at fixed magnetic topology and helicity.
