# Sliding families have an extensive Hessian deficit above one half and a genuine quench basin near the endpoint

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Use continuous Euclidean gradient descent of the step-potential energy, starting from independent uniform points. I give a universal linearized obstruction at fixed exclusion ratio, and prove a positive-probability nonlinear basin result along a different sequence near the upper sliding endpoint. Neither result presupposes a uniform distribution on the zero set.

## The family

Take a two-dimensional square of side $m$, $N=m^2$ and wavevectors $2\pi(k,n)/m$ with integer indices and $0<k^2+n^2\le R^2$, $R<m$. Thus $\chi$ is their count divided by $4(m^2-1)$. For $R/m\to\rho>0$ this tends to $\pi\rho^2/4$. Keeping density and cutoff fixed is possible for the fixed-ratio result. For the endpoint sequence the cutoff tends to $2\pi$ from below.

Locate a particle at $(i+\delta_j,j+t)$ for each $0\le i,j<m$ modulo the box. The row shifts and $t$ vary freely. The horizontal sum kills every $k$ not divisible by $m$. At $k=0$ the row sum kills the remaining constrained modes. Outside, the intensity at $(m,n)$ is proportional to
$$
 \left|\sum_j e^{2\pi i(\delta_j+n j/m)}\right|^2 .
$$
All $m$ residues are generally nonzero, in contrast to a single residue for a uniform commensurate shear. The family has $m+1$ sliding and translation coordinates. Below, crystallinity means an extra exact translation that permutes rows, or concentration on a single such residue. Generic independent row phases have neither. This definition allows the unavoidable unit translation along a row.

## Nullity at fixed ratio

At a zero the real Hessian rank is the rank of the differentiated Fourier constraints, since the energy above its minimum is a positive sum of squared moduli. Complexify the real coordinates and include both signs of the wavevectors. This leaves rank unchanged as each conjugate pair is equivalent by an invertible row operation to its real and imaginary rows. Fourier transformation in $i$ separates $m$ sectors $h=k\bmod m$, each with $2m$ columns. For each $(k,n)$ the remaining coefficients at row $j$ are proportional to
$$
 e^{2\pi i(k\delta_j+nj)/m}(k,n).
$$

At $h=0$ the nullity is at least $m+1$. Put $\ell=\lfloor(m-R)/2\rfloor$. For $1\le h\le\ell$ only $k=h$ can occur, so there are at most $2\lfloor R\rfloor+1$ equations. The opposite sectors have the same bound. For $R>m/2$ these sectors are disjoint. Consequently the Hessian nullity **in excess of the slider tangents** is at least
$$
 2\ell(2m-2\lfloor R\rfloor-1).
$$
For $\sqrt{2/\pi}<\rho<1$ this is at least $[2(1-\rho)^2+o(1)]N$ for every choice of phases. The nominal count crossing $\chi=1/2$ cannot give transverse harmonic stability of these sliders. Along any of the additional null directions energy starts at order at least four, by expanding the Fourier amplitudes. This does not imply a nonlinear path of zeros.

## A Morse–Bott basin

Now let $R=m-1/2$, $m\ge16$. I prove that an open neighborhood of a generic sliding configuration is attracted to the slider family. First exhibit rank at the special shear $\delta_j=j/m$. For $k=h+am$ remove the common row phase $e^{2\pi i h j/m^2}$ by column scaling. Fourier transformation in $j$ groups the vectors $(k,n)$ by $n+a\bmod m$.

At $h=0$ the rank is $m-1$. By conjugation consider $1\le h\le m/2$. Set
$$
 A=\lfloor\sqrt{R^2-h^2}\rfloor,\qquad B=\lfloor\sqrt{R^2-(m-h)^2}\rfloor .
$$
Here $A\ge m/2$ and $A+B\ge m$. For the second inequality the sum before taking floors is concave in $h$. At $h=1$ it exceeds $m+2$ since $\sqrt{(m-1/2)^2-1}>m-1$ and $\sqrt{m-3/4}>3$. At $h=m/2$ the same bound follows by squaring for $m\ge16$.

For each residue take its smallest absolute representative $n$. If there are two representatives with magnitude at most $A$, the two vectors with $k=h$ are independent. Otherwise $|n|<m-A$, so $|n+1|\le B$. The vector $(h-m,n+1)$ belongs to that same block and its determinant against $(h,n)$ is $h+mn\ne0$. Thus every nonzero sector has full rank, giving exactly $m+1$ zero directions. The rank persists off the zero set of a nontrivial analytic minor on the phase torus. In particular it holds almost everywhere in the family.

Here are details of the dynamical implication. Around a full-rank point take orthogonal tangential and normal coordinates $u,v$ in a small flat chart in the labelled configuration torus. The family is affine there. The normal Hessian is uniformly positive after shrinking the chart. Taylor expansion gives
$$
 \frac{d}{dt}|v|^2\le-c|v|^2,\qquad |\dot u|\le C |v|^2 .
$$
Thus a smaller open rectangle stays inside and converges to a point of this family. Choose the starting patch with all first-star residues bounded away from zero and with no extra row translation. These are open conditions available by genericity, and the total tangential drift can be made arbitrarily small. Independent uniform data have strictly positive probability in that rectangle. The same holds after conditioning on convergence to some exact ground state.

This supplies noncrystalline sliding outcomes at unbounded sizes with a fixed gradient protocol. It does not give a uniform probability in size. At any fixed interior ratio the extensive deficit obstructs extending that proof. In particular the limiting conditional fractions versus competing crystals and disordered states remain undetermined.
