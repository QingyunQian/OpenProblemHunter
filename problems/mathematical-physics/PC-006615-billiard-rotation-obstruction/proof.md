# PC-6615 · No finite list of rotations suffices, even near a circle

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Theorem.** Given any finite nonempty family $\mathcal F$ of reduced rotations $0<p/q<1/2$, there are real-analytic strictly convex billiard tables arbitrarily $C^\infty$-close to the unit disk for which
$$
\left.\frac{d}{dt}\Delta_{p/q}(\Omega_t)\right|_{t=0}>0
\qquad (p/q\in\mathcal F)
$$
simultaneously, under either normalization in the problem. All these functionals are nonmonotone. In particular, a denominator bound valid in a whole neighborhood of the disk is impossible. This leaves open an unbounded, table-dependent choice of rotation.

## The tables

Let $P$ be the least common multiple of the denominators. Take $n=1+kP$, $m=n+P$, and $K=n^3$. First take $k$ sufficiently large depending on $\mathcal F$, then take a small positive $\varepsilon$. Prescribe the support function in normal angle $\theta$ by
$$
h=1+\varepsilon f+\varepsilon^2 g,\qquad
f=\cos n\theta+\cos m\theta,\qquad
g=-K\cos P\theta.
$$
For fixed $k$ the curvature radius $h+h''$ is positive for all small $\varepsilon$. In particular these are genuine analytic convex curves.

## Maximizing with one vertex fixed

Fix one rotation. Put $a=\pi p/q$, $s=\sin a$, $c=\cos a$. Parameterize the fixed vertex by polar angle $\phi$. The polar radius in that coordinate is
$$
r=1+\varepsilon f+\varepsilon^2(g-f'^2/2)+O(\varepsilon^3),
$$
by writing the boundary point as $e^{i\theta}(h+ih')$ and inverting $\phi=\theta+\arctan(h'/h)$.

At the circle the maximizing polygon in traversal order has angles $\theta_i=\phi+2ai$ modulo $2\pi$, $0\le i<q$. Indeed the forward angular increments have sum $2\pi p$, so strict concavity of $2\sin(x/2)$ on $[0,2\pi]$ forces equality of increments, even allowing limiting coincident vertices. The negative Hessian on angular perturbations vanishing at vertex zero is positive definite, as seen below. Thus the implicit function theorem gives a unique smooth branch of maximizers, which remains global by compactness of the ordered closed simplex and uniqueness at the circle. This is uniform in $\phi$. The expansions below can be differentiated with respect to smooth shape parameters, using that branch.

Write the angles as $\theta_i+\varepsilon x_i+O(\varepsilon^2)$ with $x_0=0$. Indices are cyclic in traversal order and function subscripts denote evaluation at $\theta_i$. The first-order value $2s\sum f_i$ vanishes. The second-order value is the maximum over $x$ of
$$
2s\sum_i g_i-s\sum_i(f_i')^2
+\frac{c^2}{4s}\sum_i(f_{i+1}-f_i)^2
+\sum_i A_i x_i-\frac{s}{4}\sum_i(x_{i+1}-x_i)^2,
$$
where
$$
A_i=2s f'_i+\frac{c}{2}(f_{i-1}-f_{i+1}).
$$
For example the chord length for radii $1+u,1+v$ with separation $2a$ expands as $2s+s(u+v)+c^2(u-v)^2/(4s)$ through degree two. Varying the separation by $\varepsilon(x_{i+1}-x_i)$ gives the last quadratic penalty and the cross term contributing the difference in $A_i$. The unknown second-order angular increments telescope.

For the next computation allow amplitudes $b_n,b_m$ in $f$. Write $Jf$ for the same cosine series with each $\cos j\theta$ changed to $-\sin j\theta$. Both frequencies are $1$ modulo $q$, so
$A=2s(f'-c^2Jf)$ on the vertices. Each sampled mode is a zero-sum eigenvector of the cyclic graph Laplacian with eigenvalue $4s^2$. Thus the last two terms maximize to
$$
s^{-1}\sum_i (f'_i-c^2Jf_i)^2 .
$$
The additive constant in $x$ can always be chosen to enforce $x_0=0$. Similarly the term with the squared $f$-differences becomes $sc^2\sum f_i^2$.

Averaging the squares over the $q$ vertices leaves only a constant and the difference frequency $P$, since $2n,2m,n+m$ are $2$ modulo $q$. The coefficient from $f$ of $\cos(P\phi)$ in the second-order value divided by $q$ is $b_nb_m C$, with
$$
C=-s nm+sc^2+(n-c^2)(m-c^2)/s
  =\frac{c^2}{s}(n-1)(m-1).
$$
Adding $g$ and setting the amplitudes equal to one yields
$$
L_{p/q}(\phi)=\text{constant}+\varepsilon^2q D\cos(P\phi)+O(\varepsilon^3),
\qquad D=C-2sK.
$$

## The flow creates a larger oscillation

At the initial time, in normal coordinates the velocity is
$$
h_t=\lambda h-(h+h'')^{-1/3}.
$$
For fixed perimeter $\lambda=\int(h+h'')^{-1/3}d\theta/\int h\,d\theta$. For fixed area it is $\int(h+h'')^{2/3}d\theta/\int h(h+h'')\,d\theta$, by the area variation. Both give $\lambda=1+O(\varepsilon^2)$ because $f$ has mean zero. A positive time change does not change the signs.

Put $\mu_j=(4-j^2)/3$. The linear amplitudes have velocities $\mu_n,\mu_m$. The second-order velocity of the $P$-mode of the support function is
$$
-K\mu_P-\frac{2}{9}(n^2-1)(m^2-1)
$$
from the quadratic term $-2(f+f'')^2/9$. Other second-order oscillatory modes of the velocity are nonresonant. Hence
$$
\dot D=(\mu_n+\mu_m)C-2sK\mu_P-\frac{4s}{9}(n^2-1)(m^2-1).
$$
These derivatives can equivalently be taken on the straight line in support functions with the stated initial velocity. This uses only smooth differentiation of the maximization formula at the initial table.

For each fixed member of the list, $C=O(n^2)$ while $K=n^3$. Consequently $D<0$. In $\dot D$ the first term is negative for large $n$, the positive middle term is $O(n^3)$ and the last term is negative of order $n^4$. Thus $\dot D<0$ too, simultaneously on the finite list.

Finally the arclength measure is $(1+O(\varepsilon))\,d\phi$, with initial time derivative $O(\varepsilon)\,d\phi$. Subtracting the arclength mean and differentiating the integral therefore gives
$$
\dot\Delta_{p/q}(0)=2\pi q^2\varepsilon^4 D\dot D+O(\varepsilon^5)>0.
$$
The initial variance is positive as well. The normalized affine curve shortening convergence to an ellipse recalled by Kaloshin and Sorrentino, Appendix F.2, implies that the variance tends to zero. Indeed the maximum over ordered polygon parameters is continuous under smooth convergence of the boundary, and each elliptic billiard has constant pinned maximal length at the given rotation. Thus none of the selected functionals can be monotone over the evolution.

The argument also isolates the issue with using first-order Fourier damping alone. Every resonant coefficient of the first variation of these tables is zero for each selected rotation. The interaction of two nonresonant modes with the slow difference mode controls the first nonzero variation.
