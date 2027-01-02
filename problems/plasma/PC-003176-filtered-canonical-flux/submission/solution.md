# A regularity obstruction to a plasmoid-supported plateau for the GEM midplane flux range

PC-3176 · [Large-system limit of the globally normalized collisionless Harris-sheet reconnection rate](https://openrsi.foundation/openrsi-physics/commons/p/PC-003176/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

I obtain an exact filtered electron canonical-flux transport identity. With uniform local density bounds, bounded magnetic field and electron second moments and a uniform in-plane electron bulk Hölder exponent h>0, the rate over the specified 0.5 to 3 window is O((d_i/ℓ)^(h/(1+h))). No factor counts islands. A residual inequality tests what must fail for a positive plateau.

A conditional exclusion. The assumptions concern the evolved kinetic solution on the whole active interval and may fail at kinetic layers. They are not derived from the Harris initial state. No unconditional extrapolation of finite PIC data is claimed.

Can a proliferation of X and O points alone keep the specified max-minus-min rate finite in a large, reflection-symmetric collisionless system?

## Use the diagnostic actually measured

Write $L=\ell/d_i$, and use $\ell,\ell/V_A,B_0,B_0\ell,n_0$ as units of length, time, field, flux and density. Then $F=\operatorname{osc}_x\psi(x,0,t)$ with $\mathbf B_{\rm plane}=\hat y\times\nabla\psi$ is the flux range in Huang et al. For crossing times $t_1,t_2$ at 0.5 and 3, $\overline R=2.5/(t_2-t_1)$. Individual interior islands need not contribute additively to this range. Allow the maximizing and minimizing points to change without following particular nulls.

Use a $y$-independent gauge $A_y=-\psi$ in flux units, choosing the spatially uniform part so that $E_y=\partial_t\psi$ in electric field units. For electrons the ignorable coordinate gives an exactly conserved single-particle label

$$
q=\psi+\epsilon v_y,\qquad \epsilon=\frac{m_e}{m_i}\frac{d_i}{\ell}=\frac{1}{25L}.
$$

Indeed $(\mathbf v\times\mathbf B)_y=\mathbf v_{\rm plane}\cdot\nabla\psi$. Here velocities are in units of the stated $V_A$. This uses the nonrelativistic kinetic equation. For relativistic motion replace $v_y$ in the label by mechanical momentum in $m_e V_A$ units and require the corresponding mixed moments below. No uniform guide-field or scalar-pressure closure enters.

## Filter the label density together with the number density

Let brackets denote electron velocity integration against the distribution at a point, $n=\langle1\rangle$, $v$ hereafter the in-plane particle velocity, and $u=\langle v\rangle/n$. Use a smooth even nonnegative unit kernel $G_r$ of radius $r$ in the plane, supported away from walls when centered at the midplane, even separately in $z$. Let bars denote convolution. Set

$$
N=\bar n,\quad U=\overline{nu}/N,\quad
\Phi=\overline{\langle q\rangle}/N,\quad
\Psi=\overline{n\psi}/N,\quad Y=\overline{\langle v_y\rangle}/N .
$$

Then $\Phi=\Psi+\epsilon Y$. Conservation of the two densities, expanded using the quotient rule, gives the exact identity at $X$,

$$
(\partial_t+U\cdot\nabla)\Phi
=-\frac1N\int \nabla G_r(X-X')\cdot
\left[n(u-U)(\psi-\Psi)+
\epsilon\langle(v-U)(v_y-Y)\rangle\right](X')\,dX' .
$$

Here $U,\Psi,Y$ inside the integral are frozen at $X$. For instance the terms from differentiating these means in a covariance cancel because the centered first moments integrate to zero. This version requires no derivatives of the unfiltered pressure or density.

## A rate inequality with a measurable failure term

Let $D_r$ be the supremum over the midplane of the absolute right side, $Z_r=\sup_x |U_z\partial_z\Phi|(x,0)$, and $b_r(t)=\sup_x|\Phi-\psi|(x,0,t)$. Along the filtered horizontal velocity on the midplane the derivative is bounded by $D_r+Z_r$. Its flow maps the periodic line onto itself. Equivalently use the upper derivative of the maximum and the lower derivative of the minimum. Hence

$$
\left(1-\frac{2[b_r(t_1)+b_r(t_2)]}{2.5}\right)\overline R
\ \le\ 2\langle D_r+Z_r\rangle_{[t_1,t_2]} .
$$

The endpoint term accounts for using the raw flux to select the averaging interval. In the continuum reflection symmetry of the benchmark the normal velocity moment is odd and $Z_r=0$. A noisy or asymmetric run can measure this additional term. This inequality also allows inspection of just the filtered extrema in the derivative argument if smoother data permit.

Suppose on a fixed strip around the line throughout the interval

* $0<n_*\le n\le n^*$ and $\langle|{\bf v}|^2\rangle/n\le M^2$ for the full velocity,
* $|\nabla\psi|\le K$ and $|u(X)-u(X')|\le H|X-X'|^h$, $0<h\le1$.

For $r$ within the strip, $b_r\le Kr+\epsilon M$. Within the filter, $|u-U|\le H(2r)^h$ and $|\psi-\Psi|\le 2Kr$. The second centered mixed moment divided by local density is bounded by $4M^2$ by Cauchy. With $\|\nabla G_r\|_1=\|\nabla G_1\|_1/r$,

$$
D_r\le \frac{n^*}{n_*}\|\nabla G_1\|_1
\left(2^{h+1}HK r^h+4M^2\epsilon/r\right).
$$

Choosing $r=\epsilon^{1/(1+h)}$ proves the stated decay for size-independent constants and symmetry. Even a uniform modulus of continuity suffices for vanishing by taking $r=\sqrt{\epsilon}$ and replacing $H(2r)^h$ by that modulus. Conversely a positive plateau with negligible endpoint and symmetry defects requires nonvanishing mean filtered transport, even if the number of secondary islands diverges. The test distinguishes steep electron velocity increments from concentrated momentum flux and density depletion. It does not assume uniform regularity through a train of kinetic current layers. A local observed roughness by itself is only a necessary obstruction to this argument and cannot prove positive signed growth.

## Verification

Run python3 flux_check.py with NumPy. Two manufactured streams with different velocities transport their own labels. The derivative along the filtered velocity, evaluated independently by centered differences, agrees with the two kernel terms to below 2×10⁻¹⁰ in this test. This checks the quotient and signs in a one-coordinate reduction. The code also checks the scale balance at three exponents. It does not simulate the benchmark.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 flux_check.py`.

## Sources

[Official statement for PC-3176](https://openrsi.foundation/openrsi-physics/commons/p/PC-003176/)

- [Huang et al., midplane definition, Figs. 1 and 4 and averaging interval](https://arxiv.org/abs/2604.18787)
- [Two-dimensional kinetic constants of motion in current sheets](https://doi.org/10.1029/2001JA000304)
- [Background on breakdown of flux freezing in rough flows](https://doi.org/10.1088/0004-637X/743/1/51)
