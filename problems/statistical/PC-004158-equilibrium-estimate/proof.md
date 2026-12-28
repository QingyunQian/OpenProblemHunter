# Direct canonical sampling with a transverse closure constraint (PC-004158)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Regime and performance

For a fixed-density anisotropic three-dimensional family with **exactly** $\chi=1/5$, I give an independent sampler with expected $O(N/\varepsilon)$ real-arithmetic operations and $O(N)$ storage at total variation error at most $\varepsilon$, $0<\varepsilon\le1/2$. Every ideal draw is exactly stealthy. The construction retains a collective constraint coupling all transverse coordinates. It applies to a long periodic channel and does not solve the case of bounded aspect ratio with all dimensions growing.

Use $K=2\pi$, density $3$, $N=30j+6=3n$, $n\ge100$, and $M=3(N-1)/5$. The side lengths are
$$
L_x=M-1/2,\qquad L_y=1,\qquad L_z=N/(3 L_x).
$$
Since $L_z<1$, the only constrained pairs are longitudinal modes $1,\ldots,M-1$ and the first transverse $y$ mode. Every mixed mode lies strictly outside the ball. Use the inclusive cutoff of the question and any fixed strictly positive weights inside it. Canonical configurational densities factor between the three coordinate arrays at every temperature.

The $x$ coordinates are a randomly shifted, randomly permuted grid. Indeed for $z_i=\exp(2\pi i x_i/L_x)$, the first $M-1\ge N/2$ zero power sums kill that many elementary symmetric functions by Newton's identities. Because $|z_i|=1$, $e_{N-j}=e_N\overline{e_j}$, so all intermediate coefficients vanish. Thus the $z_i$ are a rotated set of $N$-th roots. Compactness concentrates the low-temperature measure on the ground set, and the transitive symmetry fixes its law uniquely. The $z$ spatial coordinates are independent uniform points on their circle.

## Transverse target

Write $v_i=(\cos 2\pi y_i,\sin 2\pi y_i)$. At positive temperature the transverse law is iid uniform directions tilted by $\exp(-c_N|\sum v_i|^2/T)$ with $c_N>0$. Its limit is the planar random-walk bridge at endpoint zero, **including** the density factor from conditioning.

Here is a justification even for even $N$ with collinear singular configurations. For $m\ge5$ write $p_m$ for the planar Lebesgue density of the sum of $m$ independent directions. The characteristic function is $J_0(|t|)^m$, integrable by the $O(|t|^{-1/2})$ fixed-order Bessel asymptotic. Inserting any angular Fourier monomial in the integral replaces the factors by fixed integer-order Bessel functions times unit phases, still integrable. Thus all such weighted densities are continuous. The Gaussian tilt converges on these test functions to the weighted density at zero divided by $p_N(0)>0$, and trigonometric approximation suffices for weak convergence. In particular the endpoints $A,B,C$ of three independent blocks of $n$ steps, after conditioning, have $C=-A-B$ and joint density in $(A,B)$
$$
p_n(A)p_n(B)p_n(-A-B)/p_N(0).
$$
This follows also for Fourier-weighted blocks by convolution, so the conditional block interiors given their endpoints have the ordinary independent bridge laws. Collinear endpoints have measure zero.

## Sampling algorithm

In each proposal generate three independent unconditioned blocks of $n$ uniform directions. Let their resultant lengths be $a,b,c$. If they cannot form a strict triangle, reject. Otherwise put
$$
u=(c^2-a^2-b^2)/(2ab),\qquad D=ab\sqrt{1-u^2},\qquad h=\varepsilon/20.
$$
Reject if $D<hn$. Else accept with probability $hn/D$. On acceptance rotate the first block to a uniform resultant direction, rotate the second to signed angle $\pm\arccos u$ relative to it using a fair sign, and rotate the third to close their sum. Return the resulting angles modulo one together with the independent $x,z$ draws.

Indeed, prior to conditioning, each block has an independent uniform overall orientation given its shape modulo rotation. Fix the first orientation and solve for the other two under closure. The two solutions have equal absolute Jacobian $|B\times C|=D$, where the cross denotes the scalar planar determinant. Thus changing variables in the two angles gives the closure density multiplier $2/((2\pi)^2D)$ for strict triangles. This disintegration can equivalently be done in polar coordinates in the block density above. The cut removes singular proposals and the acceptance probability implements the multiplier up to a constant. Consequently the returned law is the exact target conditioned on $D\ge hn$.

## Explicit error and expected work

For $n\ge100$ the following bounds suffice, where $p_n^{(1)}$ is a one-coordinate marginal density,
$$
\|p_n\|_\infty\le0.4/n,\quad
\|p_n^{(1)}\|_\infty\le0.7/\sqrt n,\quad
p_N(0)\ge1/[\pi(N+1)].
$$
For the last bound, $N$ is even, so retain only $0\le r\le2$ in $(2\pi)^{-1}\int_0^\infty r J_0(r)^Ndr$ and use $J_0(r)\ge1-r^2/4$. For the upper bounds $0\le J_0(r)\le e^{-15r^2/64}$ on $[0,1]$ by its alternating series. On $r\ge1$ use $|J_0(r)|\le\sqrt{2/(\pi r)}$. Indeed $w=\sqrt r\,J_0(r)$ solves $w''+a w=0$ for $a=1+1/(4r^2)$. Then $w^2+(w')^2/a$ is nondecreasing with limit $2/\pi$ by the standard large-argument asymptotic. The bounds follow by integrating these envelopes to power $n$ against $r\,dr/(2\pi)$ and $dr/\pi$, respectively. The tail integrals before these prefactors are $(2/\pi)^{n/2}/(n/2-j)$ for $j=2,1$.

For independent unconditioned $A,B$, split at $|A|=\sqrt n$ and use the density bound to get $\mathbb E|A|^{-1}\le(1+0.8\pi)/\sqrt n$. Conditional on $A$, the component of $B$ normal to $A$ has density bounded by $0.7/\sqrt n$. It follows that
$$
\Pr_{\rm bridge}(D<hn)
\le \frac{0.4\pi(3n+1)}{n}\,1.4(1+0.8\pi)h
\le 20h=\varepsilon .
$$
This is precisely the total variation lost by restricting the bridge. By the closure multiplier the proposal acceptance probability equals
$$
2\pi^2 h n\, p_N(0)\Pr_{\rm bridge}(D\ge hn)\ge h.
$$
Each trial takes $O(N)$ work. There is no chain correlation or equilibration time. The estimate assumes ideal uniform draws and real operations. The floating-point implementation is a numerical check, with no claim of continuous-law TV accuracy from finite-bit outputs.

A weight diagnostic follows from exchangeability under the ideal untruncated bridge and $\sum v_i=0$. For $i\ne j$ the expected dot product is $-1/(N-1)$, hence $\mathbb E|A|^2/n=(N-n)/(N-1)$. The test script reports this comparison separately from stealthiness, because a small residual alone cannot verify the weights.
