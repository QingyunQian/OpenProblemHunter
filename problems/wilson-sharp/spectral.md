# A 21-place enclosure and localization of all optimizers

Let
$$
 \ell=1.0203726701839950670002,\qquad
 u=1.0203726701839950670008 .
$$
We prove $\ell<J_*<u$, a width of $6\cdot10^{-22}$. For the upper endpoint use [the independent spline calculation](certificate.md). For the lower endpoint we extend the displacement method of [Zhang and Cui, Sections 1–3](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/69ebd4dd758c175cccdfca1662ab0e73c9f5b938/wilson/proof.md). We use their linear tilt, a newly optimized potential with twenty orbits, larger trial spaces, extra scales and an integer implementation with explicit error accounting. Their numerical endpoints are not inputs. The [exact characterization and attainment](proof.md) also stand independently.

## 1. Oscillator bounds

In the real even sector, put $H=-\partial_f^2/\pi+\pi f^2$ and $L=\partial_f^2/\pi+\pi f^2$. For a normalized admissible $w$, minimize
$$
 \frac{\langle H+tL\rangle_w}{\sqrt{1-t^2}},\quad -1<t<1.
$$
The minimum is $J(w)$ at $t=(D/\pi-\pi A)/(D/\pi+\pi A)$. This bounded coordinate differs from the positive scale in the regularity proof. The involution $w\mapsto 2^{-1/2}\widehat w(f/2)$ interchanges the two energies $\pi A,D/\pi$. It preserves the constraints because these say
$\langle w,D_{jk}w\rangle=\delta_{j0}\delta_{k0}$ for $D_{jk}w(f)=e^{2\pi i kf}w(f-2j)$ by Fourier series, and the involution interchanges the two lattice directions up to sign. It suffices to consider $t\ge0$.

The normalized oscillator at $t$ has even spectrum $1,5,9,\ldots$ by dilation. For $t\ge3/5$ its ground state is $g=x^{1/4}e^{-\pi xf^2/2}$ with $x=\sqrt{(1+t)/(1-t)}\ge2$. Its $D_{01}$ expectation is $e^{-\pi/x}$, whereas that of $w$ vanishes. The trace distance bound $e^{-\pi/x}\le 2\sqrt{1-|\langle w,g\rangle|^2}$ follows by diagonalizing the difference of the two rank-one projections. The energy is at least $1+e^{-2\pi/x}\ge1+e^{-\pi}>u$ by the gap.

Write $B_{jk}$ for the four-sign average of $D_{jk}$, including repetitions. Each row $[j,k,b]$ of the first array of [dual.json](dual.json) contributes $b/10^{16}$ times $B_{jk}$ and, if $j\ne k$, the same multiple of $B_{kj}$. Let their sum be $V_0$ and set
$$
 V_t=V_0+0.85t(B_{01}-B_{10}), \qquad A_t=H+tL+V_t .
$$
This potential preserves real even functions and has zero expectation on all admissible windows. The sum of absolute lattice coefficients is below $6/5$ at $0,3/5$, hence throughout by convexity. By min-max the second eigenvalue of $A_t$ is at least $\beta=5\sqrt{1-t^2}-6/5$.

For a real unit trial vector $v$ define $\mu=\langle A_t\rangle_v$ and $m_2=\|A_t v\|^2$. If $\mu<\beta$, the spectral inequality $(A_t-\lambda_0)(A_t-\beta)\succeq0$ implies
$$
 \lambda_0(A_t)\ge\mu-(m_2-\mu^2)/(\beta-\mu).
$$
Each row $[p,c]$ of the other array gives $t=p/10^{12}$ and the trial vector in even Hermite modes $0,2,\dots,290$ by normalizing $c$.

For a mesh interval with midpoint $r$, compare both endpoint lower bounds with $a(1-rt)/\sqrt{1-r^2}$ by strict rational comparisons after squaring positive quantities. This line majorizes $a\sqrt{1-t^2}$ by concavity. Every fixed vector expectation of $A_t$ is affine, so the endpoint test suffices for the whole interval. Use $a=\ell$ until the mesh point $141/10^{12}$, and $a=u$ on every interval from there on. The finite test and outer estimate give a strict global lower bound and **exclude $|t|\ge 1.41\cdot10^{-10}$ for any minimizer**.

## 2. Full residual

The normalized Hermite modes of $H$ have eigenvalues $2j+1$, and $L$ has off-diagonal entries $\sqrt{(j+1)(j+2)}$ between $j$ and $j+2$, by the creation and annihilation operators. Include mode 292 in all matrix calculations. This contains the entire vector $y=(H+tL)v$. With $P$ the projection through that even mode,
$$
 m_2=\|y\|^2+2\langle y,PV_tPv\rangle+\langle v,PV_t^2Pv\rangle.
$$
The lattice operators multiply by adding their labels, since translation phases are one. The program forms the convolutions on the whole lattice for the constant, linear and quadratic terms of $V_t^2$ **before projection**.

For $z=\sqrt{2\pi}(j+ik)$, the Hermite matrix has exponential generating function
$$
 \sum_{a,b\ge0}\langle h_a,D_{jk}h_b\rangle
 \frac{X^aY^b}{\sqrt{a!b!}}
 = e^{-|z|^2/2}\exp(XY+zX-\bar zY).
$$
This follows by inserting the Hermite generating function
$e^{-\pi f^2/2+\sqrt{2\pi}fX-X^2/2}$ on each side and integrating the Gaussian. Thus for even $b,d$ and $a=b+d$ the real part is
$$
 e^{-\pi q}(2\pi)^{d/2}\Re(j+ik)^d
 \sqrt{\frac{b!}{(b+d)!}}\ L_b^{(d)}(2\pi q),\quad q=j^2+k^2 .
$$
Here the real part applies to the power. The reversed entry has the same real part. Opposite signs of $k$ cancel imaginary parts. The code groups terms by $q$ and computes the indicated complex integer powers exactly. The associated Laguerre polynomials start at $L_{-1}^{(d)}=0,L_0^{(d)}=1$ and obey
$$
 iL_i^{(d)}=(2i-1+d-2\pi q)L_{i-1}^{(d)}-(i-1+d)L_{i-2}^{(d)}
$$
at this argument, directly from the generating function coefficients.

## 3. Integer error bounds

[spectral.py](spectral.py) brackets $\pi$ by Machin's identity and alternating arctangent series, rounding every term outward. For $e^\pi$ the tail after degree 520 is at most $2\cdot4^{521}/521!<2^{-2200}$. Reciprocation and powers use positive interval products. The scale for these quantities and factorial square roots is $2^{2200}$, and that for the Laguerre recurrence is $2^{790}$. Integer square roots followed by an increment of one enclose the roots. All four endpoint products are considered when signs vary.

For each compressed kernel an integer center in units of $1/Q$, $Q=10^{40}$, is checked within $1/Q$ of the exact entry. In the accumulation step the program multiplies the lower endpoint by each signed weight and charges the full interval width times the absolute weight in either direction. The five kernels are $V_0$, the slope, their two squares and their product. Thus for dimension $n\le300$ and $0\le t\le0.6$ the operator norm errors for $PV_tP$ and $PV_t^2P$ are at most $2n/Q$ and $4n/Q$. The oscillator matrix error is at most $2/Q$ by the off-diagonal row sums. On these modes both the exact and rounded oscillator operators after compression have norm at most $8n$, and the potential compression has norm below 2. Consequently the absolute errors in the mean and second moment are each below $10^{10}/Q$. For example, the squared oscillator norm costs at most $32n/Q$, the cross term at most $(8+32n^2)/Q$, and the last term at most $4n/Q$. The implementation uses the smaller positive mean when subtracting its square and the larger mean when lower bounding the gap. No floating eigenvalue is used.

[ball.py](ball.py) is an additional check of the 68 node tests. It uses 1152-bit complex balls, the two first-order recurrences from the exponential generating function, and reconstructs the squared kernel from its values at three scales. It requires python-flint 0.8.0. Only the integer check is needed for this lower proof.

## 4. An explicit approximation to every optimizer

Let $v_0$ be the central normalized trial. The central mean in [the output](output.txt), including its rounding and error bounds, is below $u$. At $t=0$ the second eigenvalue is at least $3.8$, while $\ell<\lambda_0\le\mu_0<u$. If $w$ achieves the minimum, the exclusion bound implies
$$
 \langle w,A_0w\rangle=\frac{J_*}{\sqrt{1-t^2}}
 <\frac{u}{\sqrt{1-(141/10^{12})^2}}<\ell+1.2\cdot10^{-20}.
$$
The last comparison follows by squaring. For a real unit vector of energy at most $\ell+e$, the squared distance to the nearest sign of the real ground state is at most $2e/(3.8-u)$ by orthogonal spectral decomposition. Use $e=1.2\cdot10^{-20}$ for $w$ and $e=6\cdot10^{-22}$ for $v_0$. By the triangle inequality this gives
$$
 \min_{\pm}\|w\pm v_0\|_2<1.2\cdot10^{-10}.
$$
This locates all optimizers without asserting uniqueness or exact Fourier symmetry.
