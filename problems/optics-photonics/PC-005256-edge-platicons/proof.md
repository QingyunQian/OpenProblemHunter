# Stable edge platicons in a Kerr strip with a shifted pump resonance

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## PC-005256 • An existence and stability regime

We construct stationary flat-topped temporal pulses on the edge of a two-dimensional topological Kerr lattice with a continuous-wave pump. A pump resonance shift produces a term proportional to the temporal mean in a real amplitude equation. We compute its stability threshold for a two-front pulse. Coupling to the rest of the lattice locks relative translations of the pulses. For longitudinal lattice wavenumber $k$ the relative timing perturbation has leading damping rate $\epsilon^2J^2(1-\cos k)^2/2$.

This result concerns a specified mean-field coupled-mode array near the optical bistability cusp. The temporal Fourier cutoff can be arbitrarily large and finite, chosen before the small parameter. Pulse **shape** approaches two plateaux, while physical contrast is small near the cusp. We make no claim of a general breather classification or of spontaneous initiation without a resonance shift.

## 1. Model and theorem

Let $x$ be periodic on $M\ge3$ cells along the edge, with open rows $1\le y\le W$, $W\ge2$. Each cell has two rings, A and B. Use the following cyclic permutation of the Pauli axes in the Qi–Wu–Zhang Bloch Hamiltonian,

$$
 H(k,l)=\sin k\,\sigma_z+\sin l\,\sigma_x+
       (-1+\cos k+\cos l)\sigma_y .
$$

Open the strip by deleting hoppings beyond its rows. The bulk $d$-vector has no zero and its normalization has degree of magnitude one, since the positive $y$ axis has the single regular preimage $(0,0)$. In real space $K=-iH$ is real skew-symmetric. At fixed $k$ its diagonal blocks on A and B are $-i\sin k$ and $i\sin k$. The A-row off-diagonal action is $(1-\cos k)B_y-B_{y+1}$ and the B-row action is its negative adjoint on A. At $k=0$, the A rings on row $W$ therefore carry an exact boundary state constant in $x$, supported nowhere else. Denote this unnormalized vector by $e$. The half-strip continuation has amplitudes proportional to $(1-\cos k)^{W-y}$ on A when $|1-\cos k|<1$ and energy $\sin k$.

Let $P_N$ project fast time $\tau\in\mathbb R/2\pi\mathbb Z$ onto modes $|j|\le N$, and $P_0$ be the normalized temporal mean at each ring. The cubic is evaluated by exact Fourier convolution followed by projection. With unit loss and unit Kerr coefficient use

$$
 \dot E=-(1+i\sqrt3)E+iP_N(|E|^2E)
 -i\epsilon^2\sqrt3(1+D\partial_\tau^2-\kappa P_0)E
 +\epsilon J K E+F e ,
 \tag{1}
$$

$$
 A=\sqrt{2/\sqrt3},\qquad s=\sqrt{\sqrt3/4},\qquad
 F=A(1+i/\sqrt3)+i\epsilon^2\sqrt3(1-\kappa)A+2s\epsilon^3 f .
$$

Here $D>0$ corresponds to the normal dispersion sign, $\kappa$ tunes the shifted pump mode, $f$ is a real variation in the drive, and $J\ne0$ is fixed. The overall optical phase is arbitrary. Equation (1) explicitly fixes the detuning, dispersion, drive and hopping scaling.

For a desired normalized plateau amplitude $0<a<1$, put
$$
 D(a)=\left[\frac{2}{\pi}\int_0^{\pi/2}
 \frac{d\phi}{\sqrt{1-a^2(1+\sin^2\phi)/2}}\right]^{-2}.
 \tag{2}
$$

Let $u$ be the $2\pi$-periodic solution with maximum $a$ of $D(a)u''+u-u^3=0$, centered at a maximum. Define

$$
 \kappa_c(a)=\frac{(1-a^2)^2}{1-\langle u^2\rangle},\qquad
 \langle v\rangle=\frac{1}{2\pi}\int_0^{2\pi}v\,d\tau .
 \tag{3}
$$

**Theorem.** Fix the strip, $J$, $a$, and $\kappa>\kappa_c(a)$. For all sufficiently large fixed $N$, then all sufficiently small $\epsilon>0$, (1) at $f=0$, $D=D(a)$ has a stationary, orbitally asymptotically stable edge pulse. The only neutral direction is common translation in $\tau$. Its physical intensity on every pumped ring is
$$
 A^2+2As\epsilon u_N(\tau)+O(\epsilon^2),\qquad u_N\longrightarrow u\ \text{in }H^2.
$$
Every other ring is dark in this solution. The stable branch persists for small changes of $D$ and $f$. For $0\le\kappa<\kappa_c(a)$ the corresponding stationary branch at $f=0$ is unstable. Threshold equality requires higher-order analysis.

## 2. Exact edge subspace and reduction at the cusp

Since $Ke=0$ and $e$ has entries zero or one, $E=eE_*(\tau)$ is an invariant subspace, including the Kerr term. In this subspace set
$$
 E_*=A+(p+v)+i\sqrt3(p-v)
$$
with real $p,v$. At $\epsilon=0$ the linear rates are 0 on $p$ and $-2$ on $v$. To check this, write the deviations as $(x,w)=(\operatorname{Re}(E_*-A),\operatorname{Im}(E_*-A)/\sqrt3)$. The local linear matrix is $\left(\begin{smallmatrix}-1&1\\1&-1\end{smallmatrix}\right)$. The quadratic terms in $(x,w)$ are $\sqrt3 A(-2xw,x^2+w^2)$ and the cubics are $(-3w,x)(x^2+3w^2)/\sqrt3$, with projection understood.

In particular the quadratic in $\dot p$ is $2\sqrt3 A P_N(v^2)$, and at $v=0$ the cubic there is $-4P_N(p^3)/\sqrt3$. The order-$\epsilon^2$ pump offset cancels the constant detuning term. On the deviations the perturbation projects into $\dot p$ as $\epsilon^2(1+D\partial_\tau^2-\kappa P_0)(p-2v)$.

The stationary $v$ equation has an invertible derivative $-2I$ at the cusp. Solving it at $p=\epsilon s U$ gives $v=O(\epsilon^2)$ smoothly for bounded $U$. Dividing the stationary $p$ equation by $\epsilon^3s$ gives the zero set of

$$
 D U''+U-P_N(U^3)-\kappa\langle U\rangle+f+O(\epsilon).
 \tag{4}
$$

The remainder is small in $C^1$ on bounded sets of this fixed finite-dimensional space. The same leading expression is the slow flow in time $\epsilon^2 t$ by center-manifold reduction. In particular the leading dynamics is the negative gradient of the energy with density $D(U')^2/2-U^2/2+U^4/4-fU$ plus the global term $\kappa\langle U\rangle^2/2$, using normalized integration. A periodic change of pulse shape cannot occur in this leading gradient equation. We check below that the constructed stable branch also has no Hopf instability at small $\epsilon$ with the stated strict margins.

## 3. Front profile and exact scalar threshold

First remove the Fourier cutoff in (4) at $\epsilon=f=0$. The first integral
$$
 D(u')^2=a^2-a^4/2-u^2+u^4/2
$$
gives (2) by substituting $u=a\sin\phi$ along a quarter period. The solution has $u(\tau+\pi)=-u(\tau)$ and zero mean. As $a\uparrow1$ the integral diverges and $D(a)\downarrow0$. For each fixed $\delta>0$, the time spent with $|u|\le1-\delta$ is $O_\delta(\sqrt D)$ by the first integral. Thus the waveform consists of two plateaux joined by two narrowing transition layers.

Let $\mathcal H=-D\partial_\tau^2-1+3u^2$. This operator has exactly one negative eigenvalue and a simple translation kernel. To see this, temporarily place the origin at the upward zero crossing. On $(0,\pi)$ the solution is positive. The odd sector is Dirichlet and its principal eigenvalue is positive by testing the positive ground eigenfunction against $\mathcal H u=2u^3$. In the even Neumann sector $u'$ has exactly one interior zero and eigenvalue zero. Sturm oscillation thus gives precisely one lower eigenvalue.

The negative direction is controlled by the mean. Directly from the first integral,
$$
 \mathcal H(1-u^2)=-(1-a^2)^2.
$$
On the orthogonal complement of $u'$ put $z=\mathcal H^{-1}1$. Then $\langle z\rangle=-1/\kappa_c<0$. The mean-zero subspace there is $\mathcal H$-orthogonal to $z$ and strictly positive for $\mathcal H$, by its index one and invertibility on this complement. Adding $\kappa P_0$ leaves this positive subspace unchanged and changes the quadratic form on $z$ to $\langle z\rangle+\kappa\langle z\rangle^2$. This proves (3), including the instability on the other side. A useful sufficient choice is $\kappa=1$, since $\kappa_c\le1-a^2$.

For completeness the passage to large finite $N$ can be made on the even subspace after recentering at the maximum. The translation kernel is then odd. At either strict side of the threshold the even Hessian is invertible. Its Fourier compressions have uniformly bounded inverse from $L^2$ to $H^2$ for large $N$. Otherwise normalized approximate null vectors have a strongly $L^2$-converging subsequence by the elliptic estimate
$\|v\|_{H^2}\le C(\|P_N(\mathcal H+\kappa P_0)v\|_2+\|v\|_2)$
on the truncated spaces. Testing against finite Fourier polynomials would give a nonzero even null vector. Since $P_Nu\to u$ in $H^2$, the projected residual tends to zero and the cubic derivative is uniformly locally Lipschitz from $H^2$ to $L^2$. The inverse function argument gives $u_N$ as claimed. The same compactness argument bounds the number of small or negative eigenvalues by that of the limiting Hessian, with the reverse count by projecting its eigenfunctions. Translation invariance supplies the exact zero at $u_N$. Applying the finite-dimensional implicit function theorem in the even sector of (4) now gives the full stationary branch. Small variations of $f,D$ preserve the strict margins.

## 4. Full-array stability and the timing mode

It remains to test perturbations outside the exact edge subspace. Complexify the real $(x,w)$ system and Fourier transform in the lattice coordinate along the edge. At $\epsilon=0$ the unpumped blocks have matrix
$$
 B_0=\begin{pmatrix}-1&3\\-1&-1\end{pmatrix},
$$
so their eigenvalues have real part $-1$. The pumped stable coordinate has rate $-2$. For fixed cutoff and strip all these fast eigenvalues stay strictly in the left half-plane.

On the pumped row the diagonal hopping contributes $-i\epsilon J\sin k$ times the identity on both real components after the lattice transform. Its only link to an unpumped row has the coefficient $\epsilon J(1-\cos k)$ and the reverse link has opposite sign. For a slow eigenvalue $\lambda=O(\epsilon)$, eliminating the unpumped rows adds to the pumped block
$$
 -\epsilon^2 J^2(1-\cos k)^2(-B_0)^{-1}+O(\epsilon^3).
$$
This follows by the resolvent expansion at $\lambda=0$, with all other unpumped couplings $O(\epsilon)$. The center vector is $(1,1)^T$ and its left coordinate is $(1,1)/2$. The inverse maps the center vector to $(1,0)^T$, giving the factor $1/2$.

In the pumped block the center-to-fast derivative is $O(\epsilon)$ while the fast-to-center derivative is $O(\epsilon^2)$ by the missing $pv$ quadratic in $\dot p$. Eliminating that fast variable therefore has no further term at order $\epsilon^2$. Writing $\mu_j$ for the eigenvalues of the projected slow linearization $P_N(D\partial_\tau^2+1-3u_N^2)-\kappa P_0$, we obtain
$$
 \lambda_{j,k}=-i\epsilon J\sin k+
 \epsilon^2\left[\mu_j-\tfrac12 J^2(1-\cos k)^2\right]+o(\epsilon^2).
 \tag{5}
$$
Indeed after subtracting the imaginary scalar and rescaling, the finite Schur complement converges to the indicated symmetric slow matrix, including at repeated eigenvalues. At $k=0$ the common translation has exact eigenvalue zero. For the stable branch all other real parts are strictly negative since the lattice wavenumber set is finite. This gives nonlinear orbital asymptotic stability by normal attraction of the translation circle. Below threshold the $k=0$ positive eigenvalue persists. Equation (5) also explains why a moving side perturbation is not evidence of breathing. Its imaginary frequency accompanies a negative real part. At zero coupling the relative translations are neutral. Nonzero coupling removes that degeneracy.

For illustration, at $a=0.99$ the quadrature of (2) gives $D\simeq0.1372242$ and $\kappa_c\simeq0.0011871$. These values describe the limiting slow equation. Finite-cutoff and finite-$\epsilon$ corrections are controlled qualitatively by the strict-margin arguments. The proof takes no joint large-bandwidth, large-array and weak-coupling limit.
