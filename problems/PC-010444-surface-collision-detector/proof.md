# A surface collision detector with a controlled absorbing limit

Use a clocked array of fresh detector cells. The small parameters are the time bin $\Delta$ and detector depth $\epsilon$. The first limit is $\Delta\downarrow0$ at fixed geometry. Then take $\epsilon\downarrow0$. All convergence statements below refer to the joint law, including surface position, for each fixed initial state. I specify the long-record limit separately to avoid assuming uniform absorption on unbounded domains.

## Microscopic Hamiltonian and record

Use a Neumann wall behind a sensitive layer in the free particle model. Put $a=\hbar/(2m)$ and $H_0=-\hbar a\Delta_N$. On the surface let $P$ be restriction to a compact patch (use the full boundary in the bounded smooth case). In inward normal coordinates with volume Jacobian $J$ define
$$
(B_\epsilon u)(y)=\mathbf1_P(y)\epsilon^{-1}\int_0^\epsilon
\sqrt{J(y,s)}u(y-s n(y))\,ds .
$$
Choose depth below the collar radius on this patch. Thus $B_\epsilon:L^2(\Omega)\to L^2(\partial\Omega)$ has norm at most $\epsilon^{-1/2}$. Each cell has a ready state and a one-excitation surface pointer with position PVM. On the one-excitation sector (mobile particle with ready cell, or absorbed particle with excited cell) the Hamiltonian is the following two pulses per bin:

* First half, $2H_0\oplus0$.
* Second half, the bounded self-adjoint exchange
$$
\frac{2\hbar\sqrt{\gamma}}{\sqrt\Delta}
\begin{pmatrix}0&B_\epsilon^*\\ B_\epsilon&0\end{pmatrix}.
$$

Use independent cells, isolating the old one at the end of the bin. Record the first excited cell and its surface coordinate. Different bins are orthogonal records and the vacuum cannot excite a later cell. Reading out immediately or at the end gives the same probabilities. These are local normal-column couplings, with no imaginary potential inserted into the Hamiltonian. Energies of the two sectors are in the resonant rotating frame.

## Taking the clock limit

Write $F=e^{-i\Delta H_0/\hbar}$ and $C=B_\epsilon^*B_\epsilon$. The exact no-click step is $K=\cos(\sqrt{\gamma\Delta C})F$. The excited amplitude is
$$
-i\sqrt{\gamma\Delta}\, B_\epsilon\operatorname{sinc}(\sqrt{\gamma\Delta C})F.
$$
The two squared norms sum to the input squared norm. By the contraction product formula (differentiate on the Neumann domain, with bounded perturbation), $K^{\lfloor t/\Delta\rfloor}$ converges strongly uniformly on compact times to the semigroup with generator
$$
G_\epsilon=-iH_0/\hbar-\gamma C/2.
$$
On bin $j$ divide its excited amplitude on $K^{j-1}u$ by $\sqrt\Delta$ and regard it as constant over that bin. Strong continuity and boundedness at fixed depth give convergence in space-time $L^2$ on finite horizons to $-i\sqrt\gamma B_\epsilon e^{tG_\epsilon}u$. This corresponds to reporting a uniform random time within a click bin. Reporting bin ends instead gives the same weak time limit.

## Taking the layer limit

Write $B=\mathbf1_P\operatorname{Tr}_{\partial\Omega}$. On this compact patch $\|B_\epsilon-B\|_{H^1\to L^2}=O(\sqrt\epsilon)$ by the fundamental theorem in the normal coordinate and the smooth Jacobian. For $\lambda>0$ the resolvent of $G_\epsilon$ has form
$$
\lambda\langle v,u\rangle+i a\langle\nabla v,\nabla u\rangle+
(\gamma/2)\langle B_\epsilon v,B_\epsilon u\rangle.
$$
Rotation by $e^{-i\pi/4}$ makes its real part coercive on $H^1$. The same holds for $B$. Thus resolvents converge from $L^2$ to $H^1$ in norm by subtracting the two weak equations. The associated generators are maximal dissipative by the real part and surjectivity. Contraction semigroup convergence follows by Trotter–Kato. Integration by parts on the covered surface gives
$$
ia\,\partial_n u+(\gamma/2)u=0,\qquad
\partial_n u=i\kappa u,\qquad \boxed{\kappa=\gamma/(2a)=m\gamma/\hbar}.
$$
The rest retains the Neumann condition. In particular a second-half exchange coefficient $g_\Delta$ multiplying this normalized averaging matrix gives $\gamma=\lim g_\Delta^2\Delta/(4\hbar^2)$.

Here is why semigroup convergence also gives surface records. For initial data $u_\epsilon=(\lambda-G_\epsilon)^{-1}f$ commute the resolvent through the semigroup. The preceding estimates then give convergence of $B_\epsilon e^{tG_\epsilon}u_\epsilon$ on compact times. Extend to all initial data by density of the limiting resolvent range and the identity
$$
\gamma\int_0^T\|B_\epsilon e^{tG_\epsilon}u\|^2dt
=\|u\|^2-\|e^{TG_\epsilon}u\|^2 ,
$$
also valid with the limiting trace by differentiation on the generator domain and completion. In particular the trace for general initial data means this space-time extension. Squared moduli converge in $L^1$ by Cauchy–Schwarz.

For a noncompact smooth boundary, exhaust by compact patches after the two limits. The full form domain is $H^1(\Omega)$ with square-integrable trace, complete in the sum norm by local trace continuity. The same rotation is coercive there. Patch resolvents are bounded in $H^1$ and their zero-extended output traces bounded in $L^2$ by the rotated identity. Any weak limit of the output is the full trace of the weak solution limit by testing on compact patches. Testing the variational equations on the full form domain identifies this limit uniquely. Equality of the limiting rotated norms with the norm of the full solution upgrades both convergences to strong ones. Trotter–Kato and the preceding resolvent-data argument apply again, using the uniform bounds on the output resolvents.

## Final law and length of recording

Consequently the joint density is $\gamma|\operatorname{Tr}\psi_t(y)|^2=\hbar\kappa|\operatorname{Tr}\psi_t(y)|^2/m$. Run the array up to horizon $T$ and count survival as no recorded click. After the preceding limits let $T\to\infty$. The discarded click mass equals $\|\psi_T\|^2-\lim_{t\to\infty}\|\psi_t\|^2$, which tends to zero. This gives total variation convergence with the stated no-click atom for the randomized-bin readout, also along diagonal choices making the finite-horizon errors vanish. No interchange of infinite observation time with finite detector parameters is needed.

The model uses driven fresh cells and a reflecting backing, not a proof of universality for passive materials. The script checks the single-channel collision scaling with rigorous elementary cosine and exponential bounds.
