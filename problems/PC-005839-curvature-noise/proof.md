# A vacuum-calibrated curvature test for opposite coherent branches

## Specify the quantity to be predicted

On a stable semiclassical background fix the renormalization, boundary conditions and the retarded inverse R of the linearized metric equation including mean response. For a real spacetime-smeared gauge-invariant linear metric observable F the induced fluctuation is $T(H)-\langle T(H)\rangle$ with $H=8\pi G R^*F$. Use smooth compact samples or pullbacks for which this smearing exists by a limit in the noise norm. The connected symmetrized stress two-point distribution N gives variance $V=N(H,H)$. This is the actual covariance of the smeared Wick stress, with cross contractions retained. Finite local c-number curvature counterterms drop out at fixed background. Require a Hadamard two-point function and existence of the relevant higher moments. Separately budget intrinsic gravitational fluctuations, homogeneous solutions and nonlinear errors. The claim concerns induced fluctuations in this linear regime.

Choose a physical error tolerance $\Delta>0$ before evaluating the state. For instance take an absolute noise floor plus a specified fraction of the mean signal relative to a reference. The RMS criterion is $V\le\Delta^2$. For error probability at most p use the sufficient condition $V\le p\Delta^2$ by the spectral Chebyshev bound. For several readouts test linear combinations against a tolerance covariance, or allocate failure probabilities for separate readings. Incompatible readouts need no simultaneous classical distribution. Specify detector worldlines, tetrads and widths geometrically. These contractions are covariant and include vacuum noise even at zero mean.

## Minkowski test

In four dimensions consider the leading weak-gravity Einstein equation with a massless minimally coupled field. Measure the linearized Einstein tensor along a fixed null vector $l=(1,0,0,1)$ in the detector frame, averaged with f. This curvature is gauge invariant about flat space and its induced part is $8\pi G Q$, where $Q=\int f\,{:}(D\phi)^2{:}$, $D=l\cdot\partial$. Use $\hbar=c=1$. For a normalized four-coordinate Gaussian with standard deviation L in that frame the vacuum variance of Q is
$$2\int d\Pi_k d\Pi_p\,(l\cdot k)^2(l\cdot p)^2
  e^{-L^2[(k^0+p^0)^2+|\mathbf k+\mathbf p|^2]},\quad
d\Pi_k={d^3k\over(2\pi)^3 2|\mathbf k|}.$$
Wick contraction gives the factor two. This is strictly positive, scales as $L^{-8}$ and is at most $1/(18\pi^4 L^8)$ by keeping only $(k^0)^2+(p^0)^2$ in the exponential and integrating the angles. In particular the vacuum passes an absolute curvature RMS tolerance $\Delta$ for $8\pi G/(\sqrt{18}\pi^2L^4)\le\Delta$. A relative-to-mean ratio is undefined here.

## Actual cat-state fluctuations

On a stationary background with a Gaussian reference vacuum, take any real smeared Wick quadratic Q (including H above, with constant removed). Write the shift by a classical solution u as $Q+L_u+C_u$, linear and scalar parts respectively. Define $B_u=\langle L_u^2\rangle_0$, bilinear without complex conjugating u. For the normalized superposition proportional to $a|z\rangle+b|-z\rangle$ put
$$r={2\operatorname{Re}(\bar a b)e^{-2\|z\|^2}\over |a|^2+|b|^2},\qquad u=z_++\bar z_+,\qquad w=\bar z_+-z_+,$$
where $z_+$ is the positive frequency solution. Exclude a zero norm. Wick's theorem, or shifting creation and annihilation operators separately between the two coherent vectors, gives
$$\langle Q\rangle={C_u+r C_w\over1+r},\qquad
\mathrm{Var}(Q)=V_0+{B_u+r B_w\over1+r}
 +{r(C_u-C_w)^2\over(1+r)^2}.$$
Indeed the normalized transition second moment is $V_0+B_w+C_w^2$ since odd vacuum moments vanish. Both opposite orientations agree because everything is even. In the last term alone one recognizes the fully normal-ordered central second moment. It is not a variance of a physical self-adjoint readout by itself.

For the relative-phase family in Theorem 2 of Ahmed, Lima and Martín-Martínez, $r=0$ exactly. All even observable statistics then agree with a coherent branch. In particular the two missing terms $V_0+B_u$ survive. For a fixed packet scaled by A the small-overlap family differs from this by $O((A^2+A^4)e^{-2A^2\|z\|^2})$ in variance for large A. With a positive curvature sample seeing the packet, the signal scales as $A^2$, the RMS error grows at most linearly and fractional RMS falls as $1/A$. This is a useful mean-field window only while the background expansion remains valid.

For a contrasting measurement use a smooth finite-energy wave packet with real solution u odd under spacetime inversion, and real odd difference sample f made of opposite smooth bumps around $x_*$ and $-x_*$. Then $C_u=\int f(Du)^2=0$. Put the bumps where $Du$ is nonzero. The linear noise is
$$B_u=4\int d\Pi_k(l\cdot k)^2|\widehat{f Du}(k)|^2>0.$$
Indeed choose a future null k with $l\cdot k\ne0$ and $\sin(k\cdot x_*)\ne0$. For narrow unit bumps the transform approaches a nonzero multiple of that sine, and continuity gives positive mass on the shell. In the phase family choose a tolerance strictly between the vacuum and cat RMS values for this same detector. The vacuum passes and the cat fails, even though all the cited fully normal-ordered central moments vanish. This separation also holds for sufficiently small overlap at fixed shape where the induced linear approximation is accurate, for example by taking the gravitational coupling weak at fixed finite A. Thus the published small moments alone do not certify gravitational reliability. The answer depends on the specified observable and scale.
