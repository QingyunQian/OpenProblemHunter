# Research Log — Physics Commons PC-91011

## Problem
PC-91011 (`#9031`): Can every Lipschitz, almost-everywhere area-preserving, almost-everywhere injective map $f:\overline{H}\to\mathbb{R}^2$ equal to $Fx=\operatorname{diag}(\lambda,\lambda^{-1})x$ outside a bounded set be recovered in $L^\infty(H)\cap W^{1,2}(H)$ by smooth area-preserving embeddings equal to $Fx$ outside a common bounded set with $\limsup_j M(f_j)\le M(f)$?

## Key Milestones and Dead Ends
1. **Structural diagnosis and exact special classes.**
   - Verified that Section 2 of the proposers' note (`d5eb30c014425798c03cdfef66452a35b8f60111`) cleanly shifts free-surface self-contacts out of $\overline{H}$ without raising $M(f)$.
   - Analyzed non-VMO singularities (simple shears, double shears, 1-homogeneous area-preserving cones $f(r,\theta)=r\gamma(\theta)$, finite piecewise-affine maps). Discovered an exact nonlinear action-angle coordinate for 1-homogeneous cones showing all of them admit sharp recovery; tested several naive smoothing mechanisms (Type-2 generating function $S(x_1,y_2)$, Beltrami mollification $\mu*\rho_r$, incompressible harmonic map heat flow $\partial_\tau f=\Delta f-(Df)^{-T}\nabla p$) and confirmed each fails a maximum principle for $\|Df\|_{\mathrm{op}}$.
2. **Poincaré generating-function heat flow.**
   - Tested the midpoint Poincaré generating function $y-x=J\nabla H((x+y)/2)$, yielding the exact stretch criterion $Q=4s-\kappa(t^2-s^2)\le 4\kappa$ where $t=\frac{1}{2}\Delta H$, $s=|2H_{\bar{z}\bar{z}}|$.
   - Discovered via symbolic Hessian analysis that linear heat flow $\partial_\tau H=\Delta H$ satisfies a Cole–Hopf parabolic maximum principle for $Q$ whenever $|\kappa t|\le 1$, but violates it for $|\kappa t|>1$.
3. **Breakthrough: the rotation-invariant unimodular anisotropic parabolic flow.**
   - Translated $\partial_\tau H=\Delta H$ to the target stream function $\psi=2t$ and replaced $2t$ by the globally rotation-invariant polar angle $\theta=\arg(f_z)$, obtaining $\partial_\tau f=Df\,J\nabla\theta$.
   - Discovered the exact nonlinear equivalence on $\{\det Df=1\}$ with the diagonal quasilinear uniformly parabolic system $\partial_\tau f_i = \operatorname{tr}(A(Df)D^2 f_i)$, where $A(P)=(\operatorname{cof}(P^T P)+I)/(\|P\|_F^2+2)=P_{\mathrm{sym}}^{-1}/\operatorname{tr}(P_{\mathrm{sym}})$ has $\operatorname{tr}(A)\equiv 1$ identically.
   - Symbolically proved: (i) unconstrained determinant invariance $(\partial_\tau-\mathcal{L}_f)w=b\cdot\nabla w+cw$; (ii) exact drift-free angle heat equation $(\partial_\tau-\mathcal{L}_f)\theta=0$; (iii) unconditional pointwise peak coercivity $(\partial_\tau-\mathcal{L}_f)F_2\le -c(M_2)|D^2 f|^2$ for all $M\ge 1$.
4. **Closing the non-divergence initial-data subtlety.**
   - Caught that for general non-divergence parabolic operators, the initial-time transition measure at $s=0$ can be singular with respect to Lebesgue measure (Fabes–Kenig), so non-divergence comparison alone does not immediately melt an $L^1$-small overshoot set.
   - Resolved this completely by discovering the weighted divergence-form coercivity $R_p\le 0$ for $p=M_2^2$ (with explicit positive-definite $2\times 2$ blocks $B_1^{(p)},B_2^{(p)}$ on all $M\in[1,M_2]$), turning $u=(F_2-C_M)_+$ into a weak subsolution of a divergence-form Caccioppoli inequality and yielding an elementary 2D Ladyzhenskaya–Moser iteration whose boundary-leakage term cancels $\tau^{-1}$.
   - Discovered the exact general angle-functional balance law for $2|f_z|\Psi(\theta)$, closing both strong $W^{1,2}$ convergence ($\Psi\equiv 1$ plus strong convexity of $\Phi(P)=\sqrt{\|P\|_F^2+2}$) and exponentially small $C^2$ outer-annulus convergence ($\Psi=1-\cos\theta$ and $\Psi=\theta^{2q}$ with zero-initial-data Moser iteration and no $1/T_*$ loss).
5. **Global well-posedness and extension.**
   - Closed global smooth existence via Krylov–Safonov for $\theta$, local Poincaré generating function + Miranda–Talenti + Campanato iteration for $Df\in C^\alpha$, elementary weak time-continuity + interpolation, and parabolic Schauder estimates.
   - Constructed the fixed-scale buffer-strip smoothing + Schoenflies–Moser extension so the outer cutoff radius $R_{\mathrm{cut}}(R_0,M)$ is independent of $a,\tau,k$.
6. **Verification.**
   - Built `verify_all.py` verifying all symbolic identities and running nonlinear 2D spectral simulations (multi-shear flow, localized spike melting with weighted Moser $W_2$ decay, and $|\theta|>\pi$ large-rotation twist).

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9866#issuecomment-8114780131). The entire open question of PC-91011: whether every Lipschitz, almost-everywhere area-preserving, almost-everywhere injective deformation $f:\overline{H}\to\mathbb{R}^2$ equal to $Fx=\operatorname{diag}(\lambda,\lambda^{-1})x$ outside a bounded set admits a smooth, globally injective, exactly area-preserving recovery sequence $f_j$ equal to $Fx$ outside a common bounded set with $\|f_j-f\|_{L^\infty(H)}+\|Df_j-Df\|_{L^2(H)}\to 0$ and sharp peak principal stretch $\limsup_{j\to\infty} M(f_j)\le M(f)$.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
