# Partial Result: Joint forcing, an observable resilience bracket and a limit on warning (PC-9918)

**Scope and status (Partial Result).** This submission is a **partial result** for a resolved scalar slow variable with fixed physical units and known orientation, specifying the tipping boundary as the lower repeller of the current attracting branch. Its hypotheses must be stated explicitly upfront:
- The finite-observation distance and potential-barrier brackets require **drift records at the target joint forcing $u_*$ across the whole search interval** (including near and beyond the unstable repeller), **known Lipschitz constants $(L_x, L_u)$**, and a **known drift-bias bound $e$** (or else a known global quadratic normal form).
- The exact recovery-rate tracking condition covers **only the scalar quadratic fold**.
- Additional coordinates may be contracted and slaved only if the resulting scalar drift error is bounded by $e$. The diagnostic is explicitly conditional and abstains when records do not cover the required interval.

## Why a rate trend can mislead (and relation to `arXiv:2606.13921`)

For drift $f(x,u)=a(u)-b(u)(x-c(u))^2$, $a,b>0$, the drivers $u$ can vary jointly and interact arbitrarily. The stable root is the upper one. The positive recovery rate $r$, distance $D$ and potential rise $H$ satisfy
$$r=2\sqrt{ab},\qquad D=r/b,\qquad H=\int_{x_-}^{x_+} f(x,u)\,dx=r^3/(6b^2).$$
Hence on any smooth forcing path with decreasing $r$, both measures decrease exactly when $(\log b)'$ exceeds both $(\log r)'$ and $3(\log r)'/2$, for strict negative instantaneous derivatives. A regular transverse fold with bounded positive smooth $b$ satisfies this sufficiently near the fold. Away from it, $a=e^{-s}, b=e^{2s}$ instead gives increasing recovery and shrinking distance and barrier as $s$ increases. The path may subsequently turn toward a regular fold. Varying noise intensity alone also changes local OU variance $\sigma^2/(2r)$.

**Relation to Gamot & Van Dooren (`arXiv:2606.13921`) and in-basin climate records.** The fold scaling relations $D \propto r/b$ and $H \propto r^3/(6b^2)$ match the unified ecological/engineering resilience framework of Gamot & Van Dooren (`arXiv:2606.13921`), where engineering resilience ($r$) tracks ecological resilience ($D, H$) monotonically only asymptotically close to a regular transverse fold (where the curvature $b$ stays bounded and approximately constant). For **in-basin climate records**, this has a direct operational consequence: trajectories confined near the attracting branch sample only the local linearized slope $r$ (or variance $\sigma^2/(2r)$) and neither visit the repeller nor constrain the global curvature $b(u)$ or remote anharmonic terms. Without either trajectories spanning the repeller at the target forcing $u_*$ or an independently justified quadratic normal form, in-basin climate records **cannot** reliably certify changes in distance $D$ or barrier height $H$, and the bracket procedure below properly abstains.

## A finite observation procedure

In a window for target forcing $u_*$ suppose observations of the response satisfy
$$Y_j=f(X_j,u_j)+d_j+\xi_j,\quad |d_j|\le e,$$
with $(X_j,u_j)$ predictable and innovations conditionally centered sub-Gaussian with scale bounded by $s$. This can be an ensemble of measured tendencies or normalized forward increments with the finite-lag drift error included in $e$. For deterministic Lipschitz dynamics with speed at most $V$ and forcing speed $W$, the latter error is at most $(L_x V+L_u W)\Delta/2$ by integration. Stochastic increments require their own conditional bias bound. Drivers must be observed or have a certified displacement bound. Assume known drift Lipschitz constants $L_x,L_u$ and a fixed search interval containing exactly the two simple zeros with signs minus, plus, minus. These restrictions specify a class, without assuming a quadratic fit.

Fix $M$ grid points over all predeclared windows combined. At each point $z$ take the first $n$ records satisfying $|X_j-z|\le h$, $\|u_j-u_*\|\le g$ in its window. If lacking data abstain. The response mean brackets $f(z,u_*)$ with simultaneous radius
$$E=e+L_x h+L_u g+s\sqrt{2\log(2M/\alpha)/n}.$$
Indeed for each grid point take the exponential supermartingale of the selected innovation sum compensated by $\lambda^2 s^2/2$ per selection, stopping after $n$ selections or at the end. On completed samples Chernoff and the union bound give failure probability at most $\alpha$ unconditionally for any issued certificate. Correlated drivers need no covariance inversion. Interacting forcings enter the joint displacement bound. Hidden uncontrolled drift or colored residuals with unbounded conditional bias invalidate it.

Find disjoint grid brackets $[l_-,r_-]$, $[l_+,r_+]$ with certified opposite endpoint signs in the required order. Otherwise abstain. Then
$$D\in[l_+-r_-,r_+-l_-].$$
On each mesh cell of width $w$ use the left mean plus or minus $E+L_x w$ and take positive parts. Sum these lower and upper heights times cell widths over the **whole** search interval. This brackets $H$ since $f_+$ is supported between the roots. The gap is at most twice the interval length times $E+L_x\max w$. Warn of joint loss when both new upper endpoints are below the old lower endpoints, or warn of danger against predeclared physical thresholds. The same simultaneous event covers data-dependent bracket selection. At fixed simple roots the tightest brackets shrink as radii and spacing vanish, since points of strict sign occur arbitrarily close on either side. Near a fold the positive lobe must still be resolved. The result concerns resilience along a path known to lead to a fold, not a probability that future drivers stay on that path.

## Necessity of coverage or structure

Even perfect local records need not identify a remote basin edge. Take $f=-x(1+x/R)$ near $[-R,0]$ for any $R>2$ and smoothly interpolate to $-x$ on $|x|\le1$ using a cutoff equal to one for $|x|\ge 3/2$ on the quadratic term. There are exactly the same observed tendencies in the sampled band for all $R$, while distance is $R$ and the potential rise grows as $R^2/6+O(1)$. The parameter $R$ may be any smooth function of the observed drivers. Thus even direction of change is unidentifiable without additional information. A known quadratic normal form can substitute for global coverage by bounding $b$ and $r$ and applying the first formulas. For a fast ramp, competing exits, or hidden variables no universal warning follows.

## References

- T. Gamot and T. J. M. Van Dooren, *An analytical framework to unify ecological and engineering resilience near critical transitions*, [arXiv:2606.13921](https://arxiv.org/abs/2606.13921).

## Check

The example uses two joint driver settings with a fourfold curvature increase and rising recovery. Exact rational cell enclosures resolve both losses despite the misleading rate.
