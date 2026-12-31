# PC-11071 · Sharp phase tolerances for collective frequency shifts in the SVEA row

**Partial result.** Partial analytic result conditional on the overlap and the observed pole. No converged disk statistics, moving-basis simulation, or frequency-shift scaling law for disordered samples is claimed.

I withdraw all medians and counts as cavity predictions. Check 2 in the prior version froze the CF basis at the gain center. I reproduce the sensitivity found by the reviewer. The first-row identity is a rearrangement of Türeci et al. (S7). The contribution here is the sharp tolerance, its overlap certificate and a uniform error bound.

## First row and attribution

Use the gain center $k_a>0$, $\gamma=\gamma_\perp>0$, real lasing frequency $k=k_\mu$, $\delta=k-k_a$, and the largest participating constant-flux (CF) component as component 1, with $a_1\ne0$. The CF functions in this row are evaluated at the external frequency $k_\mu$. Put $k_1(k)=q-i\kappa$, $\kappa>0$, $\Delta=q-k_a$, and
$$
B_{1n}=\int_{\rm gain}\frac{(1+d_0)\bar\phi_1^*\phi_n}{\epsilon(1+\sum_\nu\Gamma_\nu|\Psi_\nu|^2)}\,dx,\qquad
A_1=\sum_n B_{1n}a_n,\quad S=A_1/a_1,\quad \sigma=\Im S/\Re S
$$
when the latter ratio exists. Here $\bar\phi$ is the incoming dual, $1+d_0$ the pump profile, and $\Gamma_\nu$ the gain weight. With positive pump $D$ in the convention of Eq. (S3) of [Türeci et al., supporting material, pp. 2 and 4–5](https://arxiv.org/pdf/0805.4497), the slowly varying envelope approximation (SVEA) gives
$$
a_1=D\,\frac{i\gamma}{\gamma-i\delta}\frac{A_1}{2k_a(k-k_1(k))}.
$$
Absorbing $k_a^2$ into the pump only changes its positive scale. With $a_1$ real positive, the ratio $\sigma$ is exactly that of Eq. (S8) and the discussion following it. Inverting the row yields
$$
\frac{D\gamma}{2k_a}S=(\kappa+i(\Delta-\delta))(\gamma-i\delta)=X+iY,
\quad X=\kappa\gamma+(\Delta-\delta)\delta,\quad Y=\gamma\Delta-(\gamma+\kappa)\delta.
$$
For $X\ne0$, $Y=\sigma X$ is Eq. (S7) in cross-multiplied form,
$$\delta[(\gamma+\kappa)-(\delta-\Delta)\sigma]=\gamma(\Delta-\kappa\sigma).$$
For $v=\gamma\Delta/(\gamma+\kappa)$, $r=\delta/\gamma$, this gives
$$\delta-v=-\frac{\sigma\kappa\gamma}{\gamma+\kappa}\frac{1+r^2}{1-\sigma r}.$$
Indeed $(\Delta-\delta)(1-\sigma r)=\kappa(r+\sigma)$ precludes $1-\sigma r=0$. This identity is an algebraic consequence of (S7). I claim no priority for it. The results below concern a sharp allowance for uncertain overlap phase and its uniform small-detuning limit.

## An exact phase interval

Fix the **observed** $(\Delta,\kappa,\gamma)$ for a mode, put $\Delta\ne0$, and let $R=|\delta-v|/|v|$. To study which real detunings are compatible with this scalar row, introduce the comparison function
$$h(z)=\arctan((\Delta-z)/\kappa)-\arctan(z/\gamma).$$
It runs strictly from $\pi$ to $-\pi$ as $z$ increases, since
$$h'(z)=-\frac{\kappa}{\kappa^2+(\Delta-z)^2}-\frac{\gamma}{\gamma^2+z^2}<0.$$
The phase of $S$ is $h(\delta)$, with $h(v)=0$. For any $b>0$ let $z_- = v-b|v|$, $z_+ = v+b|v|$. Then
$$ R\le b\quad\Longleftrightarrow\quad h(z_+)\le\arg S\le h(z_-). $$
This version works on the imaginary axis and in the left half-plane. Tangent alone loses the branch there. At $\Delta=0$ the ratio is undefined, and zero absolute shift holds exactly for positive-real $S$. All comparisons hold pointwise with the actual pole. The derivative is of a scalar comparison function with parameters frozen at those observed values. It does not differentiate or approximate a moving CF pole.

## Optimal symmetric tolerance

Suppose $\Re S>0$, let $0<b\le1$, and set
$$t=\Delta/\kappa,\qquad p=\kappa/(\gamma+\kappa),\qquad
F(u)=1+t^2p\,u[1-(1-p)u],\quad M_b=\max\{F(1-b),F(1+b)\}.$$
Then the largest symmetric guarantee from the SVEA scalar row alone is
$$ |\sigma|\le s_b:=\frac{b|t|}{M_b}\quad\Longrightarrow\quad R\le b. $$
To see this, at $z=uv$ one has $X/(\gamma\kappa)=F(u)$ and $Y/(\gamma\kappa)=t(1-u)$. At either endpoint the imaginary magnitude in these units is $b|t|$. The endpoint $1-b$ has $F\ge1$. An endpoint with nonpositive $F$ lies at least $\pi/2$ away from zero phase and cannot be the closer one. The nearer phase boundary therefore has absolute tangent $s_b$. Its real part is positive. Moving just beyond that boundary gives a real detuning with $R>b$ and $|\sigma|$ arbitrarily close to $s_b$ from above. Choosing the corresponding $S$ from the inverted row realizes it algebraically. Sharpness is over unrestricted real detunings in the scalar equation. It does not supply a positive-frequency disk mode or a solution of the other rows.

In particular collective dominance $R>1$ is excluded by
$$
|\sigma|\le \frac{|\Delta|}{\kappa+2\Delta^2(\kappa-\gamma)_+/(\gamma+\kappa)^2}.
$$
For $\kappa\le\gamma$ the closer boundary is at zero detuning, whereas for $\kappa>\gamma$ it is at twice the conventional pull. For example $\gamma=1,\kappa=3,\Delta=4$ gives threshold $4/7$ instead of $4/3$. A real-part check is essential. For $\gamma=\kappa=\Delta=1$ and $\delta=10$, $X=-89$, $Y=-19$, so $|\sigma|=19/89<1$ yet $R=19$.

### Applying it to overlap data

A directly checkable sufficient condition uses a positive reference $c$ for the diagonal term. Let
$$ e=\frac{|B_{11}-c|+\|B_{1,\ne1}\|_2\|a_{\ne1}\|_2/|a_1|}{c}. $$
The triangle and Cauchy inequalities give $|S-c|\le ce$. For $e<1$ the disk lies in the right half-plane and the tangents from the origin have angles $\pm\arcsin e$. Thus $e\le s_b/\sqrt{1+s_b^2}$ is sufficient. No independence hypothesis enters. If a strict majority of a specified finite active set passes the test mode by mode with nonzero detuning, both central order statistics for an even sample, or the middle value for an odd sample, are at most $b$. This is conditional on the active set and the overlap bounds.

## Uniform near-resonance limit

Consider any sequence of rows with $t\to0$, $t\ne0$, $\Re S>0$, and $|a|=|\sigma/t|\le C$, for some fixed $C>0$. Then
$$\left|R-|a|\right|\le C t^2 L(1+L),\qquad L=1+2C,\qquad t^2 L(1+L)\le 1/2.$$
This is uniform in the positive linewidth ratio $\kappa/\gamma$. Indeed for $|u|\le L$ we have $|F(u)-1|\le t^2L(1+L)$. The equation $1-u=aF(u)$ has opposite signs for its residual at $-L$ and $L$, since $|aF|\le3C/2$. Its root in the interval has $F>0$. Strict monotonicity of the phase gives uniqueness on that branch, so this root equals $\delta/v$. Subtracting $a$ from $1-u$ proves the bound. Consequently when $\sigma/t$ tends to a finite value, the ratio tends to its absolute value, including zero. This identifies what overlap scaling would be needed. It does not establish such scaling in disorder.

## Which shift and which basis?

Here $R$ compares the **exact SVEA residual** with the conventional pull for the same mode. Formula (S9) in the supporting material instead approximates that residual by $-v\sigma/t$. If that approximate definition is used, its ratio is simply $|\sigma/t|$. The uniform bound above controls the difference under its stated hypotheses. Outside SVEA even the phase equation changes. With denominator $k^2-(q-i\kappa)^2$ and $q,k>0$, replace $\Delta-\delta$ in the inverted product by $\Delta-\delta-[(k-q)^2+\kappa^2]/(2q)$, up to a positive prefactor. The SVEA tolerance theorem is not asserted for this law.

## Resolution experiment and withdrawal

I withdraw the former finite-disk medians and active-mode counts as estimates of cavity observables, including the size-30 case. The earlier check 2 uses a single CF basis at $k_a$ and the threshold ancestry index M_zero. This need not be the largest component at the operating pump. Its ratios use those frozen poles. Even perfect convergence of that discretization would leave the difference from a calculation with modes and poles at each $k_\mu$. No such frequency-dependent calculation is claimed in this revision.

[The sensitivity driver](resolution.py) keeps that historical approximation deliberately, so the effect of changing quadrature is isolated. Use seed 11, fill target .20, index 1.2, scatterer radius $.75/k_a$, unit disk, $\gamma=.55$, pump twice each run's first threshold and the old ten-step cap. For $k_aR=10,20$ use respectively 16 and 26 CF states, reference half-windows 6 and 5.2, and base quadratures $32\times98$ and $42\times130$. Multiply both quadrature counts by the factor shown. Counts are outputs of the active-set algorithm. The reported median is over the absolute residual divided by the absolute conventional pull with the solver's $10^{-15}$ denominator floor.

On the [recorded run](resolution.txt), at 10 the SVEA median changes from 0.16320 to 0.08973 on doubling both counts, and the non-SVEA median changes from 0.30775 to 0.49208 on tripling. At 20 doubling changes the active count from six to four. The small row residual in each discretization cannot bound the quadrature error or certify the active set. I draw no inference from the direction of these changes. The phase theorem uses no number obtained from these runs. The finite examples cannot establish which phase budgets occur at large optical size or how often the collective term dominates in a disorder ensemble.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011071/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15264#issuecomment-8241934558) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/b2a907b738a1666e82d9cc463326ff950268c8d9/problems/optics-photonics/PC-011071-leaky-disk-random-laser-shifts) · [Sources and checks](README.md)
