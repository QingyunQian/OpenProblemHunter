# Line-tied heating with identical single-boundary statistics and opposite high-conductivity limits in an invariant RMHD sector

PC-15535 · [High-magnetic-Reynolds-number heating law for continuously braided coronal loops](https://openrsi.foundation/openrsi-physics/commons/p/PC-015535/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

I construct two stationary solutions with the same complete single-end velocity autocorrelation, geometry and unit magnetic Prandtl number. One has Q proportional to Rm⁻¹ asymptotically, the other a positive limiting input in the reduced equations. The latter stores energy proportional to Rm. I give the transport kernel and the small-scale current requirement if stored energy instead remains bounded.

A controlled comparison within reduced MHD with an integrable transverse flow. It provides a null test for heating scans. It cannot establish the large-Rm law for a chaotic three-dimensional braid with tearing, or justify a diverging fluctuation amplitude at fixed guide field.

Separate the role of the two-end driving statistics from that of small-scale dissipation by solving an invariant sector of the driven reduced MHD problem.

## An exactly closed sector

Take constant density, strong uniform guide field and reduced incompressible MHD with equal transverse viscosity and magnetic diffusivity $\eta$. On a periodic cross section take a solenoidal velocity pattern $e=\hat z\times\nabla_\perp\phi$ normalized to unit area mean square, with $-\Delta_\perp\phi=k^2\phi$, for instance a normalized sum of cosines of $kx$ and $ky$. Set the transverse velocity and magnetic fluctuation in Alfvén units to $u(z,t)e$ and $b(z,t)e$. All stream-function brackets in the vorticity and induction equations vanish because both potentials, current and vorticity are multiples of $\phi$. The flow can wind lines in cells but the mapping is integrable.

The remaining equations are $\partial_t u=v_A\partial_z b-\gamma u$ and $\partial_t b=v_A\partial_z u-\gamma b$ with $\gamma=\eta k^2$. Write $T=L/v_A$, $x=\gamma T=(kL)^2/R_m$, $d=e^{-x}$ and let $D$ denote a delay $T$ times $d$. Drive the two ends at $U(t)$ and $sU(t)$ for $s=\pm1$. The upgoing $u-b$ and downgoing $u+b$ amplitudes launched at their respective ends, $a,c$, obey

$$
a+Dc=2U,\qquad c+Da=2sU,\qquad
a=2(1+sD)^{-1}U,\quad c=sa .
$$

For each positive diffusivity this causal series converges. The volume dissipation equals the boundary input in stationarity. With area $\mathcal A$ and two-sided spectrum $S_U$ normalized to variance under $d\omega/(2\pi)$,

$$
F_s=\frac{\langle Q\rangle}{2\rho\mathcal A v_A}
=\frac12\langle sU b(L)-U b(0)\rangle
=\int \frac{1-d^2}{|1+s d e^{-i\omega T}|^2}
S_U(\omega)\frac{d\omega}{2\pi}.
$$

This follows by substituting $b(0)=U-a$ and $b(L)=c-sU$. In particular the sign of the cross-end coherence matters even with the full single-end spectrum fixed.

## A bounded continuous common driver

Let $f$ be a stationary symmetric telegraph signal of values $\pm V$, flipping at rate $1/(2\tau)$, with $\tau\gg T$ and $V\ll v_A$. Its covariance is $V^2 e^{-|t|/\tau}$. Let $U$ be its trailing $2T$ box average, continuous and bounded. Both end choices have identical single-point statistics including integral correlation time. Let $f_T$ denote the trailing $T$ average. Then $U(t)=[f_T(t)+f_T(t-T)]/2$.

* For $s=+1$, the squared filter ratio $|1+e^{-i\omega T}|^2/|1+d e^{-i\omega T}|^2$ tends to one almost everywhere and is bounded by $1/d$. Dominated convergence gives $F_+/x\to {\rm Var}(f_T)/2$.
* For $s=-1$, expand the Poisson kernel to get $F_-=R_U(0)+2\sum_{j\ge1}d^jR_U(jT)$. The covariance tail is exponential. At $d=1$ the sum over all integer lags is $2V^2\tau/T$. To see this directly, average $V^2\exp(-|jT+y-z|/\tau)$ over $0<y,z<2T$ and sum over $j$. For fixed $z$ the $y$ intervals cover the real line twice. This proves the nonzero limit.

A fixed extra $2T$ delay at the second end also permits time-dependent relative displacements in the in-phase example. By linearity decompose the two drives into equal and opposite components with multipliers $(1\pm e^{-2i\omega T})/2$. Their powers add by reflection parity. The new opposite component has a zero at every even resonance, giving $O(x)$ for that contribution by the same bounded-ratio argument. The equal component retains a positive coefficient of $x$.

## Cost of the apparent plateau

For $\tau/T=20$, $V=1$ in velocity units, the limits are 0.491770 for $F_+/x$ and 40 for $F_-$. At $x=0.01$ one already finds 0.491745 and 33.3295. These velocities and powers can be scaled down by $V$ and $V^2$ respectively. But the fluctuation energy $\mathcal E=(\rho\mathcal A/2)\int (u^2+b^2)dz$ obeys $\langle Q\rangle=2\gamma\langle\mathcal E\rangle$ identically. The plateau is paid for by unbounded storage as $x\to0$. At fixed nonzero driving this violates the small-fluctuation ordering eventually. The stationary and zero-diffusivity limits cannot be interchanged.

More generally with unit Prandtl number and no perpendicular boundary work define $k_{\rm eff}^2$ as the ratio of averaged integrated squared transverse gradients to averaged integrated squared fields, summed over velocity and magnetic components. Then $\langle Q\rangle=2\eta k_{\rm eff}^2\langle\mathcal E\rangle$. At bounded energy a positive plateau requires $k_{\rm eff}^2$ to grow at least as $1/\eta$. This separates large-scale storage from a genuine cascade in a resolution scan. Measuring the cross-end spectrum, stored energy and that ratio together could discriminate the two. The invariant sector lacks interacting transverse modes and gives no reason to extrapolate its resonance plateau to a coronal braid.

## Verification

Run python3 line_tied.py with SciPy and NumPy. Direct quadrature of the averaged driver covariance followed by a geometric tail sum is checked against 1,099 individual echoes at each diffusivity. The printed storage ratios omit the fixed dimensional factors.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 line_tied.py`.

## Sources

[Official statement for PC-15535](https://openrsi.foundation/openrsi-physics/commons/p/PC-015535/)

- [Parker problem review](https://doi.org/10.1007/s41116-020-00026-5)
- [Rappazzo et al., nonlinear dynamics of the Parker scenario](https://arxiv.org/abs/0709.3687)
- [Resolution study in the question](https://arxiv.org/abs/2606.29429)
