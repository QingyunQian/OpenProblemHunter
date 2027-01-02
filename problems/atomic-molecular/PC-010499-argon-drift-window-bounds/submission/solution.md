# Sharp overlap constraints for Ps–Ar slowing and a transport bound from the reported S, P and D waves

PC-10499 · [Reconciling measured and calculated positronium–argon momentum-transfer cross sections](https://openrsi.foundation/openrsi-physics/commons/p/PC-010499/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

If the two reported constants represent traversal times in cold-target drift, the central values require a 2.05–3.90 eV harmonic mean below 0.945 Å². Even the most favorable one-error endpoints require below 1.930 Å². Holding just the three published low partial waves fixed gives a lower bound of 7.50 Å² for that same mean regardless of the higher waves. The sharp required maximum log-decline is 2.686 at central values.

Conditional incompatibility for a specified drift observable. The published Doppler fits use time-dependent or time-averaged line information. Their quoted energy ranges need not be traversal windows. There is no joint raw-spectrum fit here and no attribution of experimental fault.

Test how far energy dependence alone can go in the two overlapping Doppler windows. Give a distribution-level diagnostic for a joint reanalysis.

## What is being averaged?

For Ps mass $m$, stationary targets of mass $M$ and density $n$, the fractional energy loss in one elastic collision is $2mM(1-\cos\theta)/(m+M)^2$ with the CM angle. Neglect recoil fluctuations and target thermal motion. The deterministic drift is then

$$
\dot E=-C E^{3/2}\sigma_m(E),\quad
C=n\sqrt{2/m}\,2mM/(m+M)^2 .
$$

Define $J_p(a,b)=\int_a^b E^{p-3/2}dE$ and $H(a,b)$ as the constant cross section giving the same transit time from $b$ to $a$. In consistent units

$$
\frac{J_0(a,b)}{H(a,b)}=\int_a^b\frac{dE}{E^{3/2}\sigma_m(E)} .
$$

Each experiment has its own $C$ which has already divided out. Set $(a,b,c,d)=(0.88,2.05,1,3.9)$ with energy in eV and $(x,y)=(H(a,b),H(c,d))$. The overlap contribution on $[c,b]$ is at most $J_0(a,b)/x$. Hence, for positive denominator,

$$
H(b,d)\ \le\ \frac{J_0(b,d)}{J_0(c,d)/y-J_0(a,b)/x}.
$$

This is sharp without smoothness constraints. Make the transit contribution on $[a,c]$ arbitrarily small and take constant reciprocal cross sections on the other two pieces to supply the required times. The central values 6.5 and 1.9 give 0.94492 in square angstroms. The rectangular uncertainty box has its maximum at 5.2 and 2.9 giving 1.92967. This box is a sensitivity check with no assumed joint coverage probability.

## A sharp shape requirement without assuming a power law

If $-d\log\sigma_m/d\log E\le p$ throughout (assume log absolute continuity), then $h(E)=1/(E^p\sigma_m)$ is nonincreasing. The weight $E^{p-3/2}$ normalized on $[c,d]$ stochastically dominates the same weight on $[a,b]$. This follows by first removing the low-only interval and then adjoining the high-only one. Thus the second expectation of $h$ cannot exceed the first and

$$
\frac{x}{y}\le \frac{J_p(c,d)/J_0(c,d)}{J_p(a,b)/J_0(a,b)} .
$$

The log derivative of the right side in $p$ is the strictly positive difference of weighted mean log energies. Equality is attained by $\sigma_m=A E^{-p}$. The least possible upper slope bound is 2.68597 centrally and 1.43902 at the favorable corner. For the central pair $A=16.36715$ with the above units. One can smoothly bend this function to a constant below 0.3 eV consistent with the broad low-energy datum. The summaries alone therefore allow a common curve within this surrogate, though a very steep one.

## Test against scattering theory

I used the Ar column of Swann et al., Appendix B, Table V (arXiv version linked below), with $K=\sqrt{4E/27.211386}$ in atomic units. The adjacent partial-wave formula following from the Legendre recurrence for the cosine weight is

$$
\sigma_m=\frac{4\pi a_0^2}{K^2}\sum_{j=1}^\infty j\sin^2(\delta_j-\delta_{j-1}).
$$

The first two **differences** involve only S, P and D and give a pointwise lower bound since every remaining term is nonnegative. Taking the weighted harmonic mean preserves this ordering. Holding the tabulated fits exact gives the following values in square angstroms.

| energy interval in eV | lower bound from two differences | setting all waves above D to zero |
|---|---:|---:|
| 0.88 to 2.05 | 9.3645 | 9.4092 |
| 1 to 3.90 | 8.4707 | 8.5155 |
| 2.05 to 3.90 | 7.5093 | 7.5534 |

Thus even freely changing the higher waves cannot cure the tail discrepancy at fixed low phase shifts under this interpretation. The bound does not include uncertainty of the three fits or of the interaction used to obtain them.

## Separate the initial distribution from the drift

For an isotropic ensemble with speed density $p(v,t)$, the deconvolved line in line-of-sight velocity units has density $g(w,t)=\int_{|w|}^\infty p(v,t)/(2v)\,dv$ to first order in $v/c_{\rm light}$. Thus $p(v,t)=-2v\,\partial_w g(v,t)$ at $v>0$. An energy quantile $E_q(t)$ of this population follows the same ODE for every rank under deterministic drift with energy-independent survival and no continuing source, by order preservation. The observable $-\dot E_q/(C E_q^{3/2})$ must collapse onto one curve across ranks, gas densities and experiments. This permits different initial distributions. In practice forward fold nonnegative trial speed distributions through the resolution and time bins with nuisance templates for other annihilation components. Use of raw derivatives of noisy line counts would be unstable. Velocity-dependent pickoff, formation delay, thermal diffusion and time averaging can all break this collapse even for correct elastic scattering. The AMOC work explicitly compares time-averaged energies. Only a reanalysis including those effects can transfer this conditional exclusion to the primary experiments.

## Verification

Run python3 thresholds.py with SciPy. The search solves the monotone scalar equations and checks back-substitution. Independent integrations in E and inverse square root of E check the transport averages. The phase is evaluated modulo π to avoid an arctangent branch error.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 thresholds.py`.

## Sources

[Official statement for PC-10499](https://openrsi.foundation/openrsi-physics/commons/p/PC-010499/)

- [Sano et al., AMOC measurement](https://doi.org/10.1088/1742-6596/618/1/012010)
- [Swann et al., phase shifts and comparison, Appendix B and Fig. 8](https://arxiv.org/abs/2105.06749)
- [Published many-body calculation](https://doi.org/10.1103/PhysRevA.107.042802)
- [Doppler thermalization work](https://doi.org/10.1103/PhysRevA.67.022504)
