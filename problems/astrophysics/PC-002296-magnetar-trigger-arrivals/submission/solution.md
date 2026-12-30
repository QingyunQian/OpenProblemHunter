# PC-2296 · A two-hemisphere trigger model for short rise and long giant-flare duration

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Duration discrepancy between magnetar giant-flare spikes and relativistic magnetospheric reconnection](https://openrsi.foundation/openrsi-physics/commons/p/PC-002296/)

**Full solution**

In an explicit preloaded-magnetosphere model a spread in field-line travel times sets the spike width, a small prompt rupture sets the rise, and each packet dissipates in 10 ms. For $10^{45}$ erg the calculated bolometric $T_{90}$ is 0.367 s with a 0.20 ms rise. Removing the travel-time spread gives 0.0294 s.

This is an existence solution to the question as posed in a model. It predicts a prompt maximum and broad shoulder, and does not uniquely identify the engine of any individual event. It requires effective mass loading of core waves, selective triggering, and a clean outflow.

## A closed model with two energy accounts

Use flat-space effective times and fields. All energies refer to the spike, with unit beaming correction. Assume the reservoir is a metastable external twist. The first rupture both releases a fraction $f=0.08$ of the radiated energy and launches a disturbance across the northern boundary by fast magnetospheric communication. The delayed power taps **other stored external energy**. In particular it does not require transmission of $10^{45}$ erg through the crust on a millisecond clock. This matters in view of the impedance objection in Link's work.

Idealize the normal, mass-loaded core by a sphere of radius $R=11$ km, uniform participating density $5\,10^{14}$ g cm$^{-3}$ and parallel field $B=4.5\,10^{14}$ G closing through a current-carrying envelope. Set $u=|\cos\theta|$ at the surface. Independent transverse packets obey $\xi_{tt}=v_A^2\xi_{zz}$ along the field, $v_A=B/\sqrt{4\pi\rho}$. An incoming front at the northern endpoints arrives at the southern ones after

$$d(u)=Tu,\qquad T=2R/v_A=0.38753\ {\rm s}.$$

This is a characteristic solution on chords of length $2Ru$. Use first arrivals only. A southern patch unlocks its stored twist once, when the interior transverse traction of the chosen sign exceeds a threshold. Assume the patches are stable to the earlier external flash, with no rapid sympathetic avalanche. A thin crust communicates the disturbance to the footpoints. A common additional latency simply shifts the delayed branch, e.g. 1 km at $10^8$ cm/s gives 1 ms per crossing. The benchmark neglects these small fixed delays and lateral coupling. Even adding 2 ms to the delayed times can move each fluence quantile by at most 2 ms by pointwise coupling.

The boundary pulse can be energetically small. A transverse speed $10^5$ cm/s for $0.5$ ms has $\delta B/B=0.0176$ and incident traction on the spherical boundary $u\rho v_A\delta v$. Use an effective threshold $5.68\,10^{24}$ dyn/cm$^2$ on this incident traction, equivalently a cutoff $u_0\simeq0.02$, with transmission at the far boundary absorbed into the threshold. The energy in the injected traveling packet over a projected disk is bounded by $\pi R^2\rho v_A\delta v^2\Delta t=5.40\,10^{40}$ erg. At an assumed one percent inward coupling, preparation costs $5.40\,10^{42}$ erg. This efficiency and trigger sensitivity are model inputs. For the lowest energy events the required trigger can also be scaled down with the threshold.

For comparison an exterior dipole of polar strength $B_p=1.5\,10^{15}$ G and surface radius $R_*=12$ km has energy $B_p^2R_*^3/12$ by integrating $B^2/8\pi$. Use this as the energy scale, allowing different internal and external fields supported by crustal currents. With 12 percent free energy relative to this scale, the budget is $3.89\,10^{46}$ erg. Even after the above preparation cost, a radiative efficiency of 0.4 permits $1.55\,10^{46}$ erg. Smaller participating fractions give the lower end of the range. The crust gates the release and does not need to supply this luminosity by contemporary mechanical work.

## Light curve

Assume equal unlockable energy per active area element, $dA=2\pi R^2du$, and redistribution by outgoing electromagnetic disturbances into a common emitting region, so a fixed observer can see all arrival groups. This last assumption matters for relativistic beaming. Define the normalized activation measure and local dissipation response

$$G=f\delta_0+(1-f)\frac{\mathbf1_{[Tu_0,T]}}{T(1-u_0)},\qquad
K(t)=\mathbf1_{t\ge0}e^{-t/\tau}/\tau,\qquad \tau=10\ {\rm ms}.$$

Each activated reservoir loses remaining energy at rate $1/\tau$. Before radiative smoothing, $L/E_\gamma=G*K$. The second term is proportional to $F_K(t-Tu_0)-F_K(t-T)$ with $F_K$ the exponential CDF. This gives a broad shoulder, whose approximate level relative to the prompt maximum is $(1-f)\tau/[fT(1-u_0)]\simeq0.30$. The pulse need not consist of visually resolved microbursts. As a geometry check the code also weights the delayed area by $u$ (uniform energy per projected area).

## Expansion and photon escape

Use a low-baryon pair wind with effective blackbody launch radius $R_0=20$ km. Estimate $T_0=(L/4\pi R_0^2\sigma_{\rm SB})^{1/4}$, $\Gamma=r/R_0$ and $T'=T_0/\Gamma$ to pair transparency near $kT'=18$ keV. This is the accelerating pure-fireball approximation of Nakar et al., neglecting order-unity pair thermodynamic and color corrections. For $10^{45}$ erg in 0.30 s the resulting $kT_0$ is 90 keV, $\Gamma_\pm=4.98$ and $R_\pm\simeq10^7$ cm. At the calculated peak these become 111 keV, 6.18 and $1.24\,10^7$ cm. A boosted color scale of order $kT_0$ gives a hard spike.

Deep inside, a comoving causal layer of width $\ell'\sim r/\Gamma$ has random-walk escape time $\sim\tau_{\rm opt}\ell'/c$ at large optical depth, much longer than its expansion time $\ell'/c$. Photons advect and the density of pairs collapses. At transparency the escape time is of order $R_0/c=67$ microseconds comoving and is shortened for a forward observer. A static initial diffusion time would use the wrong density throughout. Integrating $(1/\beta-1)dr/c$ along the accelerating trajectory gives an arrival delay

$$\frac{R_0}{c}(\sqrt{\Gamma_\pm^2-1}-\Gamma_\pm+1)<R_0/c.$$

The angular scale $R_\pm/(2c\Gamma_\pm^2)$ is about 7 microseconds at the reference luminosity. Even a single 10 ms ejection of the full energy with $L=10^{47}$ erg/s gives $R_\pm/c<0.8$ ms. The conclusion requires that baryonic electrons do not maintain a distant photosphere. For example at $\Gamma=5$, an angular delay of 0.3 s would require $R_{\rm ph}\sim4.5\,10^{11}$ cm. A trapped closed-field tail is excluded from the wind.

Represent short launch synchronization, light travel and escape by a unit-area box $H$ of width 0.25 ms (a few light crossings), and take $L=E_\gamma G*K*H$. This is an explicit effective transfer law. Its detailed shape affects the rise, and its width can change any arrival quantile by at most that width compared with zero smoothing. Near launch the magnetic field can confine plasma, so the outflow presumes an opened channel.

## Quantitative tests and failure conditions

The verifier discretizes the normalized convolutions, checks the total fluence, and repeats at 2 and 0.5 microsecond spacing. For the reference history the 5 and 95 percent times are 0.00979 and 0.37701 s. Their difference changes by less than a microsecond under refinement. The first 10 to 90 percent peak rise takes 0.20 ms. Peak luminosity is $7.90\,10^{45}$ erg/s for the benchmark. Removing the prompt fraction stretches the rise to 22 ms. Instantaneous simultaneous unlocking gives $T_{90}\simeq\tau\ln19=29.44$ ms. Varying $\tau$ from 3 to 30 ms gives 0.367 to 0.376 s with the trigger spread retained. Projected area weighting gives 0.377 s. Multiplying the core crossing time by 0.75 or 1.4 gives 0.276 or 0.514 s.

Thus the duration here measures the travel-time distribution, principally $R\sqrt{\rho}/B$. It is not a universal prediction from the energy. A much smaller coupled mass density, enhanced superconducting tension, immediate external cross-triggering, or visibility of only one narrow latitude could erase the delay spread. A nearly instantaneous single release followed by pure pair expansion fails the duration test in the same model. The prompt-to-shoulder ratio and fast terminal decay on the local reconnection time give additional tests beyond duration alone.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002296/)

[Kaspi & Beloborodov, §5.3](https://arxiv.org/pdf/1703.00068) · [Shear-driven magnetospheric eruption](https://arxiv.org/abs/2602.17755) · [Impedance constraint](https://arxiv.org/abs/1312.5144) · [Nakar, Piran & Sari, pure and loaded fireballs](https://arxiv.org/pdf/astro-ph/0502052)
