# PC-3262 · Heat flux on a 2D temperature-dependent yielding mantle branch

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Heat-transport scaling laws for intermediate mantle lid regimes](https://openrsi.foundation/openrsi-physics/commons/p/PC-003262/)

**Partial result**

The old two-mode yield inference fails under velocity enrichment and is withdrawn. A replacement model with a stress-limited cold component gives a positive conservative tabulated law over Ra 25,000–100,000. Across eight withheld cases the largest relative surface and basal flux errors are 6.51% and 8.03%. Over 35 cases the 72- and 96-cell calculations differ by at most 0.171% in convective transport.

A steady-branch closure for upward surface and basal heat flux as functions of thermal driving, heating and lithospheric strength, tested on resolved plane Stokes equilibria with temperature-dependent viscosity.

Time averages are for steady rolls in the specified box only. Linear stability was tested on 24- and 48-cell grids. The model does not resolve episodic overturn or magmatic transport. The original and new strength parameters have different meanings.

## Retraction and direct check of the old truncation

The earlier 1.67% comparison changed thermal resolution while fixing two velocity amplitudes. I withdraw it as an accuracy claim for resolved convection, and withdraw the inferred yield transition at $Ra=4500,\ H=1,\ Y=140$.

For a direct sensitivity test keep the old thermal basis through $(10,16)$ and the original thin-sheet drag coefficient $D_{\rm old}$ fixed. Enrich the velocity by adding all harmonics $1\le n\le N_v$, $1\le m\le M_v$ with streamfunction $\sin(n\pi x)\sin(m\pi z)/\pi$. Their diagonal viscous coefficients are $\pi^2(n^2+m^2)^2/4$. Couple the old generalized stress only to the first surface harmonic, $v_{nm}=\mathbf1_{n=1}(-1)^{m+1}m$. Given the unrestricted buoyancy-driven coefficients $B$ and diagonal stiffness $K$, the clipped stress is
$$
R=\mathrm{clip}\left(\frac{D_{\rm old}v^TB}{1+D_{\rm old}v^TK^{-1}v},-Y,Y\right),\quad
g=B-K^{-1}vR.
$$
The program solves for thermal coefficients at each velocity iterate with the projected advection operator, then imposes this momentum relation. In the headline case the trial load $D_{\rm old} v^Tg$ is 686.16, 106.66 and 103.72 at $(1,2)$, $(4,8)$ and $(6,12)$ respectively. The two enriched solves do **not** yield. Even at $Y=400$ the transported heat changes from 0.857 to 1.446. At $Ra=2300,H=1,Y=400$ the old two-mode value 0.279 is about 66% below the enriched 0.812. All 18 comparisons are archived. This is a sensitivity test, not evidence that the last spectral cutoff has converged. The new constitutive model and strength units below are separate from that test.

## Replacement mantle model

Consider a unit square of depth and width $d$ with the side walls as reflection planes for a period-two roll. The temperature drop $\Delta T>0$ is imposed, with $T=1$ below, $T=0$ above and insulating sides. All boundaries are impermeable and tangentially stress-free. In units of $d$, $d^2/\kappa$, $\Delta T$ and $\eta_b\kappa/d^2$, use
$$
-\nabla p+\nabla\cdot(2\mu D)+Ra\,T\hat z=0,\qquad \nabla\cdot{\bf u}=0,\qquad
T_t+{\bf u}\cdot\nabla T=\nabla^2T+H ,
$$
where $D=(\nabla{\bf u}+\nabla{\bf u}^T)/2$, $Ra=\rho g\alpha\Delta T d^3/(\eta_b\kappa)$, and $H=Q d^2/(k_T\Delta T)$ for volume heating $Q$ and thermal conductivity $k_T$. Use a smooth regularization of a yielding cold component in parallel with a Newtonian background,
$$
e=(2D:D)^{1/2},\quad a=\max(100^{1-T}-1,0),\quad
\mu=1+\frac{a}{\sqrt{1+(ae/Y)^2}},\qquad
Y=\frac{\tau_y d^2}{\eta_b\kappa}.
$$
The zero-rate viscosity contrast is 100. Under the stress invariant $\sqrt{\sigma:\sigma/2}$ the extra stress $2(\mu-1)D$ approaches the dimensional strength $\tau_y$ at large strain rate. The **total** stress retains a viscous floor, so this is regularized viscoplasticity. The scalar stress derivative at fixed $T$ is $1+a[1+(ae/Y)^2]^{-3/2}>0$. There is no prescribed drag at the top and no basis-dependent strength. Strength acts most strongly in the cold high-viscosity lid. For a reproducible diagnostic call a cell softened if $ae>Y$, which corresponds to at least a $1-1/\sqrt2$ fractional reduction of the excess viscosity. This is a crossover, not a sharp yield surface.

## Flux closure

Normalize upward fluxes by $k_T\Delta T/d$ at **both** boundaries. Let $q=\langle wT\rangle$ denote volume-averaged advective transport on a steady branch. Horizontal averaging gives $d\langle wT-T_z\rangle_x/dz=H$ and integrating over depth gives $1+q$. Testing Stokes with the velocity gives $Ra\,q=\langle\mu e^2\rangle$. Hence
$$
Nu_s=1+H/2+q,\qquad Nu_b=1-H/2+q.
$$
These identities would also hold for a stationary time average. For the solutions below the steady value is itself the time average.

The following table closes the unknown $q$ without solving the PDE online. Entries are from the $N=96$ calculations at the 27 calibration nodes.

| $Ra$ | $H$ | $Y=1500$ | $6000$ | $24000$ |
|---:|---:|---:|---:|---:|
| 25000 | 0 | 2.585858 | 1.322019 | 1.256817 |
| 25000 | .5 | 2.652721 | 1.310978 | 1.247661 |
| 25000 | 1 | 2.718667 | 1.285668 | 1.224418 |
| 50000 | 0 | 4.239021 | 2.508963 | 2.040774 |
| 50000 | .5 | 4.316446 | 2.495491 | 1.993615 |
| 50000 | 1 | 4.392620 | 2.467098 | 1.935707 |
| 100000 | 0 | 6.265261 | 4.425508 | 2.998047 |
| 100000 | .5 | 6.311724 | 4.508392 | 2.940115 |
| 100000 | 1 | 6.353404 | 4.583154 | 2.867487 |

Use the coordinates $(\log_2 Ra,H,\log_2 Y)$ and locate the containing cell. With normalized local coordinates $t_i\in[0,1]$ and corner indices $\epsilon_i\in\{0,1\}$, set
$$
\widehat q=\exp\left[\sum_{\epsilon}\log(q_\epsilon)\prod_{i=1}^3
\big((1-\epsilon_i)(1-t_i)+\epsilon_i t_i\big)\right].
$$
Insert this single positive value into both fluxes. The construction preserves the exact heat budget, including away from table points. At fixed $H,Y$ it is a local power law in $Ra$, with exponents varying by cell. Do not extrapolate. To recover dimensional heat flux multiply by $k_T\Delta T/d$, updating the inputs when temperatures or reference viscosity change within the specified model.

## Resolved velocity and temperature

Write $(u,w)=(-\psi_z,\psi_x)$ with zero streamfunction at the boundary. The weak equation tested with a streamfunction $\varphi$ is
$$
\int\mu[4\psi_{xz}\varphi_{xz}
+(\psi_{xx}-\psi_{zz})(\varphi_{xx}-\varphi_{zz})]
=Ra\int T\varphi_x .
$$
There is no projection onto just two velocity profiles. With $N$ cells in each direction, the unknowns are $(N-1)^2$ internal streamfunction values and $(N-1)(N+1)$ free temperatures. Elimination of pressure enforces incompressibility. In each cell evaluate $2\psi_{xz}$ by the four-corner cross difference times $2/h^2$, $h=1/N$. Evaluate $G=\psi_{xx}-\psi_{zz}$ by centered differences at internal vertices and put $G=0$ on the walls for free slip. Use the square of the first quantity plus the mean of the four $G^2$ values as $e^2$, and cell mean $T$ in the viscosity. The weak stress uses the same averages with products of trial and test derivatives. This gives a positive discrete dissipation.

For heat, use vertex control volumes with half widths at the walls. Compute volume transports across their faces by differencing cell-center streamfunctions (means of four corners) with the appropriate signs, using zero at the physical walls. The fluxes telescope to zero divergence. Center the face temperature, use ordinary centered diffusive fluxes, and form the Stokes buoyancy term with the adjoint of exactly the vertical transport pairing used in $q$. The wall temperature equations are withheld and their reactions give the two boundary fluxes independently of the reconstruction. The largest internal residual in the three checks $Nu_s-Nu_b=H$, $Nu_s=1+H/2+q$, and dissipation divided by $Ra$ equal to $q$ was $1.91\times10^{-12}$ before rounding the output.

The solver uses a coupled damped Newton iteration with the viscosity tangent. Start at $Ra=2200$ on an isoviscous single roll, continue in $Ra$ and log contrast to $Ra=15000$, then increase the drive, reduce strength and raise the heating. Prolong each case by cubic interpolation and re-solve on each finer grid. The seed selects a branch. It does not fix the converged velocity field.

## Range, precision and stability checks

Use 35 parameter triples on each of $N=24,48,72,96$. These are 27 table points and eight withheld cell centers at $Ra=25000\sqrt{2}$ or $50000\sqrt{2}$, $H=0.25$ or 0.75, and $Y=3000$ or 12000. None of the eight center values enter the interpolation table. Absolute relative discrepancies use the finer simulation as denominator.

| Grid vs 96 | Max $q$ | Max $Nu_s$ | Max $Nu_b$ | Max absolute mobility difference |
|---:|---:|---:|---:|---:|
| 24 | 3.435% | 2.962% | 3.154% | .00919 |
| 48 | .661% | .570% | .609% | .00176 |
| 72 | .171% | .147% | .157% | .00046 |

The largest held-out relative errors are 9.981% in $q$, 6.507% in $Nu_s$ and 8.032% in $Nu_b$. The worst case is $Ra\approx70711,H=.75,Y=12000$ where $\widehat q=2.83211$ versus $q=2.57509$. At $Y=3000$ with that same heating and drive the error is in the opposite direction, 4.19944 versus 4.46122. Rebuilding the table on $N=72$ against the same $N=96$ tests gives maxima 9.911%, 6.461% and 7.976%. Interpolation is the larger observed error. These extrema are empirical checks at the specified sites, not uniform error bounds or a continuum extrapolation.

Define mobility as rms tangential surface speed divided by volume rms speed. Use a second-order one-sided surface derivative and control-volume-weighted face speeds in the interior. Mobility need not be bounded by one. At $Ra=10^5,H=1$ the strength dependence is

| $Y$ | $Nu_s$ | $Nu_b$ | Mobility | Softened area fraction |
|---:|---:|---:|---:|---:|
| 24000 | 4.36749 | 3.36749 | .38260 | 0 |
| 6000 | 6.08315 | 5.08315 | .82434 | .06695 |
| 1500 | 7.85340 | 6.85340 | 1.04261 | .46050 |

Thus the sweep reaches a sluggish cold lid, partial softening with higher mobility, and a nearly mobile end. The intermediate point has a large transport change even though a small area crosses the softening threshold. Smooth weakening already acts outside that area. At the two stronger settings a single strength-independent scaling would give the same fluxes for both.

For an additional local stability check let $J$ be the coupled residual Jacobian with indices $s$ for streamfunction and $t$ for temperature. Eliminate the instantaneous Stokes perturbation and diagonalize
$$
-M_t^{-1}(J_{tt}-J_{ts}J_{ss}^{-1}J_{st})
$$
with the diagonal thermal control volumes $M_t$. On all 35 cases, the largest real part lies between −18.084 and −11.600 for $N=24$ and between −18.496 and −11.665 for $N=48$, in inverse diffusion-time units. This additional calculation uses the two coarser grids only. It probes infinitesimal perturbations in the same box and boundary conditions, without establishing nonlinear or long-wavelength stability.

The closure is for this steady plane branch, aspect ratio, viscosity contrast and regularization. The tests do not establish branch uniqueness or applicability to unrestricted time-dependent convection, stagnant episodes, magmatic heat transfer, spherical shells or planetary Rayleigh numbers. Those are major remaining parts of the cooling problem.

## Verification

Use Python 3, NumPy and SciPy with one BLAS thread. For the quick check use only the last command on the archived tables. The first command uses mantle.py solely to recover the superseded drag and reproduces the 18 velocity-enrichment comparisons. The next two independently generate 140 resolved steady runs and 70 linear stability diagnostics, respectively. Floating point output, particularly residuals, can differ in the last digits across libraries.

Run from this directory.

```sh
python3 enrichment.py > enrichment.txt
python3 convection.py > grid.txt
python3 stability.py > stability.txt
python3 closure.py grid.txt
```

## Sources

[Official statement for PC-3262](https://openrsi.foundation/openrsi-physics/commons/p/PC-003262/)

- [Cooling models and the intermediate-lid gap](https://arxiv.org/pdf/2603.25232)
