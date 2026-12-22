# PC-15025 · Duration, Fourier phase and three projections

## Partial single-mode benchmark for fixed inputs

We take a nonspinning circular $1.4+1.4\,M_\odot$ binary and isolate one quadrupole resonance at a time, including the identical response of both stars. Each experiment holds the masses, orbital approximation, band and noise fixed. The comparison is at leading circular tidal torque order with linear stellar oscillators, quadrupole radiation reaction and restricted stationary-phase waveforms. No PN order, band, noise curve or width convention was prescribed. The results are conditional on these choices.

Here $r$ is the resonant **GW** frequency in Hz, $L=R|Q|$ is the overlap length in km and $f_-,f_+$ are the first 10% and 90% crossings of the reference energy defined below. The last two columns are the finite Fourier phase correction in radians. Each linked file gives the entire profile sampled every Hz, including the corresponding sharp model.

|model|$r$|$L$|$f_-$|$f_+$|width Hz|width ms|$\Delta\Psi(r)$|$\Delta\Psi(1300)$|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|[B2](B2.tsv)|186.355|.0018003|182.36|193.08|10.72|61.50|−8.844e−6|−.006697|
|[B1](B1.tsv)|275.454|.0064846|267.51|289.43|21.92|29.67|−7.280e−5|−.02473|
|[Bc](Bc.tsv)|307.193|.0011924|297.58|324.35|26.77|24.19|−2.167e−6|−.0005840|
|[N1](N1.tsv)|529.178|.08807|504.78|578.04|73.26|8.662|−.006222|−.4780|
|[N2](N2.tsv)|680.338|.09262|643.13|759.40|116.27|5.367|−.005107|−.1979|
|[Q1](Q1.tsv)|664.737|.23964|629.21|745.68|116.47|5.562|−.03492|−1.401|

The time width shrinks by a factor of about 11.5 from B2 to N2 while the frequency span grows by about 10.8. In units of $\sqrt{\dot f_0(r)}$ the six frequency widths are about 0.82 to 0.87. Near equal frequencies do not imply similar phases. N2 and Q1 have widths within 0.3 Hz of one another but differ by about sevenfold in phase at 1300 Hz. The oscillator starts to absorb energy below resonance and overshoots, reaching 1.38–1.45 times the reference energy. Returning angular momentum to the orbit is allowed.

Use the one-sided test PSD $S_n(f)=S_0[(65/f)^4+1+(f/400)^2]$ on 80–1300 Hz, with frequencies in Hz. The scale cancels at specified in-band SNR. Below, F denotes the finite calculation, I the impulse and 0 the same inspiral without this mode. Each entry gives the minimized mismatch and then $\rho_*=[2(1-\mathcal M)]^{-1/2}$.

|model|F vs 0|I vs 0|F vs I|
|---|---:|---:|---:|
|B2|1.364e−8 / 6055|1.363e−8 / 6056|1.293e−12 / 621781|
|B1|3.435e−7 / 1206|3.448e−7 / 1204|6.116e−11 / 90418|
|Bc|2.073e−10 / 49107|2.084e−10 / 48982|4.795e−14 / 3229151|
|N1|1.300e−4 / 62.01|1.359e−4 / 60.66|2.258e−7 / 1488|
|N2|1.699e−5 / 171.53|1.827e−5 / 165.42|8.627e−8 / 2407|
|Q1|8.445e−4 / 24.33|9.779e−4 / 22.61|8.485e−6 / 242.75|

## A common-advance test for Q1

The table compares the **full analytic impulse prescription** with finite evolution. Both the profile and total advance change. At the tabulated Q1 coupling, the analytic impulse uses $D=0.373849$ ms. To hold a late-time observable fixed, regress the finite phase on an intercept and frequency by unweighted least squares on all grid points from 1200 to 1300 Hz inclusive. Set
$$
D_*=-\frac{\sum (f-\bar f)\Delta\Psi_F(f)}{2\pi\sum(f-\bar f)^2},
\qquad \Delta\Psi_{I_*}(f)=-2\pi D_*(f-r)_+.
$$
Here the sums use that late window only. The fitted slope of the phase difference there vanishes. This convention measures a band-limited advance, without assuming the ringing has settled. Reoptimize time and phase in the original full match band. [Code](common.py) and [raw results](common.txt) give

|Q1 overlap|analytic $D$ (ms)|fitted $D_*$ (ms)|$I_*$ vs 0 loss / threshold|F vs $I_*$ loss / threshold|
|---|---:|---:|---:|---:|
|$L$|0.373849|0.347982|$8.52444\,10^{-4}$ / 24.22|$2.86660\,10^{-6}$ / 417.64|
|$L/\sqrt2$|0.186924|0.178177|$2.29927\,10^{-4}$ / 46.63|$7.44023\,10^{-7}$ / 819.77|

For the first row, at SNR 23 the analytic impulse alone crosses the baseline threshold. At SNR 250 the finite and analytic impulse templates are distinguishable. **Neither contrast survives the matched-advance control** at those SNRs. In particular attributing the original 242.75 threshold solely to duration would be incorrect. Moving the fit start to 1100 or 1150 Hz yields thresholds 405.68 and 407.75 for finite versus matched impulse, leaving this conclusion unchanged. Changes in the three reported control metrics on halving the integration step parameters and grid spacing are below $5\times10^{-6}$ relative for the 1200 Hz start. These thresholds assume fixed intrinsic parameters.

## Where the overlaps enter

1. B2, B1 and Bc use the nucleonic BSk22 $g_2,g_1,g_c$ poles of [Saketh et al., Table I](https://arxiv.org/pdf/2611.14077) at their quoted scale. In geometric km the $(\omega,\lambda)$ pairs are $(.0039057097,.36797),(.00577308945,2.18507),(.00643829,.0594)$ in inverse km and km to the fifth. We use $r=c\omega/(2\pi)$ and $L=\omega\sqrt{15\lambda/(4\pi m)}$ per [Gao and Steinhoff, Eq. 56](https://arxiv.org/pdf/2611.14243), with component mass $m$ in km.
2. N1,N2 use the NL3$\omega\rho$ + CSS family and Q1 the QMF + CSS family with a slow first-order transition and discontinuity g-mode. We recover the effective coupling product from [Miao, Zhou and Li, Fig. 1 left and Eqs. 2–3](https://arxiv.org/pdf/2305.08401). The plotted total magnitude $H$ includes both stars. At this mass their rounded prescription gives $L/(12\,{\rm km})=.01(r/600)\sqrt{H/.24}$. We invert this relation once for the *input* to the oscillator. No plotted phase curve is used in the evolution. N1, N2 and Q1 are marker-derived response inputs. They do not specify transition pressure, density jump, radius or a separate overlap. We cannot establish their membership in the region of Fig. 2. All hybrid estimates refer only to the displayed effective coupling, or to $L/\sqrt2$ where explicitly recomputed. This is a conditional single-mode benchmark. A viable-EOS survey and a physical overlap calibration remain open.

For reproducibility, in the page SVG described in [the log](log.md), use the triangle centers (130.730754,211.771127), (144.958666,217.528901) with RGB percentages (66.80,86.20,19.63), and the cross (143.490214,189.615166) with (95.53,90.11,11.81). The horizontal ticks 500 and 1000 are at $x=54.316+0.57985u$ for $u=127.047297,208.210529$. The vertical ticks 1 and 10 are at $y=312.601-0.57985v$ for $v=218.246475,275.157746$. Interpolate linearly in $r$ and $\log_{10}H$. This gives $H\simeq.1662,.1112,.7798$. An offset of .01 page point changes $r$ by about .11 Hz and $H$ by .07%. Source normalization and mode physics are larger uncertainties than marker placement.

## Coupled equations

Now set $G=c=1$ in seconds with $m=1.4(4.925490947\,10^{-6})$ s and divide the overlap lengths by 299792.458 km/s. Let $M=2m,\eta=1/4,\Omega=\pi f,\dot\Phi=2\Omega,\omega=2\pi r$. In the $m_{\rm az}=\pm2$ pair let $a$ be the complex prograde displacement coefficient multiplied by stellar radius. Taking the other component as its conjugate gives per star

$$
\ddot a+\omega^2a=B e^{-i\Phi},\quad B=\sqrt{3\pi/10}\,L\Omega^2/2,\quad
E_*=m(|\dot a|^2+\omega^2|a|^2),\quad J_*=-4m\,{\rm Im}(a^*\dot a).
$$

The half in $B$ is the companion mass fraction. This is the forced-oscillator convention of [Rethinking Resonance Detectability, Eqs. 42–46](https://arxiv.org/pdf/2601.21086), with the normalization absorbed into the length. The torque is the time derivative of $J_*$. In the osculating circular approximation retain this exchange in angular momentum balance,

$$
J=\eta M^{5/3}\Omega^{-1/3},\quad F_J=\frac{32\eta^2}{5\Omega}(M\Omega)^{10/3},\quad
\dot f=\frac{3f}{J}(F_J+2\dot J_*),\qquad g=\dot f_0=3fF_J/J .
$$

Thus each star feeds back on the very sweep exciting it. The orbit is Keplerian at its instantaneous angular momentum. Conservative changes to the radius-frequency relation, radial motion and changes to the GW flux are omitted in this resonance-torque model. In particular one should not identify $\dot E_*$ with $\Omega\dot J_*$ everywhere off resonance. The interaction energy and reversible response matter there.

Put $s=\sqrt{g(r)}, A=B(r)/(2\omega s)$, and define $z_\pm$ by $a=A(z_++z_-)e^{-i\Phi},\ \dot a=-i\omega A(z_+-z_-)e^{-i\Phi}$. Both frequency branches are retained exactly,

$$
\dot z_\pm=i(2\pi f\mp\omega)z_\pm\ \pm i s(f/r)^2,\quad
I=2m\omega A^2,\quad E_*/(\omega I)=|z_+|^2+|z_-|^2,\quad J_*/(2I)=|z_+|^2-|z_-|^2 .
$$

For example the derivative of the last difference is $2s(f/r)^2\,{\rm Im}(z_++z_-)$. Start at 60 Hz with the real frozen forced solution $u_\pm=\mp s(f/r)^2/(2\pi f\mp\omega)$ plus $-ig\,u_\pm'/(2\pi f\mp\omega)$. Primes denote frequency derivatives. For a locally linear unperturbed sweep with frozen forcing, the free prograde amplitude in these units is one because $|\int e^{-i\pi g(r)t^2}dt|=1/s$ over the real line. Hence $\omega I$ is the per-star stationary-phase reference energy. First passage through 0.1 and 0.9 of this fixed scale avoids an arbitrary choice of plateau in a ringing solution. Time widths use the evolved clock.

For F integrate $d\delta t/df=1/\dot f-1/g$ and $d\Delta\Psi/df=2\pi\delta t$ with zero initial offsets. For I put both transfers at $r$. The GW flux is $\pi r F_J(r)$ there, giving a time advance $D=4I/F_J(r)$ and $\Delta\Psi_I=-2\pi D(f-r)_+$. This convention agrees with the time-advance form of Eq. 49 of [the sharp-resonance analysis](https://arxiv.org/pdf/2601.21086). Constant and linear offsets are removed by the match.

**Factor-of-two sensitivity.** In our equations the sharp GW phase scale *per star* at $L=.12$ km and $r=600$ Hz is .24028 rad. This is consistent with the GW convention of Gao and Steinhoff, Eq. 136 and the following discussion of orbital versus GW phase. The older reconstruction formula uses .12. We use that older formula only to recover $L$ as defined in its source. Both F and I are computed in one common GW convention. To instead approximately preserve the *plotted phase scale*, divide $L$ by $\sqrt2$. For Q1 this gives width 113.48 Hz, 5.59 ms, and thresholds 46.84, 44.47 and 590.29. For N2 the corresponding values are 115.82 Hz, 5.37 ms and 341.70, 330.73 and 4936.93. Consequently the numerical threshold for Q1 at 250 is sensitive to the coupling calibration. This test also illustrates the danger of inferring couplings from phase labels without fixing the convention.

## Optimization and checks

With trapezoidal weights proportional to $f^{-7/3}/S_n$, normalize their sum to one. For each phase difference $p$ and centered $b=2\pi(f-\langle f\rangle)$ the objective after phase maximization is $|Z(t)|=|\langle e^{i(p-bt)}\rangle|$. To resolve small losses we evaluate half the mean squared chord to $Z/|Z|$. We do not truncate the phase expansion.

For the sampled integral the square $P=|Z|^2$ is periodic. Writing it as the double expectation over independent bins shows $|P''|\le 2\langle b^2\rangle$ and $|P'''|\le2\langle b^2\rangle\,2\pi(f_{\max}-f_{\min})$. A zero-padded FFT covers an entire period. At the grid point nearest a global maximizer the loss in $P$ is at most $\langle b^2\rangle(\delta t_{\rm grid}/2)^2$. Retain all cells that could qualify, with a roundoff allowance. The script checks strict concavity over their enclosing interval from the midpoint second derivative and the third derivative bound, then finds the stationary point. This checks global optimization on the discretization. Grid convergence is numerical.

The code steps in frequency by RK4, limiting the counter-rotating phase increment and resolving the resonant scale. The fine grid uses 0.125 Hz output spacing and a .055 rad step parameter. Halving these from the coarse choices changes the two widths and three mismatches by at most 0.030% relative. Moving the start to 45 Hz changes those metrics by less than $10^{-8}$ relative. The sampled chirp rate stays above .90 of baseline. The integrated excess GW angular momentum plus the net stellar change, scaled by $4I$, has absolute defect below $5\,10^{-9}$ on the fine grids. Independently evolving the inertial displacement and velocity in **time** with DOP853 gives terminal phases for B1 and Q1 within $3\,10^{-11}$ rad of the saved curves. See [the raw tests](check_output.txt) and [independent results](independent.txt).

The tests establish numerical precision within this model. Relativistic corrections to orbital dynamics, nonlinear mode saturation, damping, other modes, spin and detector-specific PSDs can alter physical predictions. In particular these six single-resonance experiments should not be added as if all modes of different stellar models coexisted.
