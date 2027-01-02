# Sharp stochastic-heating bounds from two ion-scale moments and a support cap

PC-3174 · [Viability and intermittency statistics of stochastic ion heating in highly imbalanced low-beta turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-003174/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For each speed and cross-helicity bin I derive the exact minimum and maximum activation at fixed second and third absolute moments and maximum amplitude. Both extremes have two-point realizations. An example with β⊥=0.09 has at least 350,000-fold rms enhancement but under 8.9% activation. I give conditions converting these into heating fractions and matched-flux range-extension tests.

Conditional bounds within the adopted diffusion formula. The numerical examples are synthetic. They require an independent heating budget and a genuine support cap for the upper bound. Which branch kinetic turbulence follows is unresolved.

Quantify when the intermittency-corrected low-beta diffusion model forces, allows or rules out a substantial share, and separate alternatives as the inertial range grows.

## Use the ion-scale distribution conditional on the plasma state

Bin on $\beta_\perp$, normalized cross helicity $\sigma_c=(E^+-E^-)/(E^++E^-)$, and other quantities entering the diffusion coefficient. Here $E^\pm$ are the two Elsasser energies. Use $v_t=\sqrt{2T_\perp/m_p}$ with temperature in energy units, so $v_t/v_A=\sqrt{\beta_\perp}$ for proton mass density. In a perpendicular speed bin $v$, put $X=|\delta u(v)|/v_A$, $a=c_2 v/v_A$ and

$$
g(x)=x^3e^{-a/x},\quad g(0)=0,\qquad
m=E X^2=s^2,\quad k=E X^3,\quad \mu=k/m .
$$

Expectations condition on the bin. Assume $0\le X\le C$ and $0<s<C$, so $s\le\mu\le C$. In the low-beta prescription of the PSP paper (Eqs. 4–5), the speed-dependent diffusion coefficient averaged over intermittency is $c_1 v\Omega_p v_A^3 E g(X)$. With a common monotone perpendicular distribution the differential heating is this times $-2\pi m_p\partial_v f_\perp$, in the normalization of that paper. Denote all these nonnegative factors excluding $E g$ by $W(v)$. If the distribution also fluctuates, condition on it or use weighted moments. The bound cannot be applied with a negative weight without reversing the inequality.

## Extremizers

The dimensionless activation $A=E g/k$ obeys

$$
e^{-a/\mu}\le A\le
\frac{(1-p)g(r)+pg(C)}{k},\qquad
w=\frac{Cm-k}{C^2-m},\quad
r=\frac{w+\sqrt{w^2+4Cw}}2,\quad
p=\frac{m-r^2}{C^2-r^2}.
$$

For the lower end, bias the law by $X^2/m$. Its new mean is $\mu$ and $x e^{-a/x}$ is convex with second derivative $a^2 e^{-a/x}/x^3$. Jensen gives the claim. Mass $m/\mu^2$ at $\mu$ with the rest at zero attains it. This half needs no cap.

For the upper end, a law on $r,C$ with the displayed $p$ has second moment $m$. Its third moment is $Cm-(C^2-m)r^2/(C+r)$, continuously decreasing from $Cm$ to $s^3$ as $r$ goes from zero to $s$. This proves existence and the formula. To prove maximality choose $P(x)=b_0+b_2x^2+b_3x^3$ tangent to $g$ at $r$ and matching it at $C$ (interior case). The scaled derivative $g'(x)/(2x)=(3x+a)e^{-a/x}/2$ is strictly convex for $a>0$ since its second derivative is $e^{-a/x}[(a/x)^2+a/x](a/x)/(2x)$. Thus $(P'-g')/(2x)$ is strictly concave with a zero at $r$. Its integral weighted by $2x$ from $r$ to $C$ vanishes, so its signs are negative, positive and negative with its second zero between $r$ and $C$. Consequently $P-g\ge0$ on the entire interval. Its polynomial expectation is fixed by the moments, proving the upper bound. Endpoints follow by continuity, and $a=0$ gives equality throughout.

## Decision test and range dependence

For a separately estimated positive perpendicular heating $Q_\perp$ in the same units and bin, integrate $W k$ times either bound and divide by $Q_\perp$. A lower result above 0.1 forces at least a tenth under the prescription, an upper one below 0.1 excludes it. A lower value above unity diagnoses an inconsistent energy budget. Bounds are sharp per speed, joint attainability across all speeds would require compatible scale statistics. A sample maximum is unsafe as a support bound without tail control. In its absence use $A\le1$.

For a one-speed illustration take $v=v_t$, $c_2=0.34$, $s=0.005$, $C=0.05$. At $\mu=0.012$, $\beta_\perp=0.09$ the interval is [0.000204, 0.08854] to rounding. Yet the enhancement relative to evaluating at rms is at least $(\mu/s)\exp(a/s-a/\mu)>350000$. At $\mu=0.040$ and $\beta_\perp=0.04$ the interval is [0.18268, 0.25357]. With unsuppressed bin power $W k\,\Delta v$ equal to the measured budget, these examples lie on opposite sides of a tenth. More generally if the unsuppressed ratio is $B>f>0$, then $\sqrt{\beta_\perp}\le(\mu/c_2)\log(B/f)$ suffices for share $f$ in this one-speed case. All of $B,\mu,C$ can depend on imbalance. Even exact $\sigma_c$ fixes only an energy ratio. Multiplying both Elsasser amplitudes by a common independent random factor of unit second moment preserves that ratio and their energies while changing $k$. A threshold in $\sigma_c$ alone would therefore require further closure.

For a falsifiable extension experiment let $R$ multiply outer-to-ion scale separation by increasing the outer length at fixed ion physics. Hold outer amplitudes, imbalance and beta fixed. In a constant transfer-efficiency comparison take $k=k_0/R$ and $Q_\perp=Q_0/R$, keeping $B$ fixed. Let bursts have amplitude $\mu_0 R^{-h}$ with probability $k_0 R^{3h-1}/\mu_0^3$ and zero otherwise, with $k_0\le\mu_0^3$, $0\le h\le1/3$. These laws have exactly the same third-moment scaling. The activation is $\exp[-(a/\mu_0)R^h]$. At the second example's parameters a 100-fold extension gives 0.18268, 0.02567 or 0.000374 for $h=0,1/6,1/3$ respectively. A persistent burst scale can preserve the fraction while shrinking burst amplitudes suppress it. Measure the conditional moments, spectral steepening, independent proton power and possible loss of $B$ to cyclotron transfer at each extension. No identification of third absolute moment with exact signed flux is needed for the bounds.

## Verification

Run python3 envelopes.py with NumPy and SciPy. Nine moment and beta combinations are checked with linear programs on supports including both extremizers and 321 uniform grid points. Values agree within 10⁻⁷ in activation. The last three rows test the analytic scaling alternatives.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 envelopes.py`.

## Sources

[Official statement for PC-3174](https://openrsi.foundation/openrsi-physics/commons/p/PC-003174/)

- [Intermittent turbulence as the driver of stochastic heating, equations 4–5](https://arxiv.org/abs/2610.24296)
- [Chandran et al., perpendicular heating prescription](https://arxiv.org/abs/1001.2069)
- [Mallet et al., intermittency and dissipation](https://arxiv.org/abs/1807.09301)
