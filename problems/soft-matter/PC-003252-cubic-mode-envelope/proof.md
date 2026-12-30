# Cubic-mode selection and the apparent 0.4 edge

**Partial result.** The definitions permit different edges at the same low-frequency power. The model cores decouple from the host through third order. The illustrative search law assumes a competitor count, score range and sample size. No fit to a measured mode search or explanation for an observed edge near 0.4 in a specific glass is claimed.

## Result

The value $2/5$ cannot be assigned to the stated class of glasses. There are two distinct selection effects. A weakly cubic core must compete with other directions to be a local minimum at all. Even when it is a strict minimum it can have a small basin of attraction in a search. Neither effect implies a fixed positive edge. Below I derive the angular test, construct thermodynamic distributions with and without a gap at the same low-frequency power law, and test for below-envelope modes in the interacting model in the question's second reference. The latter test concerns finite systems. No particular thermodynamic disorder law, quench, sampling algorithm or order of frequency and volume limits was specified.

## 1. What the cubic minimization selects

Work in mass-weighted coordinates with exact zero modes projected out, at a strict, nondegenerate minimum. Write $H=U''$, $T=U'''$, $z=\pi$, $d=z^THz$, $a=T[z,z,z]$, $q=b_4(z)>0$, and orient $a>0$. The ratio of interest is $\eta=a^2/(dq)$. Use the ellipsoid $z^THz=d$ to take out the scale of the argument. Maximizing the cubic on it gives
\[
 T[z,z,\cdot]=rHz,\quad r=a/d,\qquad
 h^TLh\ge0\quad(h^THz=0),\qquad
 L=H-2T[z,\cdot,\cdot]/r .
\]
Indeed, subtract $3r(z^THz-d)/2$ from the cubic. Its constrained Hessian is $-3rL$. Since $Lz=-Hz$, strict tangent positivity is equivalent to
\[
 K=L+2(Hz)(Hz)^T/d\succ0.
\]
It suffices for a strict minimum on the Euclidean unit sphere by radial projection. In particular if $\ell$ is the largest tangent Rayleigh quotient of $T[z,\cdot,\cdot]$ relative to $H$,
\[
 \eta\ \ge\ 4 d\max(\ell,0)^2/q,\qquad
 \eta=\|H^{-1/2}T[z,z,\cdot]\|^2/q.
\]
These are directional, measurable constraints. A competing soft direction with positive mixed cubic coupling raises the first bound. It can also be zero. Moreover the quartic does not enter the optimization. A positive term proportional to the fourth power of a local displacement vanishing at the minimum can increase $q$ without changing $H,T$ or the mode. A material-independent constant would require an additional relation among the derivatives.

A stable quartic section gives different numbers. Its nonzero extrema solve $d+as/2+qs^2/6=0$, hence are distinct only for $\eta>8/3$. At $\eta=3$ the two minima are degenerate, and at larger ratios the remote one is lower. A global minimum in an exactly quartic section therefore gives an **upper** constraint. Small ratios are compatible with a single well. If the expansion is only local, even these remote-well tests need higher-order control.

## 2. A thermodynamic counterexample with a quench

Take a structural glass host $W(R)$ with the usual translation symmetry and add an extensive number $N$ of localized internal, mass-normalized molecular distortions $y_i$ of unit effective mass, one per site. Consider the energy
\[
 W(R)+\sum_i \left(\kappa_i y_i^2/2+y_i^4/24-f_i y_i\right)
 +\sum_{i<j}w_{ij}(R)(y_i-m_i)^2(y_j-m_j)^2,
 \qquad f_i=\kappa_i m_i+m_i^3/6,
\]
where $w_{ij}$ are bounded smooth nonnegative short-range functions of relative positions. These coordinates can exchange energy with the host away from the inherent structure. Draw pairs independently, with $\kappa$ uniform on $[0,1]$ and $f$ uniform on $[-1,1]$, and take $m$ to be the unique solution. This internal-mode construction is a counterexample class, with specified disorder, not a fit to a monatomic pair potential.

From any melt start, every quench reaching a minimum has $y=m$. In fact contracting the internal gradient with $y-m$ gives a strictly positive value unless $y=m$, by strict monotonicity of the on-site force derivative of the energy and homogeneity of the interaction in $y-m$. The resulting host must be at a host minimum. Thus the probability of selecting the internal minimum is one for a convergent minimization. There is no conditioning on an exponentially rare basin.

The second and third derivatives are block diagonal there. For $z=e_i$ one has $d=\kappa+m^2/2$, $a=|m|$, $q=1$ and $L$ equals $H$ on the tangent. Each direction is a strict, exactly localized cubic mode almost surely. It has a nonzero search basin and is recovered directly by a site response. The joint density is especially simple. Put $s=m/\sqrt d$. Then
\[
 d\kappa\,df=d\,dd\,dm=d^{3/2}\,dd\,ds,\qquad
 |s|\le\sqrt2,\qquad \eta=s^2 .
\]
Here the first Jacobian follows from $\partial f/\partial m|_\kappa=d$. For all sufficiently small $d$ the other support restrictions are inactive. Thus this population has density proportional to $\omega^4$ for $\omega=\sqrt d$, and
\[
 {\Pr}(\eta<x\mid 0<\omega<\Omega)=\sqrt{x/2},\quad 0<x<2 .
\]
In particular the probability of no such mode below $x$ is $(1-C\Omega^5\sqrt{x/2})^N$ with $C>0$ for small fixed $\Omega$. This vanishes also for $\Omega\downarrow0$ with $N\Omega^5\to\infty$. The result describes the distribution of the internal population, with a finite density per site. Adding any host modes cannot remove its support at fixed window.

There is a simple way to isolate this population exactly if other soft cubic modes of the host are of concern. Use a smooth host with isolated nondegenerate minima modulo translations at each finite size. Near each such minimum subtract its cubic Taylor term times a smooth radial cutoff equal to one close to the minimum, zero outside a ball of radius $\delta$. The gradient change is $O(\|R-R_0\|^2)$ uniformly in $\delta$ because the cutoff derivative acts at distance of order $\delta$. The unchanged invertible linear gradient dominates on sufficiently small disjoint balls. This preserves all minima and their harmonic spectra. It can be done in relative coordinates and on symmetry-related copies. The modified host has zero cubic tensor at its minima. This last construction need not preserve a simple pair interaction. On the full $H$-unit sphere the cubic is then diagonal in the internal components. Any nonzero stationary value has zero host component. Any stationary vector supported on two or more internal components has $2T[z]/r=2H$ on that support, violating tangent stability. The axes exhaust the cubic modes.

Conversely restrict the same disorder to $\kappa\le c m^2$ with $c>0$ by rejection sampling independently per site. The same Jacobian gives a uniform $s$ with
\[
 (c+1/2)^{-1/2}\le |s|\le\sqrt2 .
\]
The power law is unchanged and the lower edge is $1/(c+1/2)$. In particular $c=2$ gives $2/5$. It requires a missing wedge of small random forces relative to bare stiffness, here $|f|\ge 13\kappa^{3/2}/(12\sqrt2)$. This is an explicit additional support condition, not a prediction of $c=2$. These two laws show that even fixing the low-frequency density exponent and allowing arbitrary host preparation does not determine an edge.

## 3. How a finite envelope can be produced without a gap

With complete independent sampling in the unrestricted example the minimum of $M$ modes exceeds $x$ with probability $(1-\sqrt{x/2})^M$. Already at $M=20$ its probability of exceeding 0.4 is about $7.1\,10^{-6}$. Sparse sampling alone is a poor explanation for a large unbiased sample in that law.

For comparison, in the harmonic metric write $v=H^{1/2}z$. The normalized iteration $z\leftarrow H^{-1}T[z,z,\cdot]$ becomes $v_i\leftarrow g_i v_i^2$ up to normalization, with $|g_i|=\sqrt{\eta_i}/d_i$ in the example. The initial largest $|g_i v_i|$ wins, since these scores are squared up to a common factor. Consider a local probe of one uniformly selected target with $|v_i|=1$ and four competitors with independent uniform absolute initial scores on $[0,\sqrt2/d_i]$. Such seeds are obtained by rescaling each competitor by its own $|g_j|$ before a common normalization. The target's recovery probability is $(\eta/2)^2$. In an ensemble of independent probes retaining a target only when recovered,
\[
 F_{\rm rec}(x)=(x/2)^{5/2},\qquad
 {\rm median}(\eta_{\min})=2(1-2^{-1/M})^{2/5}.
\]
With $K$ independent uniform competitors on that assumed range the winning weight is $(\eta/2)^{K/2}$. Multiplying the unrestricted density proportional to $\eta^{-1/2}$ by this weight and normalizing gives $F_{\rm rec}(x)=(x/2)^{(K+1)/2}$ and median minimum $2(1-2^{-1/M})^{2/(K+1)}$. At $M=35$ it changes from about 0.15 to 0.84 as $K$ ranges from two to eight. Neither the common score range nor these counts have been inferred from a mode search.

For the illustrative choice $K=4$ and 35 recovered targets this gives 0.415 and a 0.532 probability of a minimum above 0.4. The edge still tends to zero. This is a solvable competition mechanism with specified seed statistics. It gives a discriminant, a minimum decreasing as $M^{-2/5}$ and a tail sensitive to the probe, unlike a hard support gap. The four competitors and the 35 targets are illustrative. There is no assumption that the reference searches have that exact law.

## 4. Direct tests in the interacting oscillator model

Use Eq. (1) of Suda, Lerner and Bouchbinder at zero external field,
\[
 U=x^TAx/2+\sum_i x_i^4/24,\quad
 A_{ii}\sim {\rm Uniform}(0,1),\quad
 A_{ij}=A_{ji}\sim {\cal N}(0,J^2/N)\ (i<j).
\]
Here $H=A+\mathrm{diag}(x^2/2)$, $T[z]=\mathrm{diag}(x_i z_i)$ and $q=\sum z_i^4$. The second identity of section 1 becomes the compliance of $w_i=x_i z_i^2/\sqrt q$, namely $\eta=w^T H^{-1} w$. The verifier tests this independently. Start with independent displacements uniform on $[-0.005,0.005]$ as in the paper, minimize with L-BFGS and a Newton correction, and use a monopole response followed by the normalized iteration with damping. The optimizer need not be identical for the stationary-point test to apply.

| $N=1024$, seed 7312 | $J=0.2$ | $J=0.5$ |
|---|---:|---:|
| initial response site (zero based) | 778 | 441 |
| $d$ | 0.011023 | 0.155592 |
| lowest eigenvalue of $H$ | 0.010218 | 0.041247 |
| participation count $1/q$ | 2.408 | 2.950 |
| $\eta$ | **0.114496** | **0.342740** |
| lowest eigenvalue of $K$ | 0.010398 | 0.023974 |
| largest tangent eigenvalue of $2T[z]/r$ relative to $H$ | 0.46955 | 0.71677 |

These examples were found by searching for small ratios. They are numerical witnesses, with equilibrium residual and residual $\|Hu-T[u,u,\cdot]\|$ for $u=z/r$ below $10^{-8}$. Both have a separated radial eigenvalue 2 and pass the curvature test. In the first the stiffness is within 8% of the lowest harmonic stiffness. All inequalities have slack. Nondegenerate minima and strict stationary directions persist under small smooth perturbations by the implicit function theorem, so the mechanism is not a degeneracy.

As a separate check, [the survey](survey.csv) uses eight disorders per size and coupling, with the same seeds paired across two widths of Gaussian initial displacements. Every site is tried, retaining converged directions with residual below $10^{-7}$, identifying overlaps above $1-10^{-5}$ in absolute value and requiring $K-10^{-7}I\succ0$. The table counts distinct modes per sample, pooled over samples in a row, with a common soft cut $d<J^2$ at fixed $J$. This cut is a finite window, not an extrapolation.

| $N$ | $J$ | initial SD | number soft | below 0.4 | minimum soft |
|---:|---:|---:|---:|---:|---:|
|128|0.2|0.01|3|0|1.2170|
|128|0.2|1|2|0|1.2170|
|256|0.2|0.01|6|0|0.4465|
|256|0.2|1|8|0|0.4465|
|128|0.5|0.01|25|1|0.1393|
|128|0.5|1|22|0|0.4299|
|256|0.5|0.01|38|2|0.2204|
|256|0.5|1|35|0|0.4334|

The same interaction model yields both apparent floors near 0.4 and exceptions depending on preparation and sample. The Gaussian widths describe initializations, not calibrated melt temperatures. Searches can miss minima, counts are correlated and there is no monotone finite-size inference here. In particular the survey does not reproduce the single $N=8192$ sample of Fig. 1 in the second reference. Neither its strict thermodynamic edge nor that of any particular atomistic liquid is inferred from the table.

**Conclusion.** Angular competition is an exact filter. The competition calculation illustrates parameter sensitivity and does not predict the measured envelope. An actual positive edge needs further statistical or structural information, such as the conditional support restriction above. The general thermodynamic question has no unique positive answer and the observations do not identify a unique microscopic source for the measured envelope.
