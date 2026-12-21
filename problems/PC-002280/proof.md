# Sharp occupation bounds from two X-ray visits with heterogeneous accretion

[PC-2280 · Central massive black hole occupation fraction in dwarf galaxies and host-galaxy mass threshold](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2280) · Partial result

## Two-visit identification

In a stellar mass bin specify a nuclear black-hole mass floor, e.g. $10^5$ solar masses. Count only true accretion signals assigned to objects above that floor. Model unrelated stellar sources, lower-mass leakage and chance matches as an independent false flag of probability $c<1$ per visit. This requires calibration, e.g. with offset apertures plus a separate below-floor model. Persistent stellar sources cannot simply be assigned this independent rate.

For an occupied fraction $f$ allow each occupied galaxy its own true detection probability $p\in[a,b]$ incorporating sensitivity and duty cycle. For an empty galaxy put $p=0$. Require independent visits conditional on $p$, with identical exposure response. For the observed indicators $X_1,X_2$ form $Y_i=(X_i-c)/(1-c)$. Define $\mu=E[(Y_1+Y_2)/2]$ and $s=E[Y_1Y_2]$. They equal $f E_{\rm occ} p$ and $f E_{\rm occ}p^2$.

For $\mu>0$ and $0<a<b\le1$ the exact feasible interval is
$$\max(\mu/b,\mu^2/s)\le f\le\min(1,\mu/a,[(a+b)\mu-s]/(ab)).$$
Require $s>0$, equal single-visit marginals and a nonempty interval. The lower bound follows from variance, the upper from $(p-a)(p-b)\le0$. For sufficiency, at each candidate $f$ mix a point mass at $\mu/f$ with a distribution on the two endpoints having that same mean. Their second moments bracket $s/f$. Matching these two moments reproduces the whole exchangeable binary table. If $a=0$, drop the last two upper bounds and require $s\le b\mu$. Arbitrary extra occupation can then be completely dark. A vanishing mean forces $f=0$ only if $a>0$.

## Cutoff and uncertainty

In each of $J$ bins with $N_j$ independent galaxies, for $c\le1/2$ each moment score has range length at most $1/(1-c)$. Use simultaneous half widths
$$\epsilon_j=\sqrt{\log(4J/\alpha)/(2N_j)}/(1-c)$$
by Hoeffding and the union bound. Intersect each rectangle with the moment inequalities, including the zero point, then project to $f$. A cutoff predicting zero in any bin with positive lower bound is excluded. Conversely a gradual curve with prescribed minimum occupation in each bin is excluded if it exceeds any upper bound. Without a minimum or shape restriction a positive tail can approach zero arbitrarily closely. For nondecreasing occupation, replace each lower endpoint by the maximum to its left including itself, and each upper by the minimum to its right. These intervals are jointly feasible exactly when none crosses.

For $a=0.1,b=0.8,\mu=0.08,s=0.04$ the identified interval is $[0.16,0.40]$. The code builds two different latent populations with that same observable table including contamination.

## Priority and relation to existing methods

For the positive measure of occupied objects on $[a,b]$ the moments are $(f,\mu,s)$. Positive semidefiniteness of the two-by-two moment matrix and $(a+b)\mu-s-abf\ge0$ are the degree-two Hausdorff conditions of Curto and Fialkow (1991), Theorem 4.3 and Remark 4.4. The lower ratio is the equal-marginal version of the two-source bound in Brittain and Böhning (2009), §3.2. Heterogeneous detection and false declaration are established occupancy issues (Royle 2006, §5 and Royle and Link 2006, p. 840). The application here is to bound a mass-defined occupation curve after explicit contaminant correction and to distinguish which exclusion survives loss of the joint response calibration.

## Prospective survey and one exclusion that survives dependence

**Population.** Fix the floor at $10^6 M_\odot$ and target $10^{8.5}\le M_\star/M_\odot<10^9$, distance at most 20 Mpc, central stellar velocity dispersion at most 50 km/s, an optically localized nucleus and sufficient central absorption-line surface brightness for stellar kinematics. Prespecify the optical quality cut by mock recovery at the floor before inspecting the X-rays. Use one randomly selected host per independent group, with 24 independent draws from the same selected population as a design target. This is a group-weighted target. Keep nondetections and inconclusive follow-ups in the denominator. Actual completeness, sample availability, and errors scattering galaxies across the mass bin need checking before use. This design is motivated by the local X-ray occupation work of Miller et al. and the nuclear-source contamination analysis in arXiv:2510.05252. No single-epoch catalogue is converted to paired detections.

**Sensitivity and follow-up.** Use two matched on-axis 20 ks visits one year apart, a registered nuclear aperture of radius 0.5 arcsec and a 15-count trigger per visit, with a nominal background of one count. As an exposure calculation only, a $10^{39}$ erg/s isotropic point source at 20 Mpc gives about 26 counts at 2 keV for 200 square centimetres net collecting area including aperture loss. This uses $LAt/(4\pi D^2 E_\gamma)$, neglecting absorption. The Poisson illustration in the code does not include nuclear binaries. At 20 Mpc the aperture spans about 48 pc in radius. A luminosity or source position alone cannot establish the floor.

For any triggered host obtain separate central stellar kinematics with a design resolution of 10 milliarcseconds. The nominal influence radius $GM/\sigma^2$ at the floor and maximum dispersion is 1.72 pc, about 17.7 milliarcseconds at the distance limit. Resolution is a necessary design check only. Require a one-sided lower confidence bound above the floor for a central black hole after allowing for distance, registration, stellar mass-to-light gradients, anisotropy, nuclear clusters, dark remnants and instrumental blurring. Calibrate the whole selection and fitting procedure on injections spanning the subfloor null including no hole, with matched stellar backgrounds and blind controls. Require per-host false confirmation probability at most $0.01/24$ uniformly under this null, including the triggering rule. Use conservative coverage over the nuisance family, including simulation uncertainty. For example, if an unresolved compact cluster cannot be excluded, do not count the host. This is a design requirement, not an achieved error rate. Mass confirmation establishes host occupation even if the X-rays came from a binary. It does not identify the emitter as the central hole.

**Two different inferential levels.** For the sharp moment calculation one needs actual above-floor accretion labels or a calibrated observation law for them. Measure joint completeness by paired source injection with the two response maps, fit the false-flag table with paired offset apertures, nuclear binary populations and subfloor control hosts, and include persistent sources. Neither visit separation nor offset counts alone justify conditional independence. If false flags are independent of the true pair but correlated across visits, write $r_i$ and $r_{00}$ for their single and joint *absence* probabilities. For OR contamination divide the observed marginal and joint absence probabilities by the corresponding positive $r_i,r_{00}$, then reconstruct the true table by inclusion-exclusion. Propagate calibration intervals before projection. The moment argument still requires conditional independence of the true pair given its common propensity. The mass-confirmed count test below needs neither that assumption nor a particular false X-ray table.

**Operating point.** For example, consider a prospective flag table $(00,01,10,11)=(18,2,2,2)$ with all six unique triggered hosts subsequently mass confirmed. In the ideal case of genuine, clean signals the corresponding population frequencies are feasible with $f=1/3$ and $p=1/2$ in occupied hosts. Adding dark hosts gives any $f$ from $1/3$ to one with the same probabilities. This is an illustration of identifiability, not a confidence interval. Set $a=0$ and $b=1$ when dark or always-detectable sources are allowed.

For the actual design test, if $f\le0.10$ then observing at least six distinct mass confirmations requires at least six occupied hosts or at least one false confirmation. Its probability is at most
$$\sum_{h=6}^{24}\binom{24}{h}0.1^h 0.9^{24-h}+0.01<0.05.$$
This uses only the binomial sampling model for occupancy and the familywise error budget. It excludes a hard zero throughout this bin or any decline to at most 10% **in the selected population**, at that prospective outcome. Dark nuclei preclude a nontrivial upper limit without extra assumptions. If the calibration is unavailable this exclusion cannot be reported. The check gives the exact rational tail and inverts it at 0.04. With uncertain bin membership one must also reserve an error budget for that selection or define the bin by the measured optical quantities, as here.

## Scope

The bound assumes conditional independence between visits and a calibrated response above a chosen black-hole mass floor. The two-visit example is synthetic. Published single-catalog estimates are not reinterpreted as repeated observations.

## Sources

- [Central Massive Black Holes Are Not Ubiquitous in Local Low-Mass Galaxies](https://arxiv.org/abs/2510.05252)

- [Curto and Fialkow (1991), Theorem 4.3 and Remark 4.4](https://hjm.math.uzh.ch/v017n4/0603CURTO.pdf)
- [Brittain and Böhning (2009), §3.2](https://www.personal.soton.ac.uk/dab1f10/Brittain_Boehning.pdf)
- [Royle (2006), §5](https://doi.org/10.1111/j.1541-0420.2005.00439.x)
- [Royle and Link (2006), p. 840](https://pubmed.ncbi.nlm.nih.gov/16676527/)
- [Miller et al., X-ray constraints on local occupation](https://arxiv.org/abs/1403.4246)
