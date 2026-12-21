# Nuclear occupation at specified mass floors in a five-host dynamical sample

[PC-2280](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2280) · Qingyun Qian and Huai-Ming Yu · Partial result

## What is estimated

We withdraw the previous prospective six-in-24 operating point and its assumed joint error allowance. No qualifying null calibration was available. We replace it with a reanalysis of a named, already observed dynamical sample. The estimand is the realized fraction of these galaxies with a nuclear black hole of mass at least $m$, conditional on explicit mass ranges. We report a sensitivity analysis with no nominal confidence level. It does not turn literature errors into validated coverage.

### Selection and measurements

Use the five named early types in Nguyen et al. (2018), §3. Their parent check uses the updated nearby galaxy catalogue, distance within 3.5 Mpc, numerical Hubble type $T\le0$, and total stellar mass proxy from $K_s$ light with mass-to-light ratio approximately one, between $5\times10^8$ and $10^{10}$ solar masses. We freeze their list, including the companion systems, without requiring X-ray emission, a black-hole detection, or a second visit. Use weight one per galaxy and normalize within each bin. There is no assumption of independent draws across galaxies in a group. The five galaxies are a historical finite frame. There is no extrapolation to another group, a complete modern volume, or later morphologies.

For subdivision only, use the reported photometric stellar proxies in Nguyen et al. (2018), Table 4, and the NGC 404 stellar proxy in Greene, Strader and Ho, Table 4. These are heterogeneous measured labels. Split strictly below $10^9$ versus at least $10^9$ solar masses. In particular the rounded M32 proxy belongs to the latter. All entries below are in solar masses, with the host column in millions.

| Galaxy | Host proxy | Working nuclear range | Source of nuclear estimate |
|---|---:|---:|---|
| NGC 404 | 850 | 170000–960000 | Davis et al. (2020), molecular gas |
| NGC 205 | 974 | 100–102400 | Nguyen et al. (2019) |
| M32 | 1000 | 1500000–3100000 | Nguyen et al. (2018), default JAM |
| NGC 5206 | 2400 | 357000–737000 | Nguyen et al. (2019) |
| NGC 5102 | 6000 | 759000–1096000 | Nguyen et al. (2019) |

The nuclear ranges are arithmetic endpoints of the reported asymmetric errors (Davis 99% and the Nguyen $3\sigma$ summaries). No Gaussian or simultaneous interpretation is made. The 2019 estimates use stellar population spectroscopy to revise stellar mass-to-light maps in the dynamical fits. NGC 404 uses the later gas-based result, with molecular mass included in the potential. The earlier NGC 404 upper limit in the review is not silently combined as an independent measurement. The assumption that the fitted central masses represent black holes rather than another unresolved component is substantive. Stellar remnants, a nuclear cluster, the point-spread function, stellar mass normalization, inclination and gas motions can change the mapping. We vary or discard ranges below.

### Exact finite-frame identification

For working mass intervals $[l_i,u_i]$ in a bin of size $N$, take a multiplicative sensitivity factor $r\ge1$ and permit up to $k$ **arbitrary** invalid intervals in that bin. For a positive floor $m$ define
$$
 L=\#\{i:l_i/r\ge m\},\qquad H=\#\{i:r u_i\ge m\}.
$$
Every integer count from $\max(0,L-k)$ to $\min(N,H+k)$ is feasible and no other count is. Without failures each straddling interval permits both outcomes. Endpoints are attained by assigning all lower or all upper masses. To go below $L$ spend a failure on each required positive to be removed, allowing zero. Above $H$ spend a failure on each additional positive. Thus even a mass infinitesimally below the inclusive floor cannot be treated as a forced detection from a straddling interval. Divide by $N$ to get the fraction. These are pointwise sharp bounds under the rectangular model. With $k=0$ the two entire curves are attained simultaneously at the endpoint vectors. With a single global failure budget across bins, charge the required violations across bins jointly.

For $r=1,k=0$ the recovered **counts** are

| Floor | Lower stellar bin (2) | Higher stellar bin (3) | All (5) |
|---:|---:|---:|---:|
| 100000 | 1–2 | 3 | 4–5 |
| 130000 | 1 | 3 | 4 |
| 1000000 | 0 | 1–2 | 1–2 |

At one million only M32 is forced and NGC 5102 straddles. In particular the data give no positive lower bound in the lower stellar bin at that floor. In the named sample a zero lower bin is compatible with the one-million floor, yet impossible at 130000 under the displayed inputs. The latter witness is NGC 404, so a strict cutoff excluding all represented hosts below $10^9$ is incompatible with these fixed labels and ranges. Neither result discriminates a universal population cutoff from a gradual trend.

### A floor band and its failure points

For every
$$
 102400 r < m \le 170000/r
$$
the same four galaxies are forced and NGC 205 excluded. This band exists exactly for $r^2<170000/102400$. At $r=5/4$ it is $(128000,136000]$. This is a data-derived stability range of the deterministic count, not a pre-registered discovery threshold. The factor is a stress test, with no assertion that it bounds instrumental errors. At the one-million floor this same widening admits NGC 404 and gives one to three of five.

Three further challenges quantify sensitivity.

* Allow one arbitrary failed mass interval. At 130000 the all-host count widens to 3–5 and the lower bin can have zero qualifying nuclei. No trigger or contaminant assumption can repair that single-host fragility without new information.
* Take the hull with older estimates. Include zero through 150000 for NGC 404 (Greene et al., Table 4) and zero through 70000 for NGC 205 (Nguyen 2018, §6.1.2). Include the older default JAM ranges for NGC 5206 and 5102 (Nguyen 2018, Table 6). The 130000 count becomes 3–4, including 0–1 below the host split. This is a check of documented model changes, not a bound on all systematics.
* Keep the five names but let each stellar proxy move by a factor from 0.8 to 1.25. At 130000 the nonempty low bin can have fraction zero or one. For instance retain only NGC 205 there or retain only NGC 404. Even in the original parent mass and distance screen there were 17 galaxies including the 12 later types. Leaving these 12 completely unmeasured gives only 4–16 of 17 at the same floor and base inputs.

The pressure to choose the most favorable mass floor is avoided by reporting the full interval rule, its endpoints and the original million-solar-mass comparison. The code enumerates all binary assignments at every break and in every intervening region under all possible failure counts. We make no claim of a new dynamical detection.

### Why no calibrated trigger claim survives

All five enter from the optical frame, so sample entry for this calculation is unchanged by arbitrarily weak accretion, a completely dark population or false nuclear X-ray matches. We neither infer a mass from a flag nor count an X-ray non-detection as empty. At fixed mass one may assign any joint distribution to the two X-ray flags without changing these deterministic bounds. Conversely without an emission or false-source model a given flag distribution can be produced at any occupation by assigning the same flag law to all categories. The two-visit calculation below is a separate conditional statement and is not used to shrink the empirical intervals.

A uniform false-confirmation constraint is especially restrictive near the floor. If the law of the entire measurement record (including selection and calibration data) is continuous in total variation as a mass tends to $m$ from below, then the probability of any fixed confirmation event at $m$ is the limit of its below-floor probabilities. A uniform 0.01 bound below $m$ limits the power at the boundary to 0.01 and at an alternative to 0.01 plus its total variation distance from the boundary law. This follows from the event definition of total variation. A recovery calculation at a single well-separated alternative cannot establish the original promise. We have no joint coverage validation for these instruments and claim no such error guarantee.

## Separate conditional X-ray model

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

For the positive measure of occupied objects on $[a,b]$ the moments are $(f,\mu,s)$. Positive semidefiniteness of the two-by-two moment matrix and $(a+b)\mu-s-abf\ge0$ are the degree-two Hausdorff conditions of Curto and Fialkow (1991), Theorem 4.3 and Remark 4.4. The lower ratio is the equal-marginal version of the two-source bound in Brittain and Böhning (2009), §3.2. Heterogeneous detection and false declaration are established occupancy issues (Royle 2006, §5 and Royle and Link 2006, p. 840). The application here is to bound a mass-defined occupation curve after explicit contaminant correction when the response is independently specified.


## Sources

- [Nguyen et al. (2018), §3, Tables 4 and 6, §6.1](https://arxiv.org/pdf/1711.04314)
- [Nguyen et al. (2019), revised dynamical estimates](https://arxiv.org/abs/1901.05496)
- [Davis et al. (2020), NGC 404 molecular gas dynamics](https://arxiv.org/abs/2007.05536)
- [Greene, Strader and Ho, Table 4 and discussion of dynamical samples](https://arxiv.org/pdf/1911.09678)

- [Central Massive Black Holes Are Not Ubiquitous in Local Low-Mass Galaxies](https://arxiv.org/abs/2510.05252)

- [Curto and Fialkow (1991), Theorem 4.3 and Remark 4.4](https://hjm.math.uzh.ch/v017n4/0603CURTO.pdf)
- [Brittain and Böhning (2009), §3.2](https://www.personal.soton.ac.uk/dab1f10/Brittain_Boehning.pdf)
- [Royle (2006), §5](https://doi.org/10.1111/j.1541-0420.2005.00439.x)
- [Royle and Link (2006), p. 840](https://pubmed.ncbi.nlm.nih.gov/16676527/)
- [Miller et al., X-ray constraints on local occupation](https://arxiv.org/abs/1403.4246)
