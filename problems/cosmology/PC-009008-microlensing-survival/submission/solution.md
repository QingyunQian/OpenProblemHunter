# PC-9008 · A mass-weighted microlensing test of surviving primordial associations and a low-exposure impossibility bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Population signatures that distinguish primordial black-hole formation mechanisms](https://openrsi.foundation/openrsi-physics/commons/p/PC-009008/)

**Full solution**

For matched birth masses I distinguish a weakly associated horizon-peak model from a spatially modulated subhorizon scalar-fragment model using a specified prospective microlensing survey. Duration-dependent retention makes the sample rate proportional to surviving visible mass. The close-pair test has false-positive probability below 3.3% and power above 94% uniformly over the stated accretion, pair-merger and disruption histories. At one two-hundredth of the source exposure and matched mean rates, every 5%-size test of raw angular positions and number has power below 10.5%.

The discriminator is spatial and conditional on explicit population and survival models. The screen, core retention law and survey are prospective inputs, not observational inferences or a universal prediction of Q-ball dynamics. I also prove non-identifiability when the evolved lens populations coincide.

## Answer and identifiability

Yes for some rival formation models, with an important qualification. A useful distinction is **the mass that stays spatially associated per independent formation region**. I give an angular test with size below 3.3% and power above 94% for an explicit prospective survey. Its performance is uniform over a class of merger and accretion histories. I also give a low-exposure impossibility bound and a degeneracy at arbitrarily high exposure.

Clustering by itself cannot uniquely identify a formation channel. A long-wave modulation of the rate of radiation-era peaks could produce the same rich regions as a modulation of scalar fragmentation. Conversely, independent rare subhorizon collapses in a homogeneous scalar phase can produce nearly Poisson positions like those of independent rare horizon-entry peaks. If the two channels induce identical point-process laws for evolved masses, positions and velocities, applying the same microlensing observation kernel gives identical data laws, by integrating that kernel against the common law. No statistic of those data can identify the mechanism in that case. One must specify which predictions differ.

The idea of angular autocorrelation of microlensing events from dark clusters goes back at least to astro-ph/9402027. The calculation below uses duration-dependent random retention to turn the optical-depth weighting into a spatial sampling experiment. This permits a bound in terms of **surviving mass**, including loss of members, unequal masses, repeated events, chance alignments and a detector window. It also permits a comparison with a regime where even optimal tests of the raw angular catalogue have little power.

## Rival birth and evolution models

Use a small flat sky with homogeneous projected statistics, a thin foreground screen at $D_l$ and sources at $D_s>D_l$. A parent is an independent region, translated by a uniform random sky position. Projected parent centres form homogeneous Poisson processes. Marks of distinct parents are independent and translation invariant. The processes extend past the survey edges. The following are coarse-grained stochastic formation and evolution models. The abundances and spatial modulation are inputs. No universal scalar clustering amplitude is assumed.

* In H, high radiation density peaks collapse upon horizon entry. Use the independent rare-peak limit in disjoint horizon patches with no long-wavelength modulation. For example a binomial number of independent rare successes with fixed product of trials and success probability tends to Poisson by its generating function. At the angular resolution of the test allow also local multiple systems and later small associations. Model the resulting independent groups by Poisson parents carrying at most $10\,M_\odot$ of final visible mass per group. Singlets and merging binaries are included. This is a weak-clustering branch of horizon collapse.
* In S, the amplitude or lifetime of a fragmenting charged scalar is modulated in rare extended regions. Each such region contains $10^6$ disjoint subhorizon trials. In a trial an excessive count of scalar lumps, growing during the matter-like interval before their decay, collapses with probability $0.1$. One realization of this threshold prescription takes independent Poisson lump counts with mean chosen to give a 0.1 upper tail at a fixed positive integer threshold. Such a mean exists by continuity and monotonicity. Outside the active regions take the production probability negligible, set to zero here. An active region need not itself be in causal contact at fragmentation. It can be a patch of a pre-existing long-wave spectator fluctuation. Later it can seed a bound group. Use 40 independent active regions on average per survey area. This is a strongly modulated branch of subhorizon collapse.

Both have the same narrow birth mass, idealized as $1\,M_\odot$, chosen by the horizon mass times collapse efficiency in H and the characteristic collapsing lump assembly mass in S. The trials describe threshold selection at a fixed mass scale. The build-up of the scalar field and its modulation are assumptions of the model, independent of any specific supersymmetric mass cutoff. Even the spin laws may be identical here. In S the birth multiplicity $K$ of a parent has mean $10^5$, variance $9\times10^4$ and second factorial moment $10^6(10^6-1)(0.1)^2$. In H with independent singlets it has zero second factorial moment. For a parent surface density $\lambda$ and independent member offsets of density $f$, the excess ordered member-pair density at angular separation vector $r$ is $\lambda E[K(K-1)]\int f(x)f(x+r)\,d^2x$. Indeed different parents give the product of means and the two indices in one parent must differ. This exhibits the predicted spatial difference. The guarantee below does not require independent offsets or a known profile.

Here is the evolution class used to test survival. In either channel allow arbitrary accretion factors from one to 1.2 per original mass, and disjoint pair mergers losing at most 10% of the combined accreted mass, in any proportion. Total final mass per original S parent is at most $1.2 K$ in solar units. For each S region with $K\ge90,000$, with probability at least 0.8 retain descendants of at least two thirds of its original members within a projected core. Count original mass only once, and count a merger in this guarantee through its retained progenitor mass. Include tidal stripping, ejection, spatial spreading and any unusable lenses in the missing part. Require that the retained members' recorded event positions are within $50''$ of the translated centre, allowing for drift and astrometric errors. Thus even after losses the core has at least $0.9(2/3)90,000=54,000$ solar masses in usable individual lenses. A failed region may disperse completely. The retained fraction and probability are model parameters, not estimates from a particular halo simulation. Below I give their general dependence. Early disruption can make a large difference.

## Specified microlensing experiment

Take a $36,000''$ by $36,000''$ survey, i.e. 100 square degrees, 20 years of coverage and $25/64$ monitored stars per square arcsecond. Use
$$\theta_E^2=\frac{4GM_\odot}{c^2}(D_l^{-1}-D_s^{-1})m=\theta_0^2 m,\qquad \theta_0=0.8\ {\rm mas},$$
where $m$ denotes lens mass in solar units. This fixes the distance combination, close to a 10 kpc lens and 50 kpc source. Use relative proper motions $3$ to $6$ mas per year. The single-lens Einstein times $t_E=\theta_E/\mu$ for $1\le m\le2.4$ lie between 0.133 and 0.414 years. Use calibrated detection efficiency $\epsilon=1/2$ on $[0.1,0.5]$ years and zero outside. For the certificate count only lenses with these durations. The usable core must satisfy this window. Take timescale errors negligible and a uniform exposure. This is an idealized prospective survey with a defined selection function, not a measured efficiency curve.

Use the dilute, independent-event approximation. Conditional on the lenses, events are Poisson on distinct tracks, allowing a given lens to have multiple events. For impact parameter below one Einstein radius a lens sweeps out a strip of width $2\theta_E$ and length $\mu T$ in time $T$ for peaks inside the observing interval. With source density $\sigma_*$ its mean detected count is $2\sigma_* T\theta_E\mu\epsilon(t_E)$. Lenses in the core are individually resolved as lenses in the sense of isolated light curves. For scale, $10^5$ solar masses distributed over a disk of radius $40''$ have mean optical depth $10^5\theta_0^2/(40'')^2=4\times10^{-5}$. Diffuse cores of this type are consistent with the low optical depth assumption. An unresolved compact cluster acting as a single lens or strong caustic overlap would require a different kernel.

Independently retain each detected event with probability
$$p(t_E)=a\,t_E/\epsilon(t_E),\qquad a=1\ {\rm yr}^{-1},$$
on the window. This is at most one. By Poisson thinning the retained intensity per lens integrated over its track is
$$2\sigma_* T\theta_E\mu\,a t_E=q m,\qquad q=2\sigma_* T a\theta_0^2=10^{-5}.\tag{1}$$
For any calibrated efficiency the construction works wherever $\epsilon(t)\ge a t$. Thus the count from a whole visible group of mass $M$ is Poisson of mean $qM$, independent of how its mass is partitioned. Velocity cancels. This is the reason the test survives mergers and spin changes within the visibility window. For a distance distribution the same proof uses mass weighted by the known relative lensing geometry. Zeros of the selection function cannot be corrected by this procedure.

## A finite-sample decision with both error probabilities bounded

Reject H in favour of S if **any two retained events** are separated by at most $R=100''$. Preselect this scale. Let $A=(36,000'')^2$. Under H suppose the expected total retained count $L$, including a homogeneous independent Poisson foreground, is at most 50. This admits rate matching, since in S even retaining every final object gives at most $40(1.2)10^5 q=48$ expected PBH events. For example one can choose the H singlet density to match the evolved mean exactly. There need be no information in the mean number.

**False positives.** Different-parent pairs, including independent background events, have expected unordered count within $R$ at most
$$\frac{L^2}{2}\frac{\pi R^2}{A}.$$
This follows by integrating the product intensity over the survey twice and bounding each disk intersection by its full area. For a parent at $x$ with given mark let $s(x)$ be its conditional mean contribution inside the footprint. Its expected number of unordered event pairs at all separations is $s(x)^2/2$ by the Poisson law. Since $s(x)\le q M_H$ with $M_H=10$, integrating over parents costs at most $qM_H L/2$. This term includes repeat events by a single lens. Markov's inequality therefore gives
$$P_H(\mathrm{reject})\le \frac{50^2}{2}\frac{\pi\,100^2}{36,000^2}+\frac{50}{2}\,10q<0.033.\tag{2}$$
More generally the second term can be replaced by half the integrated second moment of $s$. This explicitly indicates when later clustering in H would invalidate the bound.

**True positives.** Discard a $50''$ margin for the calculation of guaranteed parent centres only. By Chebyshev, $P(K<90,000)\le 90,000/10,000^2=0.0009$. The mean number of qualifying interior cores is at least
$$\Lambda=40(35,900/36,000)^2(1-0.0009)(0.8).$$
Each gives a retained count of mean at least $q(50,000)=1/2$, using a conservative round-down. Two events in that core guarantee rejection by the triangle inequality. Applying independent Poisson marking to parents, including their evolution and detections in the mark, gives
$$P_S(\mathrm{reject})\ \ge\ 1-\exp[-\Lambda(1-1.5 e^{-1/2})]>0.943.\tag{3}$$
Extra pairs can only increase this probability. For an arbitrary core law replace the exponent's positive magnitude by the expected number of interior parents times
$$E[1-(1+qM_c)e^{-qM_c}],$$
where $M_c$ is mass meeting the visibility and projected-radius cuts, zero on failure. Thus (3) is a sufficient survival condition. For $q M_c\ll1$ the signal is quadratic in retained core mass. A heavily disrupted population cannot be evaluated by substituting its birth mass.

## When even the unthinned sky loses the distinction

There is a useful converse independent of the close-pair statistic. Consider an experiment with $1/200$ as many monitored sources at the same duration and efficiency. Use all its detected angular positions, with counts, before any randomized retention. The mean per usable lens is now bounded by $q' m$ where $q'=q/40$, since $\epsilon/(a t_E)\le5$ on the calibrated window. Match the mean raw angular intensity of H and S by adjusting the H abundance. Use the independent singlet or small-group null, with no extra foreground for this example. The expected count is below 50 by a wide margin.

For any homogeneous Poisson parent model let
$$D=\int \lambda E[s(x)^2]\,d^2x,$$
now using raw means inside the survey. The single-event parents alone produce a Poisson catalogue by independent marking. The probability of a multiple-event parent is bounded by $D/2$, since each contributes at least one unordered pair. Complete the single-event Poisson catalogue to a Poisson process with the entire mean intensity by adding an independent Poisson process with the missing intensity. Its mean count is at most $D$, since $n\boldsymbol1_{n\ge2}\le n(n-1)$. This couples the data to the Poisson process of matching intensity within total variation $3D/2$. This proof also holds with edges and arbitrary offsets.

For any parent with full-sky expected multiplicity $s_0$, translation invariance gives $\int s(x)\,d^2x=A s_0$ by exchanging the integrals over the footprint and the parent translation. Also $s(x)\le s_0$. Hence $D\le A\lambda E[s_0^2]$. In S, $s_0\le1.2q'K$. In H use $s(x)\le10q'$ and the conservative total mean bound 50. By coupling both to the same homogeneous Poisson law, the total variation between the two angular catalogues is at most
$$\frac32\left[40(1.2q')^2(10^{10}+90,000)+50(10q')\right]<0.055.\tag{4}$$
Every test of the raw sky positions and number with size 5% therefore has power below 10.5% in this rate-matched low-exposure example. The bound does not apply to additional information such as event time scales. Equations (2)–(4) show both a detectable and an effectively invisible regime of the spatial prediction.

## Scope of the astrophysics

The comparison makes predictions conditional on explicit formation statistics and evolution. Neither a large surviving scalar core fraction nor a small associated mass for H follows just from naming a formation channel. Strong late clustering of horizon PBHs, disintegration of scalar groups, or an unmodelled population of correlated stellar lenses can remove the identification. The ideal screen, the time window, the assumed foreground and the independent-event approximation should be replaced by field-specific distance kernels, injections and survival estimates for a real survey. The quantitative guarantees here concern the specified populations and sensitivity. They neither infer a PBH abundance from an existing catalogue nor assert that every scalar model yields clusters.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009008/)

- [PC-009008 in official shard 450](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/450.json) and [earlier GW templates #8197](https://github.com/OpenRSI-Foundation/physics-commons/issues/8197).
- [Scalar fragmentation and lump-number fluctuations](https://arxiv.org/abs/1706.09003) and [radiation-era peak clustering](https://arxiv.org/abs/1906.08978) motivate the two formation branches. Their parameters here are specified independently.
- [Earlier dark-cluster angular test](https://arxiv.org/abs/astro-ph/9402027), [collisional disruption of PBH clusters](https://arxiv.org/abs/2607.09918) and [OGLE efficiency and exposure study](https://arxiv.org/abs/2403.02398) for observational context.
- [Effect of clustering on microlensing constraints](https://arxiv.org/abs/2203.04209).

## Prior work on this problem

The earlier [#8197](https://github.com/OpenRSI-Foundation/physics-commons/issues/8197) studied spin, mass and redshift in parametric gravitational-wave populations and explicitly left microlensing open. Dark-cluster angular correlations are already known, including astro-ph/9402027. I add a mass-proportional spatial sampling rule, finite-exposure error bounds for evolving overlapping-mass populations and a converse for the entire angular catalogue at lower exposure.
