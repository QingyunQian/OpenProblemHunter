# Research session · PC-8623

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:57:53 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/431.json) · PC-008623

Consider an incompressible two-dimensional Navier–Stokes flow in a periodic square with small-scale hyperviscosity and cubic drag −β|u|²u. The forcing mixes a linear amplification of velocity modes in a narrow wave-number band with random stirring at similar scales. Let γ be the weight of the linear term, with weight 1−γ for the stochastic term. In the stationary vortex gas and crystal, each tripolar vortex has a central vorticity extremum and two opposite-sign satellites. Define the vortex radius by the first zero of the azimuthally averaged vorticity profile centered on the core. Explain why that radius decreases with increasing γ over the observed branch and why the aligned ensemble-averaged core in the crystal at γ = 0.05 is closer to circular than in the gas at γ = 0.5. The theory should account for the trend in these profile observables under changing forcing at fixed dissipation.

## 2027-01-01 19:16:59 UTC · Literature search and source inspection

```text
vortex crystal radius forcing gamma cubic drag tripolar dynamics random amplification stationary
site:github.com/OpenRSI-Foundation/physics-commons "PC-8623" solution
https://arxiv.org/abs/2308.08789
https://arxiv.org/abs/2408.02844
Polar vortex crystals: Emergence and structure (https://www-pord.ucsd.edu/wryoung/reprintPDFs/polarVortexCrystals.pdf#page=8)
PHYSICS OF FLUIDS **19**, 085103 (2007) (https://yakari.polytechnique.fr/Django-pub/documents/guegan2007rp-1pp.pdf#page=1)
PNAS   RESEARCH ARTICLE   EARTH, ATMOSPHERIC, AND PLANETARY SCIENCESOPEN ACCESS (https://pordlabs.ucsd.edu/wryoung/reprintPDFs/polarVortexCrystals.pdf#page=8)
Physical hydrodynamics - Guyon E., Hulin J.-P., Petit L., Mitescu C.D. - 2001 (https://djvu.online/file/r7A0s8RR7TUvO)
Microsoft Word - Aref_et_al_AAM_39_JWP.doc (https://www.ideals.illinois.edu/items/299/bitstreams/2121/data.pdf#page=13)
Stable and unstable monopolar vortices in a stratified fluid (https://electronicsandbooks.com/edt/manual/Magazine/J/Journal%20of%20Fluid%20Mechanics/1996%20Volume%20311/S0022112096002595.pdf#page=27)
UC San Diego (https://escholarship.org/content/qt1p87c157/qt1p87c157.pdf#page=9)
Particle trapping in vortex crystals (https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/particle-trapping-in-vortex-crystals/BB5EE5A9B1EE2B49C7CB49BAC6ABAEF9)
```

## 2027-01-01 19:30:50 UTC · Primary source terms

```text
https://arxiv.org/pdf/2308.08789
radius, circular, profile
```

## 2027-01-01 19:36:39 UTC · Literature search and source inspection

```text
tripolar vortex radius linear forcing turbulence phase transition vortex gas gamma hyperviscosity size forcing
https://arxiv.org/html/2308.08789v1
J. Fluid Mech. (2022), vol. 952, R4, doi:10.1017/jfm.2022.935 (https://par.nsf.gov/servlets/purl/10432676#page=11)
The vortex gas scaling regime of baroclinic turbulence (https://pmc.ncbi.nlm.nih.gov/articles/PMC7060697/)
A Quantitative Scaling Theory for Meridional Heat Transport in Planetary Atmospheres and Oceans (https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2020AV000362)
Stable and unstable monopolar vortices in a stratified fluid (https://electronicsandbooks.com/edt/manual/Magazine/J/Journal%20of%20Fluid%20Mechanics/1996%20Volume%20311/S0022112096002595.pdf#page=27)
Nonlinear Processes in Geophysics (2002) 9: 333–339 (https://npg.copernicus.org/articles/9/333/2002/npg-9-333-2002.pdf#page=2)
Laboratory experiments on the tripolar vortex in a rotating fluid (https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/laboratory-experiments-on-the-tripolar-vortex-in-a-rotating
Polar vortex dynamics on gas giants: Insights from 2D energy cascades (https://pmc.ncbi.nlm.nih.gov/articles/PMC12849701/)
rsc16-rev-source-veps.dvi (https://research-repository.st-andrews.ac.uk/bitstream/handle/10023/10411/rsc16_rev_source_veps.pdf%3Bjsessionid%3D2650F8A849B23BCB8A539116D6F30CAA?sequence=1#page=7)
```

## 2027-01-01 19:42:41 UTC · Literature search and source inspection

```text
"vortex" "crystal" "γ" tripolar radius 2D turbulence competing forcing van Kan Linkmann
https://arxiv.org/abs/2308.08789
Polar vortex crystals: Emergence and structure (https://authors.library.caltech.edu/records/red95-axt58)
Polar vortex crystals: Emergence and structure (https://pmc.ncbi.nlm.nih.gov/articles/PMC9170063/)
Polar vortex crystals: Emergence and structure. (https://pubmed.ncbi.nlm.nih.gov/35442776/)
UC San Diego (https://escholarship.org/content/qt1p87c157/qt1p87c157.pdf#page=2)
UNIVERSITY OF CALIFORNIA, SAN DIEGOOn the Dynamics of Inviscid Relaxation in 2D Fluids and (https://nnp.ucsd.edu/pdf_files/SCHEC_THESIS_3.PDF#page=149)
PNAS   RESEARCH ARTICLE   EARTH, ATMOSPHERIC, AND PLANETARY SCIENCESOPEN ACCESS (https://pordlabs.ucsd.edu/wryoung/reprintPDFs/polarVortexCrystals.pdf#page=3)
Polar vortex dynamics on gas giants: Insights from 2D energy cascades (https://pmc.ncbi.nlm.nih.gov/articles/PMC12849701/)
Polar vortex crystals: Emergence and structure (https://www.researchgate.net/publication/360087839_Polar_vortex_crystals_Emergence_and_structure?_tp=eyJjb250ZXh0Ijp7InBhZ2UiOiJzY2llbnRpZmljQ29udHJpYnV0aW9u
```

## 2027-01-01 19:50:42 UTC · Literature search and source inspection

```text
"From a vortex gas to a vortex crystal" "radius" forcing shielded tripolar gamma radius of vortex core turbulence van Kan satellite hyperviscosity
https://arxiv.org/pdf/2308.08789v2
Two-Scale Vortex Construction in Multiscale Systems (https://www.emergentmind.com/topics/two-scale-vortex-construction)
Numerical simulation of tripolar vortices in 2D flow (https://www.researchgate.net/publication/223292903_Numerical_simulation_of_tripolar_vortices_in_2D_flow)
Two-dimensional turbulent condensates without bottom drag (https://www.researchgate.net/publication/390470885_Two-dimensional_turbulent_condensates_without_bottom_drag)
Particle trapping in vortex crystals (https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/particle-trapping-in-vortex-crystals/BB5EE5A9B1EE2B49C7CB49BAC6ABAEF9)
Content listing (https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/listing?pageNum=184)
Particle trapping in vortex crystals (https://multimediafluids.uam.elogim.com/core/journals/journal-of-fluid-mechanics/article/particle-trapping-in-vortex-crystals/BB5EE5A9B1EE2B49C7CB49BAC6ABAEF9)
au:Knobloch_E in:nlin - SciRate Search (https://scirate.com/search?q=au%3AKnobloch_E+in%3Anlin)
Engine List 2 - Atomic Rockets (https://www.projectrho.com/public_html/rocket/enginelist2.php)
```

## 2027-01-01 19:52:39 UTC · Manuscript and verification notes

## A forcing-dependent internal mode

A change in random orientation alone cannot explain a shape difference after correct alignment. Consider fluctuations of the satellite distance. On the core scale use $g_s(x)=\exp(-|x|^2/(2s^2))$ and vorticity
$$
\omega(x;b)=g_s(x)-\tfrac12[g_s(x-b)+g_s(x+b)] .
$$
Overall amplitude is fixed or independent of the offset. The circulation and first moment vanish for every $b$. The two satellites enforce shielding. We neglect images and other cores on the fitting scale. The central curvature is negative in both directions for nonzero offset.

Test the approximation that a stable relative displacement mode in a corotating frame has drift $-\kappa(\gamma)b$ plus a rotation and isotropic stirring of amplitude $(1-\gamma)\sqrt{2D}$. This is an overdamped linear projection, with $\kappa$ a relaxation rate including the fixed dissipation and any projected amplification. A rigid rotation, even with angular speed depending on radius, does not change the radial stationary law. The two-dimensional stationary density is Gaussian with per-axis variance $s^2 z$,
$$
z=\frac{D(1-\gamma)^2}{s^2\kappa(\gamma)} .
$$
This follows by balancing radial diffusion against drift. The normalization of $D$ uses forcing **amplitude** weighting. A noise power weighting would have only one factor of $1-\gamma$. For fixed $s,D,\kappa$ the variance at 0.5 divided by that at 0.05 is $100/361$. With varying relaxation rate a decrease still follows if $\kappa(0.5)/\kappa(0.05)>100/361$. The mode model permits measurement of $\kappa$ from conditional radial drift, independently of the mean vorticity profile.

## Radius and alignment calculated separately

Angular averaging commutes with rotating each snapshot to its own satellite axis. Hence the mean radial profile is the central Gaussian minus its convolution with the offset law,
$$
\bar\omega(r)=e^{-r^2/(2s^2)}-\frac{1}{1+z}e^{-r^2/(2s^2(1+z))}.
$$
It has exactly one positive zero $R$ with
$$
R^2/(2s^2)=(1+z)\log(1+z)/z.
$$
The derivative of the right side is $(z-\log(1+z))/z^2>0$. If instead averaging individual first zeros, set $x=|b|^2/(2s^2)$. For an individual field the zero solves $\log I_0(r|b|/s^2)=x$. It too increases with $|b|$. Indeed $\log I_0(y)/y^2$ is decreasing by the product $I_0(y)=\prod_j(1+y^2/j_{0,j}^2)$ over positive zeros of $J_0$, since each log term divided by $y^2$ decreases. Thus $y^2/\log I_0(y)$ increases. The Rayleigh distributions are stochastically ordered, giving the same sign for either radius convention.

For ellipticity align $b$ with the first axis **before** averaging. In units $s^{-2}$ the positive magnitudes of the core curvatures are
$$
H_1=1-(1-2x)e^{-x},\qquad H_2=1-e^{-x}.
$$
Since $x$ is exponential of mean $z$, the average of $e^{-x}$ is $1/(1+z)$ and that of $xe^{-x}$ is $z/(1+z)^2$. The ellipticity of the mean defined by the difference over the sum of the averaged curvatures is
$$
{\cal E}=1/(2+z).
$$
Thus as the noise amplitude falls, satellites stay closer and distort the aligned core more strongly even as the first zero moves inward. The test without a fitted rate is to substitute $z=1/{\cal E}-2$ in the radius formula for the mean profile, with $s$ measured from the individual lobes. A narrow non-Rayleigh distribution of separations, strong width changes, or an ellipticity exceeding one half would invalidate the corresponding predictions. The Gaussian tail and circular central lobe are closure choices, not conclusions about the microscopic forcing.

Checked cancellation of circulation, the first-zero derivative, alignment before averaging the Hessian and the forcing amplitude ratio. The radius of the angular mean differs from the average of individual zeros. Their monotonicity has separate derivations.

## 2027-01-01 19:57:57 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:

```

## 2027-01-01 19:57:48 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18708. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 19:58:43 UTC · Scope after checks

A joint forcing-dependent prediction of both profile observables from a stochastic collective coordinate, distinguishing displacement fluctuations from orientation smearing.

Checked cancellation of circulation, the first-zero derivative, alignment before averaging the Hessian and the forcing amplitude ratio. The radius of the angular mean differs from the average of individual zeros. Their monotonicity has separate derivations.
