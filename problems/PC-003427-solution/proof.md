# Hydrogen trapping and conditional reentrance in a reduced pinned screw-core model

The sensitivity analysis compares all four quoted binding ranges and two H1 counting hypotheses. The shear diagram below uses only the original three basins. No unconstrained structural response to pressure is inferred.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9273#issuecomment-8107588403) requested the H1 and uncertainty tests and pointed to the earlier [hydrogen-induced stability change, Section II](https://arxiv.org/abs/1912.09313).

I obtain an easy-core, hard-core, easy-core sequence as hydrogen activity increases. The intermediate phase arises because a reservoir can fill the strongest hard-core site while leaving its two weaker partners nearly empty. A resolved shear favoring the hard core expands this interval on **both** sides. The calculation below is a construction in an explicitly specified reduced material model with relaxed endpoint energies. Whether unconfined dislocations in experimental iron show the same sequence requires additional material information.

## Physical inputs and allowed relaxation

Consider a pinned, straight $`1/2[111]`$ screw in bcc iron with a coherent core over many periods $`b`$. Compare candidate core structures per period. Take $`a=2.86`$ Å, $`b=\sqrt3 a/2`$, and take the displacement between adjacent easy and hard triangle centers to be $`d=\sqrt2 a/3`$ from the triangular projection of the [111] columns. The pinning channel allows a collective displacement $`d q`$ in this direction for $`-.15\le q\le1.15`$, with easy and hard positions at 0 and 1. Beyond these two positions a restraining energy $`600\,\mathrm{dist}(q,[0,1])^2`$ meV per period applies. The constraint specifies the segment environment and precludes indefinite work by glide. A freely gliding infinite line under shear has no global displacement equilibrium.

Use the endpoint estimates in [Itakura et al., Sec. 3 and discussion of the three E1/E2 basins](https://arxiv.org/pdf/1304.0602). Relative to the easy core the hard core costs 40 meV per $`b`$. Three representative sites each bind by 256 meV in the easy structure. They transform into one H0 site of 390 meV and two H2 sites of 189 meV in the hard structure. The values refer to the constrained core with internal relaxation and include the source's hydrogen zero-point estimates. The three-basin approximation follows their comparison of equal populations. It resolves one H per basin and omits other microstates and H–H interactions between basins. At equal fixed occupancy the total change in binding would be zero.

Here both occupancy and core position re-equilibrate. Define $`s=\sin^2(\pi q/2)`$ and interpolate the **relaxed** empty-core cost and insertion free-energy preferences in meV by

```math
E_c=40s,\qquad B_0=256+134s,\qquad B_2=256-67s .
```

These functions model an adiabatic surface, using the reduced coordinates of the relaxed core. In atomic-coordinate terms, for each occupied subset and fixed $`q`$ the energy is assumed harmonic in remaining displacement coordinates about their relaxed positions at that $`q`$ and occupancy. Writing these coordinates as $`y`$, the extra term is $`(y-y_*)^T K(y-y_*)/2`$ with a positive matrix independent of configuration after subtracting bulk vibrational contributions. Its minimum is zero and its Gaussian free energy is common. The approximation allows the internal coordinates to adjust and only the collective core displacement remains to be minimized. This is an interpolation assumption about already minimized energies, without new first-principles relaxations or a prediction of atomic coordinates. The hard position can be unstable in the absence of H. No second stable well is imposed between 0 and 1.

## Stress and reservoir conventions

Take tensile stress positive, $`p=-\operatorname{tr}\sigma/3`$ and let $`\tau`$ in GPa be the resolved shear with Peach–Koehler force $`\tau b`$ per unit length along positive $`q`$. The work per repeat is $`w\tau q`$ where $`w=6.241509074 b^2 d=51.62294`$ meV/GPa with the lengths above in Å. The table uses pure shear, $`p=0`$. Use a common H insertion volume $`V_b`$ in host and traps and zero difference of bare core formation volumes in this model. This sets direct differential hydrostatic binding shifts to zero, isolating the structural effect. For a hydrostatic superposition use the host interstitial insertion free energy

```math
g_b(T,p)=g_b(T,0)+p V_b,\qquad x=\mu_H-g_b(T,p),\qquad h=k_B T,
```

with pressure-volume products converted to the same energy units. A specified example is $`V_b=2`$ Å$`^3`$ as a model input, giving a shift of 12.483 meV per GPa in the chemical potential required to keep $`x`$ fixed. No linear host shear shift is included. Independent bulk interstitials have occupancy $`\theta_b=[1+\exp(-x/h)]^{-1}`$.

For a gas reservoir in equilibrium with atomic H,

```math
\mu_H=\tfrac12[\mu_{H_2}^{\circ}(T)+h\log(f_{H_2}/f^\circ)].
```

Thus a value $`x_i`$ in the diagram corresponds to $`f_i/f^\circ=\exp[(2x_i+2g_b-\mu^\circ_{H_2})/h]`$. This gives absolute fugacity once the host solubility reference is supplied. I report activity ratios that cancel it. Gas fugacity and hydrostatic stress need separate inputs even when a mechanical boundary condition relates them.

## Map

Relative to the empty easy structure, the excess grand potential per $`b`$ is

```math
\Omega(q)=40s+600\,\mathrm{dist}(q,[0,1])^2-w\tau q
-h\log(1+e^{(x+B_0)/h})-2h\log(1+e^{(x+B_2)/h}).
```

Minimize over $`q`$ on both halves of the allowed interval and take the lower value, retaining both at a tie. This is a coherent structural comparison. A finite segment thermally fluctuating between the structures rounds the crossing. For each minimizing configuration the occupancy and same-load site preference obey

```math
\theta_j=\frac1{1+e^{-(x+B_j)/h}},\qquad
\bar n=\theta_0+2\theta_2,\qquad
h\log\frac{\theta_j(1-\theta_b)}{(1-\theta_j)\theta_b}=B_j .
```

The three-site excess relative to three host interstitials is $`\bar n-3\theta_b`$. In the coherent limit the effect of a single additional H on $`q`$ within a phase vanishes. At a transition report both sets of site preferences.

The table gives the lower and upper $`x`$ values in meV of the hard-like region. The easy-like structure minimizes outside. The full occupancies and coordinates at both boundaries are in [output.txt](output.txt).

| T in K | shear −.2 GPa | no shear | shear +.2 GPa |
|---:|---:|---:|---:|
|200|−340.32, −212.01|−351.56, −204.32|−363.31, −195.89|
|300|−340.61, −211.30|−354.13, −200.44|−368.48, −188.57|
|400|−338.73, −213.25|−355.88, −198.19|−373.82, −182.19|
|500|−332.93, −219.30|−355.56, −198.41|−378.09, −177.45|

At 300 K without shear, the lower transition raises $`\bar n`$ from .066 to .804. The upper transition raises it again from 1.782 to 2.687. At $`x=-300`$ the hard structure has occupancies .970 and .0135 on the strong and each weak site, respectively. At fixed $`x=-205`$ reversing shear from −.2 to +.2 GPa changes the selected site preferences from about (256.02,255.99,255.99) to (389.98,189.01,189.01) meV. Occupancy **falls** from 2.634 to 1.699 as the best trap strengthens. There is no change of the number of available sites or bulk solubility in this shear test.

## Why two crossings, and how the loading shift was tested

Write $`F(s)`$ for the terms depending only on $`s`$. Its second derivative is minus a sum of positive occupation variances times squared binding slopes divided by $`h`$. Hence it is strictly concave for finite $`x,T>0`$. At zero shear the minimum is at 0 or 1 in $`s`$. Both empty and saturated sites leave the hard structure 40 meV above the easy one, since $`390+2(189)=3(256)`$. Intermediate activity rewards the spread of binding strengths.

For the tabulated shears, write $`G`$ for the minimum in the hard half minus that in the easy half. Every hard-half $`s`$ is at least every easy-half $`s`$. The sign of $`\partial_s\bar n`$ is the sign of

```math
\theta_0(1-\theta_0)-\theta_2(1-\theta_2).
```

The logistic variance decreases with distance from zero argument. The sign is positive throughout the interior for $`x<-289.5`$, negative for $`x>-256`$. Consequently $`G`$ decreases on the left and increases on the right by $`\partial_x\Omega=-\bar n`$, using one-sided derivatives at a change of minimizer. The only shared $`s`$ is at $`q=.5`$, which cannot minimize on both halves since $`\Omega''(.5)<0`$. At both extremes of $`x`$ even the cheapest hard-half cost is at least $`20-1.15w|\tau|>0`$ relative to $`q=0`$.

Throughout the intervening interval $`[-289.5,-256]`$, $`F(0)-F(1)>22.5`$ meV for each tabulated temperature. The check samples every .1 meV and subtracts .15 meV for the gap's Lipschitz bound of 3. For any easy-half position, concavity gives $`F(s)-F(1)\ge(1-s)(F(0)-F(1))`$ and $`(1-q)/(1-s)\le1.22`$. For nonnegative $`q\le.5`$ this uses $`s\le q`$, and for negative $`q`$ use the endpoint bounds. Hence even unfavorable tilt cannot make an easy-half point beat $`q=1`$ there. This proves that the two boundaries exhaust the tabulated slices.

[check.py](check.py) locates crossings using local minimizations and verifies signs .001 meV on each side on an independent mesh of 6,000 intervals per half. The upper second-derivative bound $`2(600)+(40+134)\pi^2/2`$ follows by concavity in $`s`$. At an interior minimum it bounds excess at the nearest mesh point by that constant times squared mesh pitch over eight, below .0000031 meV. Endpoints are included. The smallest sampled sign margin is above .00042 meV. This check is in floating point. The code also compares against explicit sums of all eight microscopic occupancies.

Differentiating equality of the minimized grand potentials predicts

```math
\frac{dx_i}{d\tau}=-w\frac{q_H-q_E}{\bar n_H-\bar n_E}.
```

At zero shear and 300 K the predictions are −69.98 and +57.03 meV/GPa. Re-minimizing at ±.001 GPa gives −69.98 and +57.03 to two decimals. Applying +.2 GPa instead moves the two transition fugacities to .329 and 2.506 times their zero-shear values.

## Zero-shear uncertainty and extra sites

At zero shear the original free energy is concave in s apart from the nonnegative exterior penalty. Its minimum occurs at an endpoint, also after varying individual binding inputs. This allows a direct comparison without resolving narrow wells. Set $z=\exp[(x+E)/h]$, where E is the common easy binding, and $a_i=\exp[(H_i-E)/h]$. The easy partition polynomial is $(1+z)^3$. For the hard core multiply $(1+a_2 z)^2$ by one of the following.

* The original three basins give $1+a_0z$.
* A single central occupancy shared by H0 and three symmetry-related H1 alternatives gives $1+(a_0+3a_1)z$.
* Independent occupancy gives $(1+a_0z)(1+a_1z)^3$.

The middle model treats the three H1 realizations as competing for the central occupancy, with strong local exclusion. The third removes that exclusion. Both retain the two outer H2 occupations of the original comparison. These are sensitivity tests with different capacities. A single-H table cannot determine a multiple-H exclusion energy. For the extended zero-shear models one may interpolate the **endpoint grand potentials** linearly in s with the same exterior penalty, preserving endpoint minimization. These alternatives do not change the shear interpolation used for the original three basins.

The hard endpoint wins where the hard polynomial exceeds $e^{40/h}(1+z)^3$. Positive-root crossings in x (meV) follow below. Two entries delimit the hard interval. A single entry starts a hard interval extending to larger x.

|T (K)|three basins|central exclusion|independent|
|---:|---:|---:|---:|
|200|−351.56, −204.32|−352.55, −203.56|−358.34|
|300|−354.13, −200.44|−359.57, −194.70|−370.16|
|400|−355.88, −198.19|−370.22, −178.90|−384.68|
|500|−355.56, −198.41|−383.54, −151.34|−401.16|

At 300 K use the [Table 1 and Fig. 6 inputs](https://arxiv.org/pdf/1304.0602), in meV, $E=256\pm32$, $H_0=390\pm32$, $H_1=322\pm32$, $H_2=189\pm57$. Vary each up and down in turn and also test all corners together. In the original model, changing H2 to 246 or E to 224 removes the return transition. The saturated hard-minus-easy difference $40+3E-H_0-2H_2$ changes sign already at 209 for H2 or 242.67 for E. At the nominal values with central exclusion, the H1 multiplicity subtracts $h\log[1+3e^{(H_1-H_0)/h}]$ from this saturated difference. With independent H1 sites the extra capacity drives the difference to minus infinity. At the 16 uncertainty corners the counts with zero, one and two crossings are respectively (4,6,6) in the original model (H1 duplicates each corner), (2,6,8) with central exclusion and (0,16,0) with independent H1. These are scenarios, not probabilities. The bare cost remains fixed at 40 meV. See [uncertainty.py](uncertainty.py) and [all individual shifts](uncertainty.txt) for floating-point root checks.

## Limits on interpreting iron

The small numerical root error does not imply precise material prediction. Perturbing only the H0 endpoint by −32 or +32 meV, the scale of its source uncertainty, changes the zero-shear 300 K window to about [−316,−235] or [−388,−146] meV. Correlated uncertainties, additional H sites, direct elastic dipoles, interactions, site phonons, pinning and nonuniform line states could change the topology further. [Recent atomistic work on straight screw cores](https://arxiv.org/abs/2606.26782) treats a much richer configuration set and emphasizes easy cores for solubility. The test here compares a differential loading prediction to fully re-minimized configurations in a stated model. It does not establish an experimental hard-core interval or an embrittlement law.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
