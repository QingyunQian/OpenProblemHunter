# Time-dependent flux contrast in a six-level MQDT example at two coupling strengths

The ladder spans u about 0.24–2.56, omitting about 24% of thermal weight. The width independence of the narrow-line contribution to the thermal mean is known from Frye and Hutson after Eq. (4) and Xu and Bohn after Eq. (19). Compare [weak.py](weak.py) and [weak.txt](weak.txt) with the original run for an independent rerun of the coupling control.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9020#issuecomment-8103129018) suggested the weaker coupling and highlighted the earlier width-independence results of Frye and Hutson and Xu and Bohn.

## Spectra and matching

Use $`u=E/(k_BT)`$ and time unit $`\hbar/(k_BT)`$, with $`k_BT/E_\beta=.02`$ in the van der Waals units of Xu and Bohn. I choose six molecular levels $`e_j=.4j+\xi_j`$, $`j=1,\ldots,6`$, with independent uniform $`\xi_j\in[-.16,.16]`$. A uniform random subset of size $`m`$ belongs to the strongly coupled nuclear-spin manifold and the rest to a weak manifold. This is a finite jittered ladder, with no other poles or background phase. It specifies a statistical example rather than a molecular fit.

With $`r=\nu_{\rm weak}^2/\nu_{\rm strong}^2>0`$, take $`f_j=1`$ or $`r`$ according to membership, and

```math
W_j=\sqrt{\frac{.24 k_BT}{\pi}\frac{f_j}{\bar f}}\,Z_j,\qquad
 \bar f=(m+(6-m)r)/6,\quad Z_j\sim N(0,1)
```

independently conditional on the groups. This fixes the total *expected* coupling strength. All comparisons use identical levels, standard normals and assignment permutation. The uniform case has $`f_j=1`$.

Use the threshold matching in Eqs. (5)–(9) of the source. With wave number in inverse van der Waals lengths $`k=\sqrt{.02u}`$ and mean length $`\bar a=.4779887975`$ in van der Waals lengths, set

```math
K_s=-\sum_j\frac{.24(f_j/\bar f)Z_j^2}{u-e_j},
 \quad A=\bar a k,\quad G=(1/3-\bar a^2)k^2,\quad
 z=1+(G+iA)K_s,\quad S=z/z^* .
```

This is exactly the Cayley transform of $`A K_s/(1+G K_s)`$. The free reference has $`S=1`$. I use these threshold functions as the model throughout the thermal integral.

## Avoiding the narrow-line bias

Almost surely all residues are positive. For $`u>0`$, $`z`$ cannot cross the negative real axis between poles since $`\operatorname{Im}z=0`$ implies $`K_s=0`$. At each pole $`\arg z`$ drops by $`\pi`$. A continuous scattering phase is therefore

```math
\theta=2\arg z+2\pi\sum_j {\bf1}_{u>e_j},\qquad
 Q/(\hbar/k_BT)=\theta'(u).
```

The prime is the derivative of the *continuous* phase. For a differentiable weight $`p`$ vanishing at the integration ends,

```math
I(p)=\int p\,\theta'\,du
 =2\pi\sum_{e_j\ \mathrm{inside}}p(e_j)-\int p'(u)\,2\arg z\,du.
```

Use the usual endpoint term $`[p\,2\arg z]`$ if required. This exactly accounts for phase winding even if a direct grid misses a line. The thermal average is $`I(p)`$ for $`p=2\sqrt{u/\pi}\,e^{-u}`$. In particular shrinking an isolated positive residue to zero does not generally remove its winding in the integral. Setting it identically to zero removes the pole and is a different experiment.

## Spatial lag and flux

Specify the incoming packet in the free radial channel, with the common reflection sign suppressed. Use the real energy-normalized envelope

```math
F(u)=\sqrt{8/[3(b-a)]}\sin^2(\pi(u-a)/(b-a)),\quad a<u<b,
```

zero elsewhere, with $`[a,b]=[.2,2.6]`$. In length units $`\hbar/\sqrt{2\mu k_BT}`$ the outgoing asymptotic packet is

```math
\psi_S(X,t)=\int_a^b\frac{F(u)S(u)}{\sqrt{4\pi\sqrt u}}\,
            e^{i\sqrt u X-iut}\,du.
```

The free packet uses the identical envelope and unit $`S`$. Position in momentum representation is $`i\partial_{\sqrt u}`$. Thus the outgoing spatial centroid lags the free one by $`2I(\sqrt u\,F^2)`$, at equal times after free extrapolation. Dividing by the mean speed $`2\int\sqrt u\,F^2du`$ gives the centroid delay in the same time units as the thermal result. This weighting differs from a fixed-position mean arrival time.

For a flight-time reference common to all spectra, propagate the *asymptotic outgoing* field back in the free channel to $`X=0`$. This is a reference plane, not the physical origin inside the interaction. With $`J_p(t)=\int u^p F S e^{-iut}du`$ the signed probability current there is

```math
j_S(t)=2\operatorname{Im}(\psi_S^*\partial_X\psi_S)
       =\operatorname{Re}(J_{1/4}J_{-1/4}^*)/(2\pi).
```

It integrates to one. This is a coherent profile, so no assumption of independent exponential arrival times is required.

## Distribution and tail

The formulas define the entire distribution by pushforward of the stated levels, Gaussian draws and permutation. The following are Monte Carlo estimates on 640 paired spectra. SD denotes sample standard deviation. The three quantiles are for the thermal average.

| $`m,r`$ | thermal mean | SD | 10%, 50%, 90% | centroid mean | centroid SD |
|---|---:|---:|---|---:|---:|
| uniform |12.2314|.2360|11.9244, 12.2447, 12.5283|15.5518|1.5782|
|3, 1/4|12.2318|.2395|11.9102, 12.2431, 12.5340|15.5572|1.5965|
|3, 1/64|12.2325|.2451|11.9064, 12.2429, 12.5382|15.5585|1.6321|
|1, 1/64|12.2351|.2647|11.8875, 12.2614, 12.5612|15.6062|1.7408|
|5, 1/64|12.2308|.2374|11.9215, 12.2339, 12.5383|15.5690|1.5970|

Mean current, per unit scaled time, with no arbitrary normalization of the tail:

| $`m,r`$ | 0 | 10 | 40 | 160 | 640 | 2560 |
|---|---:|---:|---:|---:|---:|---:|
| free |.25659|1.79e−6|1.30e−9|2.59e−14|1.32e−16|4.41e−21|
| uniform |.15063|.01486|.002133|1.072e−4|4.164e−6|1.356e−7|
|3, 1/4|.15417|.01431|.001818|1.093e−4|4.495e−6|1.558e−7|
|3, 1/64|.16088|.01446|.001056|5.686e−5|4.642e−6|3.099e−7|
|1, 1/64|.18828|.00568|.000464|7.826e−5|6.962e−6|3.332e−7|
|5, 1/64|.15396|.01532|.001828|8.827e−5|4.124e−6|1.866e−7|

For equal populations and $`r=1/64`$, the paired thermal change is $`.00110\pm.00273`$ and the centroid change $`.00664\pm.01817`$ (one standard error). The paired flux change at 40 is $`-.001077\pm.000084`$, and at 2560 it is $`(1.742\pm.165)10^{-7}`$. Thus at fixed expected total strength the late profile resolves a hierarchy that neither mean delay resolves. Weaker lines place less probability at intermediate times and retain some of it much later. The total winding contribution explains the stability of the integrated delays. These are finite-time effects, without a universal tail exponent claim.

## Resolution

The [code](check.py) uses ten-point Gauss panels with extra boundaries at dyadic distances down to $`2^{-32}`$ on either side of each pole. The packet has 899 additional uniform intervals, resolving even the final oscillatory phase. Repeating 50 spectra with order 16 and about twice the uniform resolution changed reported integrals by less than $`10^{-11}`$ in absolute units. The thermal integral ends at 40 with the endpoint included. Beyond that all poles are behind the contour and integration by parts bounds the omitted part by $`4\pi p(40)`$. On the first 96 paired spectra, narrowing the packet to $`[.6,2.2]`$ changes the uniform and equal-population $`1/64`$ currents at 2560 from $`(1.16,2.92)10^{-7}`$ to $`(1.19,2.72)10^{-7}`$. The [output](output.txt) includes all paired standard errors. Quadrature checks and sampling errors have different purposes. Neither measures uncertainty in the assumed level statistics.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
