# Payload-dependent coatings under pillar-side and flat-side illumination of two solar gratings

The first calculation uses pillar centres and illumination of the relief. The second uses left edges and illumination of the flat side. Only the former follows the source geometry.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9251#issuecomment-8107197451) identified the placement and illumination differences and supplied a comparison value near 355 nN.

## Pillar-side illumination and centered positions

For the geometry shown in [Figs. 1 and 3 and Table 2, D](https://arxiv.org/pdf/2306.14093), take .38 and .10 as **centres**. The pillars occupy [.30,.46] and [−.02,.22] modulo 1.50 µm. Illuminate the pillars first. The uniform film now covers the **flat exit face** of the substrate. Keep the band, optical constants and masses below fixed. [pillars.py](pillars.py) implements this second ordering. Run it as for check.py and compare [pillars.txt](pillars.txt).

Use the modal definitions below. The terminating reflection seen below the relief is $\rho=r_d A^2$, with effective admittance $Y=Y_s(1-\rho)/(1+\rho)$ in the sheet. All uniform-layer factors are diagonal. Denote the grating phase by C and its forward amplitudes at the upper surface by a. At the lower surface the backward amplitudes are $Ga$, with
$$
 G=(YW+V)^{-1}(V-YW)C,\qquad U=W+WCG,\qquad P=V-VCG .
$$
Indeed $Y W(C+G)=V(C-G)$. Matching to incident vacuum gives
$$
 a=(Y_0U+P)^{-1}2Y_0e_0,\qquad r=Ua-e_0,\quad
 t=t_d A(1+\rho)^{-1}W(C+G)a .
$$

|film (nm)|reflected fraction|reflected force|transmitted force|total nN/m²|free acceleration|with 5 g/m²|
|---:|---:|---:|---:|---:|---:|---:|
|0|.27477|28.78|326.57|355.35|416.33|60.71|
|40|.24848|27.81|347.27|375.08|398.32|63.13|
|80|.20970|13.61|381.23|394.85|383.43|65.48|
|120|.19872|5.48|395.29|400.78|358.51|65.51|
|160|.20112|13.51|383.97|397.48|329.59|64.05|

The last two columns are in µm/s². In particular 416.33 is an **acceleration**. The bare force for a square metre is about 355 nN, 15% below the published 416 nN. The earlier flat-incident, shifted structure gives 317 nN, about 24% below. I cannot resolve the remaining force discrepancy from the rounded source parameters and the optical inputs here. These are predictions for the stated dispersion model.

At 5,600 frequencies and maximum order 32, the upper envelope including bare is bare below .73205 g/m², 80 nm to 4.83705, then 120 nm. Compare the intersections by the formula below. The nominal 40 to 80 tie at .73043 occurs before the bare to 40 tie at .73351. If coating is mandatory choose 40 below .73043, then 80 and 120 at the stated switches. The 160 nm candidate loses to 120 throughout. At equality either tied design maximizes acceleration. At 2,800 frequencies the 80 to 120 switch is 4.8353 and 4.8357 at orders 24 and 32. The corresponding bare to 80 ties are .7257 and .7321. The 40 nm window with bare allowed is particularly sensitive to angular resolution and a very narrow interval cannot be excluded. The last spectral doubling changes the five forces by under .006 nN/m² at order 32. Both polarizations pass the flux test and a 173-frequency reflected geometry reverses the force. No precision beyond these convergence checks is claimed.

## Comparison geometry with illumination of the flat face

Everything below this heading refers to the separate design with the indicated **left edges**.

For the shifted flat-incident grating the best coated sail at zero payload has a 40 nm film and loses to bare. At 5 g per square metre of payload and supports, the best is 80 nm and beats bare. The crossover for any film to beat bare is near 0.80 g per square metre. This includes changes in reflected and transmitted diffraction *and* added mass.

## Design, materials and illumination

Reuse the widths, heights and period of [Srivastava et al., Table 2](https://arxiv.org/pdf/2306.14093), with the following explicit placement, illumination side and material assumptions. Lengths here are micrometres. The period along $`x`$ is 1.50. The two rectangular nitride pillars occupy [.38,.54] and [.10,.34], each .62 high, infinite in $`y`$, mounted on a .11 nitride sheet. Illuminate at normal incidence from the flat sheet side in vacuum. The added film is continuous on that planar incident face. Take nitride density $`3100\,\mathrm{kg/m^3}`$ as a design input. The areal mass is

```math
\sigma_0=3100\,10^{-6}\left(.11+.62\frac{.16+.24}{1.50}\right)
=0.00085353\ldots\ \mathrm{kg/m^2}.
```

The placement and optical model above define the comparison independently of any rounded force or mass in Table 2.

Permit one bulk-like fused silica matching layer of 40, 80, 120 or 160 nm. The index lies near the geometric mean of the substrate and vacuum indices. The intensity reflectance integrated over the band decreases for every allowed layer. Use [density 2.203 g/cc](https://www.crystran.com/optical-materials/fused-silica-sio2/), giving added mass $`2.203\,10^{-6}t`$ in $`\mathrm{kg/m^2}`$ for $`t`$ in nm. Use transparent-band real-index fits to measured data, neglect absorption and assume bulk optical constants for the coating. Write $`\epsilon=1+\sum A\lambda^2/(\lambda^2-B^2)`$ with vacuum wavelength in micrometres. The coefficient pairs are

- [Silicon nitride, Luke et al.](https://github.com/polyanskiy/refractiveindex.info-database/blob/main/database/data/main/Si3N4/nk/Luke.yml) $`(3.0249,.1353406)`$ and $`(40314,1239.842)`$.
- [Fused silica, Malitson](https://raw.githubusercontent.com/polyanskiy/refractiveindex.info-database/main/database/data/main/SiO2/nk/Malitson.yml) $`(.6961663,.0684043)`$, $`(.4079426,.1162414)`$ and $`(.8974794,9.896161)`$.

Both laws cover the full band. The coating family is finite. The results assume flat interfaces, ideal periodic tiling and negligible edge forces. Film porosity or different dispersion would require a new calculation.

Use the source's 5770.2 K Planck spectrum at 1 AU,

```math
I_\nu=(R_\odot/r)^2\frac{2\pi h\nu^3}{c^2(\exp(h\nu/k_BT)-1)}
```

with $`R_\odot=6.957\,10^8`$ m and $`r=149597870700`$ m. The 200–900 THz irradiance is about 1121.745 W per square metre. Both designs receive identical light with equal TE and TM weights.

## Full grating solve

Use time dependence $`e^{-i\omega t}`$ and positive $`z`$ along the incident beam. Write $`X_{mm}=m\lambda/\Lambda`$ and $`q_{jm}=\sqrt{\epsilon_j-X_{mm}^2}`$ with nonnegative real and imaginary parts in uniform layer $`j`$. In the pillar region let $`E,B`$ be the convolution matrices of $`\epsilon(x),1/\epsilon(x)`$. These use exact Fourier coefficients of each interval, a width fraction times a sinc and a phase at the interval center. The scalar expansion variable is $`E_y`$ for TE and $`H_y`$ for TM. Continuity matches this variable and its normal derivative divided by $`ik_0`$ for TE or by $`ik_0\epsilon`$ for TM.

For a forward mode write the matching pair as $`(W,V)`$ and its normalized propagation constant as $`l`$. Maxwell's equations give for TE

```math
(E-X^2)W=l^2 W,\qquad V=lW.
```

For TM use the inverse rule for the transverse flux,

```math
(I-XE^{-1}X)W=l^2 BW,\qquad V=lBW.
```

The inverse arises because $`\epsilon^{-1}\partial_x H_y`$ is continuous at vertical material jumps, so the discontinuous derivative is expanded as $`\epsilon`$ times that flux. Backward modes have opposite $`V`$. Use the decaying phase factor $`\exp(ik_0 l\, .62)`$ from the appropriate face for each direction. Match both faces to obtain reflection and transmission matrices $`R,S`$ for incidence from nitride into the relief with vacuum on the far side.

The uniform film at the other interface gives diagonal reflection and transmission $`r_u,t_u`$ from vacuum and $`r_d,t_d`$ from nitride. For example, with admittance $`q`$ for TE and $`q/\epsilon`$ for TM, $`r_{ij}=(Y_i-Y_j)/(Y_i+Y_j)`$ and $`t_{ij}=1+r_{ij}`$. With labels 0, 1, 2 for vacuum, film, sheet, and film phase $`D`$, use

```math
r_u=(r_{01}+r_{12}D^2)/(1+r_{01}r_{12}D^2),\quad
t_u=t_{01}t_{12}D/(1+r_{01}r_{12}D^2).
```

Reverse the stack for $`r_d,t_d`$. With sheet phase $`A`$, solve

```math
v=(I-r_d A^2 R)^{-1}A t_u e_0,\qquad
r=r_u e_0+t_d A Rv,\quad t=Sv.
```

This includes internal reflections and evanescent coupling. Bare uses zero film phase thickness.

For unit incidence, vacuum powers are $`R_m=\operatorname{Re}q_{0m}|r_m|^2`$, $`T_m=\operatorname{Re}q_{0m}|t_m|^2`$. In the desired positive $`x`$ direction the force per area follows from the loss of photon momentum,

```math
F_x/A=-\frac1c\int I_\nu\,\frac12\sum_{\mathrm{TE,TM}}\sum_m X_{mm}(R_m+T_m)\,d\nu.
```

Reflected orders carry the same sign of lateral momentum as transmitted orders with the same $`m`$. All propagating orders, up through $`|m|=4`$ near the blue edge, are included. Zero order contributes to the flux audit.

## Finite family optimum

Force columns below are nN per square metre. Accelerations in the final two columns are micrometres per second squared at the indicated extra payload plus support densities in g per square metre.

| film nm | sail g/m² | reflected fraction | reflected force | transmitted force | total | $`a(0)`$ | $`a(5)`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
|0|.85353|.2737|1.94|315.22|317.17|371.59|54.18|
|40|.94165|.2421|.25|333.05|333.30|353.96|56.10|
|80|1.02977|.2016|−1.05|351.99|350.94|340.79|58.20|
|120|1.11789|.2033|.52|342.41|342.93|306.77|56.05|
|160|1.20601|.2144|−1.17|326.53|325.36|269.78|52.43|

With the table units, divide total force by sail mass plus payload $`p`$ directly. The last two films are dominated by 80 nm at every $`p\ge0`$. Two remaining rows $`i,j`$ tie at

```math
p=(F_i\sigma_j-F_j\sigma_i)/(F_j-F_i).
```

Among coated candidates choose 40 nm below about .724 and 80 nm above it. With bare allowed, 40 nm would first beat bare around .878, already past the switch to 80 nm. Hence the overall optimum is bare up to about .801 and 80 nm thereafter, with equality at the crossover.

## Numerical controls

[check.py](check.py) implements a midpoint frequency rule and symmetric Fourier truncation. The final run uses 5,600 frequencies and 65 orders in each layer. Each polarization and thickness conserves flux within $`10^{-9}`$ at sampled frequencies. Mirroring the unit cell reverses force within $`10^{-7}`$ nN per square metre on the separate 173-frequency check.

| frequency samples | largest absolute order | bare force | 80 nm force | bare to 80 nm tie |
|---:|---:|---:|---:|---:|
|1400|12|320.657|353.704|.8566|
|1400|20|317.114|350.769|.8071|
|2800|24|317.149|350.915|.8018|
|2800|32|317.174|350.945|.8017|
|5600|32|317.165|350.941|.8014|

The last angular refinement at 2,800 frequencies and last spectral doubling change all five forces by less than .04 nN per square metre each. These are empirical convergence checks. Do not use the last digits to discriminate extremely close payloads. Detailed output prints film thickness, sail density, reflected fraction, reflected and transmitted force, separate TE and TM forces, and acceleration at $`p=5`$.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
