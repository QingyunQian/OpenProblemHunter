# Mesh dependence and infrared scatter in a screened active nematic

The two fine resolutions give similar falling slopes across this finite sample. The change in step and the different projections of the initial random field make this a comparison of sampled statistics. It supplies no deterministic discretization bound.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10030#issuecomment-8117322053) identified the short infrared fit and large falling-side mesh dependence.

The earlier fixed-spacing comparison mixed finite-size and resolution effects. The exact balance and the refined finite-window observations are separated here.

## Exact separation of slopes

For each wavevector write $l=\mathbf q/q$, $t=(-l_y,l_x)$ and let $s=t_i\hat\sigma_{ij}l_j$ for the total nonviscous stress. Stokes balance and incompressibility give $\hat u=iqt s/(\xi+\eta q^2)$. With $S$ the angle-averaged spectral density of $s$, the shell spectrum is proportional to
$$
 E(q)=\text{const.}\ \frac{q^3 S(q)}{(1+q^2\lambda^2)^2}.
$$
In continuum Fourier convention with stress covariance $(2\pi)^2\delta(\mathbf q-\mathbf q')S$ after angular averaging, the constant is $1/(4\pi\xi^2)$. Thus the local energy slope is the stress slope plus $3-4(q\lambda)^2/(1+(q\lambda)^2)$. For finite windows substitute the actual least-squares slope of the mobility factor, with identical abscissae and weights. This is an exact regression identity. In particular even a flat stress has slope $5/3$ at $q\lambda=1/\sqrt2$, but can never explain a falling slope below $-1$ by itself. A persistent small-q energy exponent $5/3$ would require an infrared stress singularity of exponent $-4/3$.

## Calculation

I use a two-component traceless tensor $Q_{11}=-Q_{22}=a,Q_{12}=Q_{21}=b$, with $K=\eta=\xi=|\zeta|=1$, so $\ell_a=\lambda=1$. The co-rotational, zero flow-alignment equations in the code are
$$
 (\partial_t+u\cdot\nabla)(a,b)=
 (\partial_x u_y-\partial_y u_x)(-b,a)
 +0.05[\Delta+2(1-4(a^2+b^2))](a,b).
$$
The stress is $-Q-\partial_i Q_{kl}\partial_j Q_{kl}+(Q\Delta Q-\Delta Q Q)_{ij}$ with the first term read componentwise. An isotropic pressure is immaterial. In the solver $A$ is the diagonal difference divided by two, $B$ the symmetric off-diagonal part and $C$ the antisymmetric 12 component. The projected stress is $B\cos2\varphi-A\sin2\varphi-C$. Squaring **after** addition retains the cross correlations. The order amplitude can vanish in this model. See also [work on defect stresses](https://arxiv.org/abs/2411.18214).

The periodic square uses Fourier collocation, circular truncation strictly below half Nyquist (also controlling cubic aliasing), explicit midpoint steps and independent zero-mean Gaussian starting components of standard deviation 0.18 before projection. The mean velocity is zero. Sample every six time units in the second half of a 420 unit run, split into two time blocks. At spacing 1.16 and step 0.25 the last-block rms speeds are about 0.104–0.106 for sizes 96 to 240. This tests steady statistics, not a proof of ergodicity. The solver computes per-mode stress, averaging conjugate multiplicities within eight logarithmic bins, omitting bins with fewer than two stored modes. Use the mean stored radius as the representative wave number. Dividing out the mode count before applying the shell factor avoids interpreting lattice shell multiplicity as extra stress structure. The absolute area factor cancels in slopes.

## Matched-length resolution study

[Added runs](refined.txt) at physical length 111.36. The 144 row is the original [resolution control](trace/check.txt). Each cell contains the earlier and later blocks in that order. IR uses 0.018–0.12 (only three occupied bins), shoulder 0.19–0.44 and fall 0.52–0.90 (eight each for the latter two). Entries are energy slopes except the final stress column.

|grid|spacing|step|seed|IR|shoulder|fall|fall stress|
|---|---|---|---|---|---|---|---|
|96|1.16|.25|81|2.682, 2.872|1.415, 1.521|−2.881, −2.667|−4.607, −4.393|
|96|1.16|.25|227|2.335, 3.118|1.618, 1.934|−2.458, −2.541|−4.184, −4.267|
|144|.7733|.125|81|2.896, 1.063|1.316, 1.792|−4.682, −4.540|−6.408, −6.266|
|160|.696|.125|81|2.775, 2.452|1.797, 1.919|−4.522, −4.294|−6.248, −6.020|
|160|.696|.125|227|3.989, 3.976|1.615, 1.300|−4.168, −4.737|−5.894, −6.462|
|192|.580|.125|81|1.950, 2.448|1.290, 1.347|−4.870, −4.525|−6.595, −6.251|
|192|.580|.125|227|2.764, 1.241|1.288, 1.073|−4.954, −4.742|−6.680, −6.468|
|256|.435|.0625|81|2.979, 1.791|1.301, 1.674|−4.799, −4.951|−6.525, −6.677|
|256|.435|.0625|227|.938, 2.445|1.469, 1.271|−4.984, −4.713|−6.709, −6.439|

At .58 and .435 the four-block falling means are about −4.77 and −4.86, closer than their within-resolution ranges. The corresponding infrared runs span .938 to 2.979. With only three radii no stable low-wave-number fit follows. Even the shoulder changes substantially across blocks. At length 185.6 with spacing .58 (grid 320, step .125, seed 81) the infrared energy slopes from five bins are 3.286 and 3.157, shoulder 1.443 and 1.573, and fall −4.802 and −4.998 with stress −6.514 and −6.711. That single larger-box run cannot establish a cubic range.

The small-box mobility contribution on the falling interval is about +1.726. The negative energy slopes therefore require stress slopes more negative than −1.726 by the regression identity. The measured magnitude depends on resolution. The identity is an accounting relation and does not predict the stress or explain its origin dynamically. I withdraw the earlier quantitative interpretation of the coarse negative slope. Neither the 185.6 nor the 278.4 box is covered by a two-seed continuum sequence.
