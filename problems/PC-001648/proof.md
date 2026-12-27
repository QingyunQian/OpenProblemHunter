# A stress-resolved crossover in a frictional active nematic

I find a near-cubic low-wave-number band and a distinctly shallower rising shoulder in the **same** steady-state samples. I also find a substantial resolution dependence on the falling side. This is a controlled model comparison to the discrepancy in [Alert et al., Sec. 4.3.1](https://arxiv.org/abs/2104.02122).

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

## Measured slopes

Here are the paired stress and energy slopes from the final time block. Columns give $q$ ranges, and parentheses give $(S,E)$ exponents.

| grid | 0.018–0.12 | 0.07–0.26 | 0.19–0.44 | 0.52–0.90 |
|---|---|---|---|---|
|96|(-0.10,2.87)|(-0.51,2.40)|(-1.16,1.52)|(-4.39,-2.67)|
|160|(-0.02,2.97)|(-0.36,2.55)|(-0.99,1.69)|(-4.49,-2.78)|
|240|(-0.52,2.47)|(-0.17,2.75)|(-0.81,1.86)|(-4.46,-2.74)|
|160, second seed|(-0.09,2.90)|(-0.23,2.69)|(-1.14,1.54)|(-4.41,-2.70)|

The infrared column resolves 3, 5, 7 and 5 populated bins. At 240 the earlier time block gives $(0.20,3.19)$ in that window. The infrared scatter is substantial, but the flattening of the stress relative to the shoulder is visible. At 160 the mobility contributes about 2.68 on the rising shoulder and 1.71 on the falling one. The stress therefore accounts quantitatively for both the reduction toward $5/3$ and the much larger change to a negative slope. Merely increasing the domain does not turn a fit at fixed $q=0.19$–0.44 into a cubic fit.

The [resolution control](trace/check.txt) at the same length as grid 96 uses grid 144 and half the time step. It gives rising shoulder 1.79 but falling slope −4.54 in the last block, with stress slope −6.27. Thus assigning a universal $-8/3$ law to the falling band is particularly unsafe. The largest box has not been rerun in a continuum sequence; the coarser fixed-cutoff change of size and the separate resolution change answer different questions. This calculation supports a finite-window crossover and quantifies the stress required. It does not establish a thermodynamic exponent or a converged fit to every parameter of the original simulation.
