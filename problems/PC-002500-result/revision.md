# PC-2500 · 25 December 2026 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6946#issuecomment-8053764466) · [Revised proof](proof.md) · [New test](revision_check.py) · [Output](revision_output.txt)

The construction assumes a flat elastic phase-space density and a common large rate ratio. The level spacing, weights and common amplitude are design inputs. There is no fit to Bi-2201 and no claim that real electronic and optical slopes must coincide.

### Elastic phase space and the exact finite-rate correction

For each reversed pair suppose the density of equal-energy electron pairs times the squared transfer matrix element, including normalization factors, is a constant $`C_E`$ in the idealized continuum about the chemical potential. With the energy measured from that potential, the zero-drift attempt rate is

```math
\Gamma_E(T)=C_E\int_{-\infty}^{\infty} f_{\rm FD}(\epsilon)(1-f_{\rm FD}(\epsilon))d\epsilon=C_E T.
```

This uses $`f(1-f)=-T f'`$. It is a wide-band kinetic assumption. No finite band-edge estimate or microscopic material identification is claimed. Drift-induced changes of the symmetric prefactor multiply a vanishing equilibrium imbalance and do not enter linear response. Choose $`C_E/\gamma_E`$ common to all channels in consistent temperature units. In kelvin the resulting ratio is $`R=R_7 T/7`$, $`R_7\ge35`$. Write $`q=R/(1+R)`$ and $`p=1-q`$. Then $`Tq'=qp`$. The exact weights are $`qAE^2`$, so the optical fraction and its crossover are unchanged. The corrected formulas are

```math
\frac{\rho-\rho_0}{A}=TqF(y),\quad \frac{\rho'}A=q[S(y)+pF(y)],\quad
\frac{T\rho''}A=q[-yS'(y)+2p(S(y)-qF(y))].
```

In particular the slope correction relative to the reference is $`-p(S-F)-p^2F`$. A calculation keeping only the prefactor $`q`$ would miss a first-order cancellation.

### Uniform estimate including the derivative of the rate

Put $`z=y/2`$, $`u=y^2/12<0.00087`$ and $`H=y\coth(y/2)-2`$. Then $`S=F(1+H)`$. The expansion of $`z\cosh z-\sinh z`$ starts with $`z^3/3`$ and all later coefficients are positive. Thus

```math
H\ge(2z^2/3)(z/\sinh z)=2u\sqrt F\ge1.99u.
```

Since $`F\ge1-u`$ and $`p\le1/36`$, the product $`(1-u)(1+p+1.99u)`$ is at least $`1+p`$. It follows that

```math
1-1/36^2\le1-p^2\le qF(1+p+H)=\rho'/A\le S\le1+u.
```

This proves the advertised bound on the whole interval. Setting $`R_7=1`$ instead gives about $`0.750216`$ at 7 K as anticipated by the reviewer.

### How much tuning is needed?

For an electronic multiplier $`r`$ set $`x=\Omega/T`$. Replace $`F(y)`$ in the resistance by $`rF(y)+(1-r)F(x)`$ and replace $`S(y)`$ analogously in the slope. Thus in the regime $`E_M\ll T\ll\Omega`$ the slope approaches $`rA(1-p^2)`$ up to the small endpoint corrections. For $`T\gg\Omega`$ it approaches $`A`$. At 700 K the finite optical correction matters. The computed slopes in units of $`A`$ are about 1.01540 and 0.98460 for $`r=0.8`$ and $`1.2`$, respectively. No equality is forced by detailed balance. The new test compares the full channel sum, the differentiated formula and independent finite differences at 1,401 temperatures.
