# Bulk phase averaging versus a microscopic momentum correction

There are two contributions to the error. The excitation spectrum sampled by the pulse moves from zero momentum to the small optical momentum along the chain. Also, a long chain samples different carrier phases **under the same envelope**. The second effect need not be small even for $`a/\lambda\ll1`$. I solve one open electronic chain exactly and give a locality criterion for the phase-average interpretation.

## Chain and full coupling

Let the chain lie in the $`yz`$ plane with period $`a`$ and direction cosine $`s>0`$ along $`y`$. Its $`N`$ cells have $`Y_j=as(j-(N-1)/2)`$ for $`0\le j<N`$. Thus $`L_y=(N-1)as`$ and $`p=kas`$. Use one spinless bound electron per neutral cell, confined transversely to a line parallel to $`x`$ through its fixed core. Take no hopping, and couple the electronic displacements by a quadratic interaction. In the absence of light the Hamiltonian is

```math
H_0=\sum_j\left(\frac{P_j^2}{2m}+\frac{m\Omega_0^2 X_j^2}2\right)
 +\frac{mC}{2}\sum_{j=0}^{N-2}(X_{j+1}-X_j)^2 ,
 \qquad C>0,\quad\Omega_0>0 .
```

This is a dispersive periodic bound-electron model with open ends. Exchange between different lines is absent. The field is the prescribed classical external field, with back-action on it neglected.

For charge $`q`$, the cell polarization is the signed line from core to electron. Its integral against the field gives exactly

```math
H_{\rm int}=-q\sum_j X_j E_0 e^{-t^2/\sigma^2}\cos(kY_j-\omega t)
```

after shifting $`t_0`$ to zero. Along each polarization line the field is constant, and there is no moving center or transverse orbital plane. Equivalently the full minimal kinetic term is $`(P_j-q A_x(Y_j,t))^2/(2m)`$. The unitary $`\exp[-iq\sum_j X_j A_x(Y_j,t)/\hbar]`$ removes the entire vector potential there and supplies the displayed scalar interaction. This is the cell-centered multipolar transformation in the constrained model. No spatial Taylor expansion of the illumination was used. Global electric-dipole driving sets all $`Y_j`$ to zero in this interaction.

## Exact finite-size energy

Use any stationary initial state of the undriven oscillators with zero first moments. Each forced normal oscillator gains the squared modulus of the temporal Fourier transform of its force at its positive frequency, divided by $`2m`$. This follows by integrating the linear equation for its complex quadrature. Quantum fluctuations evolve freely around the displacement, giving the same energy increment.

Let $`D`$ be the free-end path Laplacian with edge terms $`(X_{j+1}-X_j)^2`$. Put $`z_j=e^{ikY_j}`$ and

```math
\Omega(d)=\sqrt{\Omega_0^2+Cd},\quad
 u_\pm(d)=e^{-\sigma^2(\Omega(d)\pm\omega)^2/4},\quad
 F=u_-^2+u_+^2,\quad H=2u_-u_+ .
```

In units $`U=\pi q^2 E_0^2\sigma^2/(8m)`$ the absorbed energy per cell is

```math
e_N=\frac{z^\dagger F(D)z+\operatorname{Re}z^T H(D)z}{N},
 \qquad e_{\rm dip}=F(0)+H(0).
```

Indeed each real normal mode sees a sum of a coefficient of $`z`$ times $`u_-`$ and its conjugate times $`u_+`$. The second quadratic form comes from interference. The constant vector is the zero mode of $`D`$, so the dipole answer is independent of $`N`$.

Let $`d_p=4\sin^2(p/2)`$. For $`N\ge2`$ the residual $`w=(D-d_p)z`$ lives only at the ends. There $`w_j`$ equals $`z_j(e^{\mp ip}-1)`$ in left-to-right order, so $`\|w\|^2=2d_p`$, $`z^\dagger w=-d_p`$ and $`z^T w`$ can be of order $`|p|`$ because of the different end phases. Thus for the **transpose** term an additional boundary contribution must be included. Explicitly the finite-to-bulk formula, uniform also for small $`p`$, is

```math
e_N=F(d_p)+H(d_p)\frac{\sin(Np)}{N\sin p}
 +\frac{2H'(d_p)[\cos(Np)-\cos((N-1)p)]}{N}+\mathcal R_N,
```


```math
|\mathcal R_N|\le\frac{d_p}{N}
 \left(|F'(d_p)|+\|F''\|_\infty+\|H''\|_\infty\right).
```

Here the norms are on $`[0,4]`$. Taylor-expand each matrix function at $`d_p`$ in the real orthonormal eigenbasis. Either quadratic form applied to the second-order remainder is bounded by half the sup norm of the second derivative times $`\|w\|^2`$. Summing the phases gives $`z^Tz=\sin(Np)/\sin p`$ and $`z^Tw=2[\cos(Np)-\cos((N-1)p)]`$.

In particular at fixed optical parameters

```math
\lim_{N\to\infty}(e_N-e_{\rm dip})
 =-H(0)+F'(0)p^2+O(p^4),\qquad
 H(0)=2e^{-\sigma^2(\Omega_0^2+\omega^2)/2}.
```

The expansion concerns small $`p`$ after the length limit. A narrow spectrum makes the first term exponentially small. Alternatively averaging the global dipole experiment over carrier phase removes $`H(0)`$ exactly. These two comparisons expose the microscopic momentum correction. Without them, taking the zero-wave-number limit first at fixed length gives zero error, while the reverse order can leave a finite difference. A traveling envelope retarded together with the carrier would be a different pulse specification.

## Numerical crossover

Set $`\Omega_0=1`$, $`C=.60`$, $`\omega=1.18`$, $`s=3/4`$ and $`a/\lambda=1/60`$, so $`p=\pi/40`$. Here is $`100(e_N-e_{\rm dip})/e_{\rm dip}`$, evaluated by the exact finite spectral sum.

|cells|$`L_y/\lambda`$|$`\sigma=.8`$|$`\sigma=6`$|
|---:|---:|---:|---:|
|1|0|0|0|
|6|.0625|−1.523|.843|
|11|.125|−5.147|1.000|
|21|.25|−17.164|1.095|
|41|.5|−44.575|1.145|
|61|.75|−52.585|1.163|
|81|1|−42.977|1.172|
|401|5|−43.406|1.193|
|1601|20|−43.487|1.197|
|16001|200|−43.511|1.198|
|bulk| |−43.514|1.198|

The short pulse's bulk percentage divides into −43.498 from carrier phase and −.0165 from dispersion. For the longer pulse the carrier contribution is below $`10^{-15}`$ percentage points. [The check](check.py) uses the type-II orthogonal cosine transform, with eigenvalues $`4\sin^2(\pi l/(2N))`$ for $`0\le l<N`$. It also integrates the site equations for 1, 11 and 41 sites from $`-9\sigma`$ to $`9\sigma`$. The energies agree to within $`2\times10^{-9}`$ in the stated units. The last output column in the size sweep uses only the first two terms, omitting all boundary corrections.

## A more general sufficient condition

For a bounded finite-range lattice Hamiltonian with bounded on-site dipoles and a translation-invariant bulk initial state, let $`W(\phi)`$ be the infinite-system absorbed work per site for the *uniform* pulse with carrier offset $`\phi`$. Assume the full multipolar coupling of this class is exactly a sum of on-site dipoles times their local fields. Extra magnetic or higher multipole terms would require separate estimates. Suppose open-chain preparations agree locally with the bulk far from the ends, and undriven initial states are stationary. For fixed pulse parameters, the following explains the same distinction without a harmonic spectrum.

Write the absorbed energy as integrated work $`\int\langle\partial_t H_{\rm int}\rangle dt`$ and consider its summand at cell $`j`$. Replace each drive phase by the phase $`\phi_j`$ at this cell. At site $`l`$ the Hamiltonian changes by at most a constant times $`e^{-t^2/\sigma^2}|p||l-j|`$. By Duhamel comparison and the time-dependent Lieb–Robinson bound, the resulting change in local dipole expectation at $`t`$ is bounded by a constant times

```math
|p|\int_{-\infty}^t e^{-s^2/\sigma^2}
 \sum_l |l-j|\,e^{v(t-s)-\mu |l-j|}\,ds .
```

Multiplication by the Gaussian pulse derivative envelope and integration gives $`O(|p|)`$ uniformly in size. The same comparison with a constant phase difference proves Lipschitz continuity of $`W`$. Local convergence to the driven bulk follows by first restricting to finite time and finite neighborhoods, then removing those restrictions by the same locality and Gaussian tail estimates. Cells near the ends have vanishing relative weight. The full per-cell energy is therefore the average of $`W(\phi_j)`$ up to $`O(|p|)+o_N(1)`$. Averaging a Lipschitz periodic function on this grid differs from its phase integral mean by $`O(|p|+1/(N|p|))`$, by comparison to the integral over the sampled interval. Rational phase steps can leave discrete sampling effects.

Thus a sufficient condition for microscopic control at large size is that $`W(0)`$ equal the phase average to the required accuracy. The harmonic example gives a sharper power and exhibits the obstruction when that condition fails. No universal bound independent of spectral response or pulse duration follows from wavelength separation alone.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
