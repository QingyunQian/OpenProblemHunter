# When does the slow presheath pole survive kinetic electrons?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Answer and comparison

**Yes in a matched local stability calculation, with a threshold.** Kinetic electrons can quench a marginal prediction. They need not eliminate the growing low-frequency branch, even at zero relative drift. We can enclose that branch throughout the change from Boltzmann to kinetic electrons without following a numerical solver from one zero to another.

I use the temporal local response of [Sheridan and Baalrud](https://plasmatheory.engin.umich.edu/wp-content/uploads/sites/519/2021/01/SheridanPRE2017.pdf), Section IV, Eq. (20), as the ion model on *both* sides of the comparison. It is their approximation to a sourced, absorbing discharge. The kinetic electron model below is derived by characteristic integration. The target is the low-frequency instability in the [review](https://arxiv.org/abs/1911.06424), in the discussion around Fig. 12. The calculation addresses survival in a local dispersion relation. A local growing wave in a presheath can be convected away.

Use electron Debye length, inverse ion plasma frequency, $c_s=\sqrt{T_e/m_i}$, $T_e/e$ and local density as units. Temperatures are in energy units. Put $E=-\phi_0'$, $\mu=m_i/m_e$, $\theta=T_i/T_e$, $u=u_i/c_s$, $k>0$ and use $\exp(ikx-i\omega t)$. Negative $E,u$ orient ion acceleration and flow towards the left wall. Define the entire function
$$
 Z(z)=i\int_0^\infty \exp(izt-t^2/4)\,dt,\qquad
 Z'=-2(1+zZ).
$$

### Local model and sign of the field terms

Write the dielectric multiplied by $k^2$ as $D=k^2+I_i+I_e$. For the ions put
$$
 S=\theta-iE/k,\qquad z_i=(\omega-ku)/(k\sqrt{2S}),\qquad
 I_i=(1+z_i Z(z_i))/S.
$$
Square roots have positive real part. Indeed Eq. (17) of the source retains the phase $+ikE t^2/2$ on the accelerated backward ion orbit. Integrating the local shifted Maxwellian velocity derivative by parts gives
$$
 I_i=k^2\int_0^\infty t\exp[i(\omega-ku)t-(k^2\theta-ikE)t^2/2]\,dt.
$$
In particular changing $E$ to $-E$ is consequential. The original Boltzmann calculation has $I_e=1$.

Use a locally equilibrated electron population $f_0\propto \exp(\phi_0(x)-v^2/(2\mu))$. Write the electron distribution perturbation as $f_0h$ with density ratio $d=\langle h\rangle_v$. Relax $h$ to its density part at rate $\nu$ (isothermal number-conserving relaxation to a zero-mean bath). With background acceleration $-\mu E$, the linearized equation is
$$
 (\partial_t+v\partial_x-\mu E\partial_v+\nu)h
       =v\partial_x\phi_1+\nu d .
$$
The equilibrium is invariant along the unperturbed orbit. Thus the equilibrium density gradient is included in this equation. The constant-field orbit at lag $t$ has $x'=x-vt-\mu E t^2/2$ and $v'=v+\mu Et$. For the local plane wave, the averaged memory factor is
$$
 W(t)=\exp\{i(\omega+i\nu)t-\mu(k^2+ikE)t^2/2\}.
$$
The velocity-weighted field term integrates to $ik\mu(E-ik)\int tW(t)dt=1+i(\omega+i\nu)\int W(t)dt$ by parts. The return of the density perturbation adds $\nu d\int W(t)dt$. Hence with
$$
 b=k\sqrt{2\mu(1+iE/k)},\quad z_e=(\omega+i\nu)/b,\qquad
 \int_0^\infty W(t)dt=-iZ(z_e)/b,
$$
we obtain
$$
 I_e=d/\phi_1=\frac{1+z_e Z(z_e)}{1+i\nu Z(z_e)/b}
     =1+\frac{\omega Z(z_e)}{b+i\nu Z(z_e)} .
$$
This is a velocity-distribution response, including resonant electrons. In the heavy-ion limit it tends to one. Simply adding $i\nu$ to the frequency without the denominator would lose the static density response.

### Enclosing a growing mode over a continuum of parameters

Fix $(k,\theta,u,E)=(0.09,0.10,-0.20,-0.003)$. At every $\mu\ge1836$ and $0\le\nu\le0.04$ there is exactly one zero, including multiplicity, in
$$
 |\omega-(0.09030+0.00447i)|<0.0026 .
$$
The entire disk grows and oscillates slowly. The assertion holds also with $I_e-1$ multiplied by any number in $[0,1]$.

Here is the certificate. Expand $D_B=k^2+1+I_i$ at the stated center. The [verifier](verify.py) gives outward interval tests using the coefficients of $Z$. On the circle the modulus of the linear term exceeds 0.0814. The constant term is below 0.00681, orders 2 through 8 together below 0.00593 and the tail below $2.2\,10^{-8}$. To reproduce these bounds:

* Let $z$ be the center in the $z_i$ plane, $r=0.0026/|k\sqrt{2S}|$. Compute $Z(z)$ about zero using coefficients $c_0=i\sqrt{\pi}$, $c_1=-2$, $c_{n+2}=-2c_n/(n+2)$ through degree 173. Since $|z|<3$, the two parity tails have successive modulus ratios below $18/174$. The last pair sums to less than $10^{-42}$ in absolute values. Pad each component by $10^{-40}$. Translate by the differential equation, with $p_0=Z(z)$, $p_1=-2(1+z p_0)$, $(j+1)p_{j+1}=-2(zp_j+p_{j-1})$.
* On the unit circle about $z$, the imaginary part is greater than $-1.5$. Completing the square in the Gaussian gives $|Z|\le2\sqrt\pi e^{2.25}$. Apply Cauchy's estimate to the product of the argument with $Z$, whose argument factor has modulus below 4, and multiply by $r^9/[(1-r)|S|]$ for the tail.
* Throughout the disk $\Im z_e>0$ by the sign of $E$, so $|Z(z_e)|\le\sqrt\pi$ directly from its integral. The denominator is nonzero, and
$$
 |I_e-1|\le\frac{0.094\sqrt{\pi}}{0.09\sqrt{3672}-0.04\sqrt{\pi}}<0.031 .
$$

The sum of these errors is smaller than the linear term. Rouché's theorem proves the count and continuation from the Boltzmann pole. The same proof works if the orbit curvature in the electron kernel is set to zero. It even admits additional analytic dispersion errors smaller than 0.037 on the disk, in $D$ units. No such error bound for arbitrary physical discharges is presumed.

## Numerical controls

The following are numerical roots, separate from the interval argument. Keep $\nu=0.04$ when kinetic. The ratio $\nu/(k\sqrt\mu)$ is 0.0104 for protons. Frequencies and rates use $\omega_{pi}$ units.

| $E$ | Boltzmann growth | $\mu=1836$ real frequency | $\mu=1836$ growth | $\mu=72800$ growth |
|---:|---:|---:|---:|---:|
| 0.003 | −0.007083 | 0.086143 | −0.008171 | −0.007255 |
| 0 | −0.001699 | 0.087939 | −0.002716 | −0.001860 |
| −0.001 | 0.000262 | 0.088619 | −0.000724 | 0.000106 |
| −0.003 | 0.004468 | 0.090242 | 0.003557 | 0.004324 |

At the last field, quadrature of the two characteristic integrals at the computed roots gives residuals below $2\,10^{-14}$. Turning off electron collisions changes the tabulated kinetic roots by less than $2\,10^{-5}$. An alternative local prescription freezing the electron velocity derivative like the original ion calculation divides $I_e$ by $1+iE/k$ in the code as a sensitivity test. It gives proton growth 0.00253 at the last field. Only the equilibrium prescription above is used for the theorem.

The numerical neutral crossings in $|E|$ at $k=0.09$ are 0.000869, 0.001351 and 0.000947 respectively for Boltzmann, proton and heavy-ion response. The [output](check.txt) includes $k=0.05$ through 0.13. These are crossings of this branch, without a global extremum or uniqueness claim.

**Drive diagnosis.** For protons at the last field, $\Im I_e(\Re\omega)=+0.02943$ (absorptive sign for a positive-frequency test wave). At the Boltzmann-to-kinetic change the growth decreases. With **zero drift of both species**, the forward root is $0.108263+0.003375i$ while the reverse root is $-0.104172-0.008395i$. Changing $u$ to $-0.7$ lowers the laboratory forward frequency to 0.04519 without removing growth. Even retaining the electron field term alone cannot explain the sign: the positive growth persists for a homogeneous kinetic Maxwellian electron kernel with $E$ retained only on the ion orbit. Removing the field from both responses stabilizes the tested root. Thus inverse electron Landau drive is unnecessary. This branch is acoustically connected to a damped mode. Its energy source and directional selection distinguish it from a current-driven instability.

## Range of the answer

The instability is possible in the local kinetic calculation requested. That does not prove it must occur in a particular laboratory. At the certified point the wavelength is about 70 Debye lengths and the local electron density scale is about 333. The example is only moderately scale-separated. The ion susceptibility freezes the equilibrium velocity derivative and omits gradients, perturbed sources, non-Maxwellian ion structure and wall transit, just as in the baseline dispersion calculation. Corrections to that freezing can compete with field effects. Electrons with strong loss cones, a nonlocal bounce response or a varying temperature require a different kernel. A whole-device test must include those effects and distinguish spatial amplification from a self-sustained oscillation. Neither a Boltzmann-only positive rate nor electronic damping alone decides even the local question.
