# A metallic plane can turn off the plasmon instability but raise the mixed-channel transition

Analytical comparison in a specified weak-coupling pole and two-shell model. Includes a fixed-sheet-density confinement calculation and a multiband criterion. No unique material-specific shift follows from sheet density and gate distance alone.

For a representative transfer with bare dimensionless repulsion $`u`$, plasmon energy $`\Omega`$ and upper scale $`E`$, the plasmon-only transition exists precisely for $`u^2\log(E/\Omega)>1`$. It decreases under proximity screening on a stated interval. Adding a fixed low-shell attraction permits the opposite sign even at fixed confinement. The loss of oscillator strength alone does not give the sign of the total shift.

## Isolate the metal first

Hold the sheet charge, dielectric background and transverse wave function fixed. For a grounded ideal plane at distance $`d`$, images give $`V_d(q)=2\pi e^2(1-e^{-2qd})/(\varepsilon q)`$ in Gaussian units. For $`qd\ll1`$ this tends to $`4\pi e^2d/\varepsilon`$. In a number-conserving compressibility pole take positive Matsubara polarization $`\Pi=\nu c^2q^2/(\omega^2+c^2q^2)`$, $`\nu c^2=n/m`$. At one representative nonzero transfer (a narrow angular patch with its normalization absorbed in the model), put $`u=\nu V_d`$ and $`\Omega_0=cq`$. Then

```math
\nu W=u/(1+V_d\Pi)=u-\frac{u^2}{1+u}\frac{\Omega^2}{\omega^2+\Omega^2},\qquad \Omega=\Omega_0\sqrt{1+u}.
```

The ungated square-root collective dispersion at small $`q`$ becomes acoustic. Moving the metal nearer lowers both the pole energy and its attractive subtraction $`\lambda_p=u^2/(1+u)`$. At fixed $`d`$ the pole may approach the continuum where this sharp-mode approximation loses accuracy.

## Exact comparison within two logarithmic shells

Use a constant repulsion $`u`$ between both shells, with subtraction $`\lambda_p+\lambda_b`$ only between low-shell states. Write $`L=\log(E/\Omega)>0`$ and $`l=\log(1.13\Omega/T)`$. Eliminating the high gap from $`\Delta_H=-u(l\Delta_L+L\Delta_H)`$ gives

```math
1=l k,\qquad k=\lambda_b+\frac{u^2}{1+u}-\frac{u}{1+uL}.
```

For $`k>0`$ the answer is $`T_c=1.13\Omega e^{-1/k}`$ and otherwise there is no instability. Here $`\lambda_b`$ is an optional competing attraction in the same low window.

For $`\lambda_b=0`$, $`k=u(u^2L-1)/[(1+u)(1+uL)]`$. For $`0<u\le1.2`$ on the paired side,

```math
k'=1-(1+u)^{-2}-\frac{1+u^2/[2(1+u)]}{(1+uL)^2}
>\frac{2u-u^4/[2(1+u)]}{(1+u)^2}>0.
```

Thus stronger screening suppresses this transition, including its prefactor. If the ungated $`u_\infty`$ exceeds a threshold root $`u_c`$ in this range, the crossing distance is $`-\log(1-u_c/u_\infty)/(2q)`$. A nearby gate need not appreciably affect a mechanism concentrated instead at $`qd\gg1`$.

With another attraction, $`k'(0)=-1`$. The logarithmic slope of $`T_c`$ at zero is $`1/2-1/\lambda_b^2`$, negative for weak attraction. Here screening helps by removing residual repulsion. At $`E/\Omega_0=50`$ and $`\lambda_b=0.22`$, reducing $`u`$ from 0.10 to 0.03 raises $`T_c/\Omega_0`$ from 0.00203 to 0.00662 even as the pole subtraction drops by an order of magnitude. For plasmon pairing alone reducing $`u`$ from 0.9 to 0.3 switches the instability off. These are comparisons at identical sheet density.

## Confinement control and a separate sign test

Even dual gates holding $`n`$ fixed can change the displacement field. A soluble confinement proxy is a well of effective width $`b`$ with hard walls at $`z=0,b`$ and metal at $`-d`$. Use $`\psi_i=\sqrt{2/b}\sin(i\pi z/b)`$ and $`E_i=\pi^2\hbar^2 i^2/(2m_z b^2)`$. If the total two-dimensional density of states per occupied band is $`\nu`$, solve

```math
n_i=\nu(\mu-E_i)_+,\qquad \sum n_i=n.
```

The second band enters at $`n/\nu=3E_1`$. For $`n/\nu=4`$ and $`E_1`$ falling from 2 to 1, the occupations in units of $`\nu`$ change from $`(4,0)`$ to $`(3.5,0.5)`$. This changes $`k_{Fi}`$ and the dynamic polarization even at unchanged total density. In the density interaction replace the image factor by

```math
\int dz\,dz'\,|\psi_i(z)|^2|\psi_j(z')|^2[e^{-q|z-z'|}-e^{-q(2d+z+z')}].
```

For pair transfer use the transition densities $`\psi_i^*\psi_j`$ and their conjugates instead. Recompute poles with the occupied bands in the dielectric matrix. For a common low shell in density-of-states symmetrized pair space and diagonal high logs $`L_i`$ cut by actual band edges, the same elimination gives

```math
K=\Lambda_b+\Lambda_p-(I+U L)^{-1}U.
```

Use its largest positive eigenvalue for $`k`$. With unequal lower windows use the eigenvalue-one condition on $`\sqrt l K\sqrt l`$ with band-specific low integrals. A shallow subband cannot automatically be assigned a full Fermi-surface logarithm.

Even keeping the old diagonal, a second diagonal $`b_2`$ and transfer $`j`$ raise a screened first diagonal $`a`$ above a reference eigenvalue $`k_0>\max(a,b_2)`$ exactly when $`j^2>(k_0-a)(k_0-b_2)`$ at a common cutoff. This follows by evaluating the two-band characteristic polynomial. Hence experimental isolation of the image effect requires matching subband populations and wave functions, or subtracting their calculated change. A measured sheet density alone supplies neither.

## Context and sources

The low-density plasmon mechanism and gate question are motivated by Ruhman and Lee, arXiv:1605.01737. I give a sign and threshold test including the change of the retardation logarithm, and separate confinement and occupation effects. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2215) · [arXiv 1605.01737](https://arxiv.org/abs/1605.01737)
