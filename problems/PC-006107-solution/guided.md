# A solvable constrained-row model

**Partial result for prescribed rows.** The equal horizontal projection of the pitch and the vertical guides are inputs. Anisotropy, hyperuniformity and a freely sliding state already occur under these constraints with $`V=0`$. In the all-inactive slider below **all pair energies vanish**. The nontrivial effect of the potential is to produce a competing registered phase and the entropy-driven transition. For a different model with an unconstrained configurational measure see [the revised solution](proof.md).

## 1. Particles and interaction

Use $`M`$ columns on a horizontal circle of length $`Ma`$, $`N`$ rows with open ends vertically, and positions

```math
(ia+s_j,\ jb+Y+u_{ij}),\qquad
0\le i<M,\quad 0\le j<N .
```

The constraints are equal projected pitch $`a`$ within a row and guides of half-width $`h`$ with spacing $`b>4h`$. Integrate the offsets $`s_j`$ with Haar probability on $`\mathbb R/a\mathbb Z`$ and each $`u_{ij}`$ independently with $`d\mu=du/(2h)`$ on $`[-h,h]`$ before Boltzmann weighting. Average the origin $`Y`$ uniformly over one vertical period for stationarity. This is the flat measure on these constrained coordinates (constant metric factors have no effect). In particular **both** a registered crystal and a continuum of nonregistered stacks are allowed. There is an extensive number of continuous degrees of freedom.

For relative position $`(x,y)`$ use the same pair potential for every pair,

```math
V(x,y)=\mathbf 1_{\{|x|<r,\ \left||y|-b\right|\le2h\}}
 \big[-E+\kappa x^2+J(|y|-b)^2\big],
\quad 0<r<a/2,\quad
0<E<2Jh^2/3,\quad \kappa,J>0 .
```

Use the short periodic image in $`x`$. Only adjacent rows can interact and each particle has at most one neighbor in each such row. The energy is stable in this ensemble. This potential has no stealthy Fourier support cutoff: a nonzero bounded compactly supported function has analytic Fourier transform and cannot have that cutoff. The slider's own diffuse structure factor will also be nonzero arbitrarily near the origin.

Write $`\delta_j=s_{j+1}-s_j`$ reduced to $`[-a/2,a/2)`$. For an open stack these increments are independent uniform variables before weighting. Call a bond between rows active if $`|\delta_j|<r`$. An active bond pairs the two rows bijectively, possibly shifting column labels by one. These permutations can be undone successively on an open stack. Inactive bonds decouple the height chains completely. At zero temperature the optimum is active throughout, with zero offsets relative to the previous row and equal heights along the resulting columns. An inactive bond loses energy $`ME`$ compared with its optimal value. Thus the high-temperature result below is genuine entropic selection.

## 2. Exact thermodynamic comparison

In units $`k_B=1`$ let $`T_\beta`$ on $`L^2(\mu)`$ have kernel $`e^{-\beta J(u-v)^2}`$. Write $`\lambda`$ for its largest eigenvalue. It is compact, positive semidefinite by the Gaussian Fourier transform, with strictly positive kernel and simple top eigenvalue. Let $`\psi`$ be the normalized positive eigenfunction. Put

```math
H(\beta)=\beta E+\log\lambda,\quad
p=1-2r/a,\quad
A_M=\int_{-r}^r e^{-\beta M\kappa x^2}\frac{dx}{a}.
```

For a run of $`l\ge1`$ active bonds let $`I_l=\langle1,T_\beta^l1\rangle`$, $`J_l=I_l/\lambda^l`$. Its integrated weight is

```math
(A_M e^{M H})^l J_l^M. \tag{1}
```

Indeed each of the $`M`$ vertical chains has the same transfer integral, and the offset integrations supply the other factors. Each inactive bond has weight $`p`$. Formula (1) is a complete enumeration rule including mixed stacks.

For $`\beta>0`$ there are constants

```math
0<c=|\langle1,\psi\rangle|^2\le J_l\le J_1<1,\qquad
0\le J_l-c\le(1-c)\theta^l,\quad \theta<1 ,
```

by spectral expansion with $`\theta`$ the next eigenvalue ratio. Strictness follows because $`T_\beta 1`$ is nonconstant on the finite interval. In particular the ends of an active run have a positive interfacial free-energy cost proportional to $`M`$ after removing the bulk transfer factor. The offset factor $`A_M`$ is of order $`M^{-1/2}`$.

Let $`M,N`$ grow at fixed positive aspect ratio. Keeping just the all-inactive and all-active terms as lower bounds, and dropping the factors $`J_l^M`$ for an upper bound, gives

```math
\max\{p^{N-1},c^M(A_M e^{MH})^{N-1}\}\le Z_{MN}
\le(p+A_M e^{MH})^{N-1}.
```

Hence the log partition function per particle is $`\max(0,H)`$ in the limit, relative to the stated reference measure. The exponential gain or loss is extensive despite there being only one sliding coordinate per row.

The pressure switch occurs exactly once at positive $`\beta_c`$. Indeed $`H(0)=0`$, $`H'(0)=E-2Jh^2/3<0`$, and $`H`$ is convex since $`\log\lambda=\lim_l l^{-1}\log I_l`$ is a limit of convex log integrals. It grows unboundedly: a normalized constant on $`[-w,w]`$ gives $`\lambda\ge(w/h)e^{-4\beta Jw^2}`$, so take $`w`$ sufficiently small. The simple leading eigenvalue is analytic at positive $`\beta`$. Convexity gives $`H'(\beta_c)>0`$. At coexistence the energy per particle on the registered side is $`-H'(\beta_c)`$ and on the sliding side it is zero. The sliding entropy per particle exceeds the registered one by $`\beta_c H'(\beta_c)`$.

## 3. Equilibrium limits and coexistence

When $`H<0`$ the probability of any active run goes to zero by dividing the preceding upper bound by $`p^{N-1}`$. At $`H=0`$ the relative weight of all terms with an active run is at most

```math
J_1^M[(1+A_M/p)^{N-1}-1]\to0.
```

Thus the unrestricted open-end ensemble selects the slider even at equality. In this state the increments are independent uniform on the complement of $`(-r,r)`$ modulo $`a`$, the starting phase is uniform, and the heights are independent uniform.

For $`H>0`$ the fully active state dominates. To verify this even for small positive $`H`$, divide by its weight. For $`k`$ inactive bonds the ratio is at most

```math
\binom{N-1}{k}\left(\frac p{A_M e^{MH}}\right)^k c^{-M}.
```

The sum for $`k\ge k_0`$ vanishes for fixed $`k_0`$ with $`k_0H>-\log c`$ (bound the binomial by $`N^k`$). For each fixed $`1\le k<k_0`$ there is an active run of length $`l\ge (N-1-k)/(k+1)`$. Replace $`c^{-M}`$ in the bound by $`(J_l/J_{N-1})^M\to1`$ using the spectral estimate and all other factors at most one. This proves the assertion.

On the registered side successive offsets thus have the restricted Gaussian density proportional to $`e^{-\beta M\kappa x^2}`$. They collapse to zero difference in every fixed local window. The interior vertical chains have stationary measure $`\psi^2 d\mu`$ and transition kernel $`T_\beta(u,v)\psi(v)d\mu(v)/[\lambda\psi(u)]`$, directly by taking long powers at the ends. Their common horizontal lattice has ordinary Bragg order. This is a thermally fluctuating crystal. Both phases are obtained at $`\beta_c`$ by taking the thermodynamic limit with $`E`$ perturbed by $`\pm\epsilon`$ and then sending $`\epsilon\downarrow0`$. They have the same free-energy density and different energy and registry. One may also place a macroscopic active run next to an inactive region. Equation (1) gives the same bulk free energy at equality for every fixed volume fraction. This is first-order coexistence, not a claim of equal probabilities in a particular finite box.

## 4. Slider diagnostics

The offset chain is a random walk on the circle whose nonconstant Fourier multipliers all have modulus below one (the increment law has an interval of support) and tend to zero. Thus registry correlations decay with row separation. Independent continuous heights destroy exact spatial periods almost surely. The guides and pitch distinguish the two axes at all distances, with no decay of their orientations.

**Hyperuniformity.** With heights set to zero, every realization has a diffraction gap around zero apart from the forward peak. For a Schwartz test function supported in Fourier space inside $`|k_x|<2\pi/a`$, $`|k_y|<2\pi/b`$, sum over the horizontal lattice first by Poisson summation. Only its zero harmonic survives, independent of each offset. Summing over rows now leaves only the spatial integral times $`1/(ab)`$. Restoring independent heights of characteristic function $`\varphi(k_y)=\sin(hk_y)/(hk_y)`$ multiplies the distinct-particle term by $`|\varphi|^2`$ while leaving the diagonal unchanged. Consequently near zero away from the forward peak

```math
S(\mathbf k)=1-|\varphi(k_y)|^2=h^2 k_y^2/3+O(k_y^4).
```

This is hyperuniform without a stealth gap. It also gives a directional test of anisotropy. Compare the general displacement formula of [Gabrielli](https://arxiv.org/abs/cond-mat/0409594).

**Equilibrium shear.** One can check the modulus before sending the size to infinity. Fix a relative twist of the top and bottom offsets $`\Delta=\gamma b(N-1)`$ modulo $`a`$. Use the partition density at that difference, with row phases allowed to equilibrate. For the inactive stack the extra factor is the circular convolution of $`N-1`$ normalized inactive increment densities. Its Fourier coefficients are the $`(N-1)`$st powers of the multipliers above, which are $`O(1/|n|)`$ at harmonic $`n`$. Hence the density tends to one exponentially even after two derivatives in $`\Delta`$ (Haar normalization).

The suppressed terms cannot spoil this conclusion when $`H\le0`$. For any activity pattern the extra factor is again a convolution, now of normalized inactive or truncated Gaussian densities. Each multiplier at $`n\ne0`$ has modulus at most $`\min(1,C\sqrt M/|n|)`$ by the total variation bound. Using just five factors bounds the density and its first two derivatives by $`O(1+M^{3/2})`$ by summing the Fourier series. This polynomial is beaten by the exponential bounds in Section 3. The two strain derivatives cost another $`O(N^2)`$, still harmless. Thus the curvature of $`-\log Z(\Delta)/(\beta MNab)`$ with respect to $`\gamma`$ tends to zero. The stack has zero relaxed shear modulus along the rows. Locally an inactive row also has a nonempty interval of exact free slides almost surely. Crossing into a binding interval is allowed and can change its energy.

## 5. Reproduction and limits

With $`a=h=J=1`$, $`b=6`$, $`r=.2`$, $`\kappa=2`$ and $`E=.3`$, [check.py](check.py) gives $`\beta_c\simeq2.38877444`$ and $`H'(\beta_c)\simeq .14347`$. It checks three Gauss–Legendre resolutions, evaluates finite partitions by a first-run recursion and compares the recursion with direct enumeration at size eight. See [output.txt](output.txt). The transition and phase proofs do not require quadrature.

This is a partial result for a solvable constrained-row model. There are no nonzero pair energies in the inactive slider. The imposed pitch and guides already give sliding, anisotropy and hyperuniformity under the flat measure at zero potential. Interactions produce the competing registered state and the transition. These results alone cannot establish formation of a slider without the guides. The broader question is posed by [Zhang, Stillinger and Torquato](https://arxiv.org/pdf/1508.04728). The entropy gain is in the mobile particle coordinates. Merely counting row translations would only give a subextensive contribution. [Challenge 7642](https://github.com/OpenRSI-Foundation/physics-commons/issues/7642) concerns a Hessian count for the earlier isotropic stealthy model. I use no such estimate and make no revision of that model's crystal comparison. The mechanism here uses anisotropy and constrained rows, with a bounded position-dependent interaction between rows. It does not classify all possible coexistence partners in other ensembles.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
