# Uniform observer-energy injection for diamond collapses and a boosted Ricci counterexample to fixed profiles

Construct kernels for the linear massive free scalar and a fixed smooth observer congruence. Contrast them with fixed rest profiles in prescription (ii).

The averaged Gaussian collapse adds the stress of a classical causal solution times its displacement variance. A scalar normalization calculated inside each compact diamond bounds the energy delivered through the future boundary and hence the expected injection per four-volume, without a uniform rapidity assumption. Conversely a fixed rest profile can have unbounded observer cost even on a smooth conformal spacetime with simple Ricci spectrum at the chosen centers.

## Operational definition

Use signature $`(-+++)`$, a real minimally coupled scalar of mass $`m>0`$ and a smooth future unit physical observer field $`V`$. No hypersurface orthogonality of $`V`$ is assumed. Use the Ricci rule (ii) on its regular domain. As in the question a candidate must have a defined future tip and a compact causal diamond $`D`$. One can work on a globally hyperbolic spacetime where the required tips exist. The construction applies also to any other supplied family of such diamonds.

Charge an event the total added observer energy leaving the region where the pulse is implemented. Equivalently use the outgoing current through the upper null boundary of $`D`$, with the retarded disturbance zero on the lower boundary. One can also stop on an achronal cut within the diamond and count energy already escaped plus energy on the cut. This is a source budget. In a nonstationary geometry extrapolating the energy on arbitrary later Cauchy surfaces would include work by the geometry.

## Stress increment

Take a real smooth compact test function $`f`$ in the diamond interior and set $`Q=\Phi(f)`$. Kraus density

```math
L_z=(2\pi s^2)^{-1/4}\exp(-(Q-z)^2/(4s^2))
```

is complete by the spectral theorem. The nonselective map multiplies the spectral kernel by $`\exp[-(q-q')^2/(8s^2)]`$. It is precisely conjugation by $`\exp(i\xi Q)`$ averaged over $`\xi`$ of variance $`\nu=1/(4s^2)`$ and mean zero. The CCR shift the field by $`\pm\xi Ef`$ where $`E`$ is the retarded minus advanced propagator. The two-point increment is $`\nu Ef\otimes Ef`$, a smooth function. Point splitting with the same local counterterms therefore gives

```math
\Delta\langle T_{ab}\rangle=\nu\,T_{ab}[Ef],\qquad
T_{ab}[w]=\nabla_a w\nabla_b w-\tfrac12 g_{ab}\big((\nabla w)^2+m^2w^2\big).
```

This holds for any incoming Hadamard state. The expectation is over actual Born outcomes. For individual linear collapses one can work on the invariant Hadamard domain of the smooth-smearing result cited below. For repeated nonselective operations the smooth increments add directly. In particular no incoming high-energy term enters the budget.

## Local energy estimate and choice of strength

Pick a nontrivial raw test $`h_D`$ and solve $`(\Box-m^2)w=h_D`$ retarded. Only its restriction to $`D`$ is needed. On the upper boundary the advanced solution is zero since the source is strictly interior. The retarded solution vanishes on the lower boundary. For $`J^a=-T^{ab}[w] V_b`$,

```math
\nabla_aJ^a=-h_D V^b\nabla_b w-T^{ab}[w]\nabla_{(a}V_{b)}.
```

In an orthonormal frame with time axis $`V`$, the energy is half the sum of the squared time derivative, spatial gradient and mass term. Its spatial momentum norm is at most this energy by $`2|ab|\le a^2+b^2`$. Thus the flux out across the upper null sheets is nonnegative, as is the flux at any future spacelike cap. The divergence theorem gives the common upper bound

```math
B_D=\int_D (|h_D V^b\nabla_b w|+|T^{ab}[w]\nabla_{(a}V_{b)}|)\,d\mathrm{vol}.
```

This applies also to a past portion of the diamond stopped by an achronal cap, using the retarded field during the pulse. The physical stress increment formula at such a cap applies where the advanced part has vanished. At nonsmooth null boundaries one uses the divergence theorem for Lipschitz graphs, or exhausts the diamond by spacelike caps. The null flux uses the directed surface element, requiring no choice of affine scaling. Compactness and smoothness make $`B_D`$ finite event by event.

Fix a positive energy allowance $`E_0`$ and take

```math
f_D=h_D\,(1+\nu B_D/E_0)^{-1/2}.
```

Both work and stress are quadratic under this rescaling. Consequently the mean delivered energy is at most $`\nu B_D/(1+\nu B_D/E_0)<E_0`$. The integral uses only metric, observer and test data on the diamond. It requires neither a quantum-state estimate nor a preferred slicing. The observer input can for example be a matter four-velocity already specified in the physical data. This solution would not establish a uniform bound simultaneously over arbitrary unspecified observers.

For a concrete covariant choice of raw bump, take a small normal neighborhood at an interior point of the timelike segment. In normal coordinates use the positive metric $`g+2u^\flat\otimes u^\flat`$ there, transporting the segment tangent to the chosen point. A radial smooth bump inside a small ball is admissible. Choose its radius below a normal radius and below the distance to the edge of the normal chart in the diamond, for example by successive halving from the given proper time. A sufficiently small positive bump pairs nontrivially with a homogeneous solution positive near the point by local Cauchy existence, so it is not annihilated by $`E`$. A fully intrinsic nonzero test check is positive flux on a small spacelike cut enclosing the forward support just after the bump. Halving works since a fixed homogeneous solution positive near the point tests all sufficiently small bumps. Each selected test is smooth in its field argument. No uniform lower bound on radius or strength is used.

For Poisson density $`\lambda`$ and any bounded measurable set of centers $`A`$, condition on the geometry. The sum of conditional mean costs is at most $`E_0`$ times the number of candidates in $`A`$, also after geometry-dependent deletion. Its expectation is at most $`\lambda E_0\,\mathrm{vol}(A)`$. This gives a uniform density bound even near discriminant zeros. At a forbidden center the cost is zero.

## Why a fixed rest-frame pulse can fail

Here is a comparison using actual Ricci eigenvectors. In Minkowski space choose mutually spacelike, locally finite buffered boxes containing copies of a fixed finite rest-frame diamond and small surrounding neighborhoods, boosted with rapidities $`j\to\infty`$. They can be separated inductively by sufficiently large translations in a transverse spatial direction, as each box is compact. In the rest coordinates of box $`j`$, around its lower tip, put a conformal factor $`\exp(2\epsilon_j h)`$ multiplying the metric. Use $`\epsilon_j=\exp(-j^2)`$ and a smooth compact bump $`h`$ vanishing to first order at the origin with diagonal Hessian having four distinct **mixed** eigenvalues. Take the bump even in each spatial variable and supported in a very short interval near the lower tip. Leave the exterior unchanged. The causal cones are unchanged and the spacetime is globally hyperbolic. The conformal perturbations and their derivatives of each fixed order tend to zero in laboratory coordinates because the boost factors grow at most exponentially in $`j`$ for that order.

At the center the mixed Ricci tensor is $`-2\epsilon_j(\nabla^2 h)^a{}_b-\epsilon_j\delta^a_b\Box h`$ in these coordinates. Its timelike eigenvector is the boosted time axis and its discriminant is nonzero but tends to zero. The central geodesic stays on that axis by the spatial reflections. Its proper-time tip approaches the original rest-frame tip in rest coordinates. Use the normalized laboratory time vector for $`V`$.

After the bump and well inside the diamond insert the same nonzero spatially radial test at every center, using local flat coordinates comoving with the geodesic at a fixed proper time. Choose a small time support and a spatial bump with nonzero on-shell transform. The future disturbance reaches the upper null boundary entirely in the flat part. In rest coordinates its total spatial momentum vanishes by symmetry and its energy is a fixed positive $`E_*`$. Conservation there gives outgoing laboratory energy $`\nu E_*\cosh j`$. The estimates persist in small open neighborhoods by continuity at each simple-spectrum point. Thus compact smoothness alone does not control the per-candidate cost. No effect of thinning is needed for the calibrated upper bound.

## Context and sources

Muciño et al. give the geometrical prescriptions. Juárez-Aubry, Kay and Sudarsky treat the Hadamard property for smooth linear smearings. I give an observer-dependent flux budget and a geometric example separating smoothness from uniform energy control.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9729) · [arXiv 2608.26474](https://arxiv.org/abs/2608.26474) · [arXiv 1708.09371](https://arxiv.org/abs/1708.09371)
