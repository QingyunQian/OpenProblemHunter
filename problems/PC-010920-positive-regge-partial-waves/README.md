# PC-10920 | A crossing-symmetric Regge sum of positive split waves

We construct a four-point **bootstrap correlator** with the listed properties, including a positive full reflected-pair form. The tower uses linear daughters truncated at large spin on each daughter. We assume neither locality of a four-point bulk vertex nor the existence of a microscopic string compactification. Positivity here means compatibility with the Hilbert-space spectral test at four points. A construction of all higher correlators would require more data.

## 1. External and internal states

Use $h=3/2$. Choose the external scalar at $`m_e=hH`$ and take the coefficient of the leading $u^h\log u$ mode at $u=-\eta\to0$. This is a particularly convenient real primary of weight $h$. Indeed the BD mode is proportional to $`u^h H_0^{(1)}(ku)`$, whose leading logarithm has momentum-independent coefficient. Normalize its two-point function to $`\delta^3(x-y)`$, equivalently one after stripping the momentum delta. Extracting the leading logarithm avoids the mixing of the subleading coefficient under dilations. The disconnected terms below are ordinary pairings with this covariance.

Choose $`1\le M_s/H\le2`$. For every $n\ge4$ take all even $J\ge2$ with $J^2\le n$. Put

$$
m_{nJ}^2=M_s^2(n+J),\qquad
\nu=\sqrt{m_{nJ}^2/H^2-(J-1/2)^2},\qquad \Delta=h+i\nu .
$$

These are massive principal-series spin-$`J`$ representations, strictly above the Higuchi bound. Each daughter is linear in spin with spacing set by $`M_s`$, and their lengths and the spins are unbounded. An unbent infinite **single** trajectory $m^2\propto J$ would violate the de Sitter bound at fixed $H$. See the related semiclassical issue in [1907.02535](https://arxiv.org/abs/1907.02535). This choice is a model spectrum, not a calculation of that semiclassical string.

## 2. A momentum formula

Use the real Euclidean symmetric traceless tensor $`Y_J(e)`$ obtained by projecting $e^{\otimes J}$ and normalizing to unit length for $`|e|=1`$. Put

$$
e(x,y)=\frac{x/|x|^2-y/|y|^2}{|x-y|/(|x||y|)},\qquad
B_\Delta(x,y)=
\frac{Y_J(e(x,y))}{|x-y|^{3-\Delta}|x|^\Delta |y|^\Delta}.
$$

Define the following explicit Fourier integral and kernel:

$$
T_\Delta(k,l)=\int d^3x\,d^3y\ e^{-i(\mathbf k\cdot x+\mathbf l\cdot y)}B_\Delta(x,y),
\quad
W_{12|34}=\operatorname{Re}\big[T_\Delta(k_1,k_2)\cdot
\overline{T_\Delta(-k_3,-k_4)}\big].
$$

The real part on the real slice means the average with $\Delta$ replaced by $3-\Delta$, which defines its analytic continuation. Fourier integrals are oscillatory tempered transforms. All position denominators are locally integrable, including simultaneous coincidence by the degree $-9/2$ in six dimensions. Equivalently use the momentum convolution given below. The answer, with the translation delta stripped, is

$$
\mathcal C_{\rm conn}=\sum_{n,J} a_{nJ}
(W_{12|34}+W_{13|24}+W_{14|23}).
\tag{1}
$$

Include the disconnected terms when testing the full correlator. Positive rapidly decreasing $`a_{nJ}`$ are specified in §5. The Fourier cut is the unitary principal-series pairing over a single internal three-momentum. No total-energy kernel is appended.

In position space each summand before symmetrization is the integral over $z$ of $`B_\Delta(x_1-z,x_2-z)`$ paired with its conjugate at $`x_3,x_4`$. The tensor is the unique scalar-scalar-spin three-point structure. Direct inversion of the coordinates rotates its unit vector at $z$ by the inversion matrix and gives the scalar weights $h,h,\Delta$. The two rotations cancel, and the internal weights add to three, canceling the measure. Thus the Ward identities hold as distributional identities, without a contact anomaly. Even spin and the three partitions give full permutation symmetry. This uses the Euclidean regular branch for the two three-point functions, i.e. the BD choice of no folded singularities.

## 3. Analyticity and the signal

For a direct momentum implementation contract the tensor with an auxiliary null vector and expand the numerator. Apart from binomial coefficients and tensor normalization the $`a`$th term, $0\le a\le J$, has numerator $`(\epsilon\cdot x)^a(-\epsilon\cdot y)^{J-a}`$ and denominator powers

$$
\beta_{12}=3-\Delta+J,\quad
\beta_x=\Delta-J+2a,\quad
\beta_y=\Delta+J-2a
$$

on $`|x-y|,|x|,|y|`$. Replace the numerator by momentum derivatives. The scalar transform is the convolution of

$$
c(\beta)|p|^{\beta-3},\quad
c(\beta)=2^{3-\beta}\pi^{3/2}
\Gamma((3-\beta)/2)/\Gamma(\beta/2)
$$

on $p,k-p,l+p$ with $`d^3p/(2\pi)^3`$. Continue in the powers jointly by Riesz distributions, or start with the locally integrable tensor formula. The independent invariants of a vertex are $k^2,l^2,s^2$ with $`s=|\mathbf k+\mathbf l|`$. In the Schwinger simplex the denominator polynomial is, up to relabeling,

$$
\alpha_1\alpha_2 k^2+\alpha_1\alpha_3 l^2+\alpha_2\alpha_3 s^2.
$$

It is positive in the interior for all positive magnitudes, including $s=k+l$ and $`s=|k-l|>0`$. Endpoint continuations by Taylor subtraction are locally holomorphic there, since the lower bounds on each corner sector are uniform. Momentum derivatives add no Gram denominator. Thus there is no physical folded singularity. Zero transfer is the distinct soft limit.

On continued sheets the possible triangle singular divisors involve only that vertex, namely zero legs and signed three-energy sums (the latter follow also from the vanishing external Gram determinant). The tensor contractions add only polynomials in inter-leg dot products. Neither vertex sees the sum of **four** energies. Hence (1) is regular at a generic point of $`k_1+k_2+k_3+k_4=0`$, on continuation avoiding independent subchannel singularities. Normal convergence at these points is part of the weight prescription. This is stronger than cancellation of just the leading total-energy pole.

To see the collapsed powers put $x=R+r/2$, $y=R-r/2$. For $R\gg r$ the leading tensor is

$$
|r|^{\Delta-3}|R|^{-2\Delta}
Y_J\big((1-2\hat R\hat R^T)\hat r\big).
$$

Fourier transformation in $R$ gives $s^{2i\nu}$ times the spin shadow matrix on $\hat s$. The hard transform gives $k^{-\Delta}$ times $`Y_J(\hat k)`$ for $`\mathbf k=(\mathbf k_1-\mathbf k_2)/2`$. Its gamma ratio is nonzero for real $`\nu>0`$. The other leading term is regular in the soft vector and has hard degree $\Delta-3$. For clarity, it is nonzero as well. The normalized shadow transform on the third leg maps $`B_\Delta`$ to a nonzero multiple of $`B_{3-\Delta}`$ by uniqueness and invertibility on the unitary principal line. In momentum space its multiplier is $s^{-2i\nu}$ times a nonsingular angular matrix. Comparing the nonanalytic coefficient on the shadow side forces the regular leading coefficient on the original side to be nonzero. These facts follow from the Fourier shadow construction in [Harmonic Analysis and Mean Field Theory](https://arxiv.org/abs/1809.05111). Equivalently the two soft branches follow by the large-$`R`$ expansion with a smooth partition at $`|R|\sim|r|`$, using homogeneous distribution continuation.

Consequently the product has a conjugate pair of nonzero terms proportional to

$$
(kk')^{-h}\left(\frac{s^2}{kk'}\right)^{\pm i\nu}
$$

times the contraction of the two spin harmonics with the spin shadow matrix, where $k'$ is the other hard relative magnitude. This tensor is not identically zero since the harmonics span the spin space. Shadow averaging preserves the signal since the normalized shadow is unitary and the direct kernel is a Gram kernel. Crossed channels are smooth at generic points of this collapse. These are logarithmic oscillations in the requested soft-to-hard ratio. Degeneracies at one frequency with different spins can be separated by angular projection.

## 4. A positivity test including crossed terms

Positive coefficients of a direct wave alone would not check the sign of the crossed terms. Here the leading logarithm choice makes the pair Hilbert norm ordinary $`L^2(d^3x_1d^3x_2)`$, up to the identical-particle factor. Subtract the vacuum mean of the pair. Its disconnected covariance on symmetric tests is $2I$. Each direct wave is positive by its split integral (the conjugate wave is positive too).

For the crossed wave $`13|24`$, absolute values are bounded by the kernel

$$
K=|13|^{-h}|24|^{-h}\int d^3z\,\prod_{i=1}^4 |x_i-z|^{-h}
$$

where $`|ij|=|x_i-x_j|`$. It is independent of the spin and mass. Apply the Schur test with weight $`w_{34}=|34|^{-h}`$. For fixed $z$ the integral in $`x_3,x_4`$ uses the Hardy–Littlewood–Sobolev inequality with exponent $4/3$ on each side, since the joining weight is $`|34|^{-3/2}`$. In particular

$$
\||1x|^{-3/2}|x-z|^{-3/2}\|_{4/3}
=C_0|x_1-z|^{-3/4}.
$$

The remaining integral is a constant times $`\int d^3z\,|x_1-z|^{-9/4}|x_2-z|^{-9/4}=C_1|12|^{-3/2}`$. The reverse bound holds by symmetry. Define $C$ explicitly as the integral of $`Kw_{34}`$ in $`x_3,x_4`$ at $`x_1=0,x_2=(1,0,0)`$. It is finite by the calculation, and scaling gives the exact Schur constant for this majorant. The other crossed kernel has the same bound. Thus the full pair norm is positive whenever $`C\sum a_{nJ}<1`$. This argument works on compact smooth pair tests, including the unbounded positive direct forms. By the unitary spectral resolution this gives nonnegative full partial-wave weights, in the sense of [de Sitter pair positivity](https://arxiv.org/abs/2108.01695). In particular the crossed bounded operators cannot remove an atomic positive form concentrated on a Plancherel-null principal label: their quadratic forms are absolutely continuous with respect to the free pair spectral measure.

## 5. One explicit convergent weighting

Enumerate the pairs by $n$ then $J$, with index $j=1,2,\ldots$. The following deliberately conservative prescription avoids assumptions about large-complex-spin asymptotics. Use dimensionless energies in units $H$. For the regular continued vertex functions take the usual compact exhaustion of analytic continuation sheets away from their singular divisors. Concretely one may use paths from a fixed nonsingular positive configuration of length at most $j$ in the complex invariants, inside norm $j$ and at distance at least $1/j$ from the zero and signed-sum divisors. Include the positive real regular branch on $1/j\le k,l,s\le j$ even at the folds. Use the same prescription for the two soft coefficient functions with the two powers stripped on $`|s|/\min(k,l)\le 1/4`$ near a hard pair with bounded real directions (choose $k,l$ as the nearly opposite hard momenta). On the physical sheet one can equivalently bound the leading hard coefficients on the unit angular spheres and the regular remainder for hard magnitudes between $1/j$ and $j$.

Let $`M_j`$ be one plus the suprema of the absolute values of the $`j`$th symmetrized wave, its leading soft coefficients and its bounded soft remainder on these sets wherever applicable. Use all three partitions, keeping the two crossed transfers away from their own soft points when taking a single soft remainder. The bounds are finite: paths of bounded length with a fixed clearance lift to finitely many compact chart chains by subdivision, and the soft expansion has purely imaginary leading exponents on the physical ray. Angular components can be evaluated in a fixed Cartesian frame. Include the bound on the positive branch with all momenta bounded by $j$ and all noncollapsed magnitudes bounded below by $1/j$. Define

$$
a_{nJ}=\frac{2^{-j}}{(1+C)(1+M_j)^2}.
$$

This uses only the specified individual Fourier integrals and compact suprema, with no unknown four-point data. The normal convergence test bounds all sufficiently late terms on every fixed compact by $2^{-j}$. It also gives dominated convergence of the collapsed remainders on hard patches. On real position-space tests the spin-independent majorant and the direct split integral give distributional convergence. The strict positive weights preserve every tower member.

This solves the stated correlator tests motivated by [1811.00024, around (3.69)](https://arxiv.org/pdf/1811.00024). The answer is highly nonunique. It realizes a nonlocal positive four-point bootstrap model with Euclidean BD analyticity. Neither all-order bulk cutting equations nor reconstruction of a local string Hamiltonian follow from these tests.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
