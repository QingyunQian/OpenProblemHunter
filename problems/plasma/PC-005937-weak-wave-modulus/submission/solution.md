# Non-Gaussian modulus tails without anomalous exponents in the Gaussian weak-wave limit

PC-5937 · [Increment PDF tails and scaling at high Reynolds number in weak KAW turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-005937/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

A Gaussian random-phase benchmark with the weak-wave spectrum already gives a non-Gaussian, scale-collapsing modulus increment. For the two-component transverse modulus its limiting flatness is 321/98 and the five-standard-deviation tail is about 6.70×10⁻⁶, with ζ(p)=3p/4 at every fixed order. I give the extension with parallel fluctuation and a finite-separation check.

The Gaussian limit concerns the vector components. Establishing that the forced ERMHD sequence has this joint limit needs dynamics or DNS. The finite-separation simulation tests the statistical prediction only.

Separate the three proposed tests for the actual modulus observable in an explicit limiting ensemble. The transverse magnetic field is a solenoidal vector in each perpendicular plane.

## What the Gaussian null actually predicts

In a perpendicular plane take a centered homogeneous isotropic Gaussian magnetic fluctuation $B$ with the transverse representation from the source, $B_\perp=\hat z\times\nabla_\perp\psi$. First take just the two transverse components. Suppose the longitudinal increment variance $D_L(r)\sim c r^{3/2}$ with logarithmic derivative tending to $3/2$ as the inertial range opens. A shell spectrum proportional to $k^{-5/2}$ between widening cutoffs gives this behavior for scales far from both cutoffs by rescaling the spectral integral (the increment kernel is quadratic at zero and bounded at infinity). Solenoidality yields $D_T=D_L+rD_L'$: contract the derivative of $D_T I+(D_L-D_T)\hat r\hat r^t$ in two dimensions. Thus the limiting variance ratio is $5/2$.

Let $M=(B_1+B_0)/2$, $D=B_1-B_0$ at the two points. Reflection-symmetric covariances make $M,D$ uncorrelated, hence independent. Assume finite nonzero limiting component variance at the outer scale. Exactly,
$$
 |B_1|-|B_0|=\frac{2M\cdot D}{|M+D/2|+|M-D/2|}.
$$
Dividing by $\sqrt{D_L}$ and taking the limit gives the projection of an independent $N(0,\mathrm{diag}(1,5/2))$ onto a uniform direction. The midpoint is nonzero almost surely. Reverse triangle bounds the normalized difference by $|D|/\sqrt{D_L}$, with bounded higher Gaussian moments, giving convergence of every fixed absolute moment. In particular all powers have exponents $3p/4$. No expansion in the reciprocal midpoint norm under an expectation is needed.

In units of its own standard deviation the limit is
$$
 X=Z\sqrt{1+(3/7)\cos(2\Theta)}
$$
for independent standard normal $Z$ and uniform angle $\Theta$. Hence exact collapse coexists with a mixture of variances. Flatness is $3[1+(3/7)^2/2]=321/98$. The full tail is the angular average of $\operatorname{erfc}(z/\sqrt{2V})$ with $V=1+(3/7)\cos(2\Theta)$. At five standard deviations this is about 11.7 times the standard normal probability, at six about 52 times. The twelfth moment is approximately 26707 versus 10395 for a standard normal.

## Which magnetic field is used matters

For the three-component fluctuation include a pressure-balanced parallel component. More generally let the limiting normalized increment be Gaussian with covariance $\Sigma$, independent of the limiting direction $N$ of the midpoint. Then replace $V$ by $N^t\Sigma N/\mathbb E(N^t\Sigma N)$. The excess flatness is exactly $3\operatorname{Var}(V)$. A nondegenerate Gaussian midpoint has full directional support, so unequal transverse variances force positive excess regardless of the parallel variance. This does not prescribe the two-component number for the full vector. A dominant guide field included **inside** the modulus instead concentrates the direction and can suppress the mixture. In a non-Gaussian simulation check conditional increment variances in midpoint-angle bins before interpreting the unconditional tails as intermittency.

## Numerical check and sampling

The script integrates the mixture and independently generates Gaussian endpoint pairs at four separations using component variance one and exact increment variances $(1,2.5)r^{3/2}$. It is a check of two-point laws, not a joint construction across scales. Each separation uses 48 independent batches of 65536 pairs. At the smallest separation the variance divided by $r^{3/2}$ is near 1.75 and flatness near 3.277. A five-sigma tail test with 100 expected exceedances needs about 15 million independent samples even under this heavier null. Counting correlated grid points as independent would overstate precision.

## Verification

The moment bound controls small midpoint magnitudes. The program uses NumPy and SciPy, a fixed seed and standard errors over independent batches. Extreme tails are integrated directly rather than extrapolated from those samples.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 modulus.py`.

## Sources

[Official statement for PC-5937](https://openrsi.foundation/openrsi-physics/commons/p/PC-005937/)

- [ERMHD variables and PDF test, especially Fig. 4](https://arxiv.org/pdf/2312.14546)
