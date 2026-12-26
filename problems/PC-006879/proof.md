# Reciprocal sheet mode with charge allowed on both faces

This is a quasistatic thin-film calculation, including an analytic strip limit and a numerical pad control. It uses a differential charging mode, not a closed persistent loop. The distinction and the limitations of an imposed reciprocal current are discussed in [the source, Eq. (27) and Fig. 8](https://arxiv.org/abs/2609.03059).

## Reduced model

Normalize the transferred charge coordinate to one coulomb and let $q$ be the signed equilibrium charge per unit transfer on the two islands, with totals $+1,-1$. Determine it by minimizing the positive electrostatic quadratic energy with Coulomb kernel $1/(4\pi\epsilon_0 R)$ in three space dimensions plus a local surface cost $\lambda_{\rm TF}\int q_f^2/(2\epsilon_0)$ per face. The latter is the planar screening-layer energy: a potential decaying exponentially into the metal over $\lambda_{\rm TF}$ has equal field and compressibility contributions. In reflection-symmetric surroundings the two parallel faces share the sheet charge equally. This prescription replaces the sidewall boundary layer by the edge cells. For thickness $t$ the resulting potential kernel on total charge in units $1/\epsilon_0$ is
\[
 (1/R+1/\sqrt{R^2+t^2})/(8\pi)+(\lambda_{\rm TF}/2)\delta^{(2)}(R).
\]
Use the unit differential current $K$ with $-\nabla\cdot K=q$ and unit integrated feed across the junction from the negative island. Minimize
\[
 \frac{\mu_0}{2}\left[
 \frac{\Lambda}{2}\int K^2+\iint\frac{K(r)\cdot K(r')}{4\pi|r-r'|}
 \right],\quad \Lambda=2\lambda_L^2/t .
\]
The first term follows by reducing the London kinetic energy across thickness. The minimizer is unique and its vector potential plus kinetic contribution is orthogonal to every free divergence-free variation. This includes current redistribution by self-inductance. Reciprocity follows by adding a weak external dipole potential to the current functional. At fixed transfer rate the derivative of the minimized energy with respect to this external source is the direct cross term, since the induced current variation is an admissible variation at the stationary point. By the free-space vector potential kernel this term is the dipole dotted into the field of the unit current. Equivalently a coupling $\dot Q\,m\cdot B_K$ shifts the conjugate flux by $m\cdot B_K$. Reverse all signs if the junction orientation is reversed.

On the upper face the phase coefficients in units $2e\mu_0/\hbar$ are therefore
\[
 (\alpha_x,\alpha_y,\alpha_z)/(2e\mu_0/\hbar)
 = (K_y/2,-K_x/2,\ \mathrm{pv}\int
 [K_x(r') (y-y')-K_y(r')(x-x')]/(4\pi |r-r'|^3)\,d^2r').
\]
The jump condition and midplane symmetry give the first two terms. They reverse on the bottom, a crucial qualification if opposite-face spins are correlated. These are leading sheet-limit values away from the rim. An asymmetric substrate, resolved side faces or a finite-frequency plasma calculation require a different charge solve.

## Long straight bridge

Take $K=(0,J(x))$, $|x|<b/2$, $\int J=1$. Up to a constant the integral equation is $(\Lambda/2)J-(1/2\pi)\int J(u)\log(|x-u|/b)\,du=\mathrm{const}$. Reflection makes $J$ even. The normal field in the same units is $Z=-(1/2\pi)\mathrm{pv}\int J(u)/(x-u)\,du$, odd. For uniform current it equals $-\log[(b/2+x)/(b/2-x)]/(2\pi b)$ while the in-plane term is $1/(2b)$, of one sign. For isotropic equal-component top-surface noise with Gaussian correlator $e^{-|\Delta r|^2/(2\xi^2)}$ the common density and spectrum cancel. If $P(f)$ denotes integration of $f(r)f(r')$ against this kernel over the spin region, the ratio is
\[
 [P(K_y/2)+P(K_x/2)]/P(Z).
\]
Independent spins use a delta instead. In the long strip the longitudinal integral cancels. At large $\xi/b$ the denominator starts at $(\int x Z dx)^2/\xi^2$ while the numerator tends to $1/4$. In the uniform limit $\int xZ dx=-b/(4\pi)$, so the ratio grows as $4\pi^2(\xi/b)^2$. For independent spins in that limit the ratio is 3 by the integral of the squared logit on the unit interval. This gives analytic checks without assuming the pad currents are uniform.

## Numerical geometry

Lengths in micrometres. Pads span $|x|<50$, $10<|y|<20$. The bridge has $b=2$, $D=20$, thickness .025, $\Lambda=2$, $\lambda_{\rm TF}=.00005$. Prescribe a uniform unit feed at $y=0$. The [program](verify.py) solves the charge system by conjugate gradients. It projects edge currents onto the free cycle space using the graph Laplacian, then solves the positive London quadratic there. Grid kernels use padded linear convolution with $R^2\mapsto R^2+(0.29h)^2$, a panel-scale regularization. The jump term is local. Run `python3 -c 'import verify; verify.solve(.125,True)'` for the full coordinate and field arrays. Multiply the tabulated fields by $10^6(2e\mu_0/\hbar)$ for SI phase per moment.

|$\xi/b$|bridge|pads|whole film|
|--|--|--|--|
|0|3.92|3.10|3.69|
|.25|8.04|4.28|6.51|
|.5|16.9|5.07|10.0|
|1|54.3|6.44|15.1|
|2|205|9.40|21.3|
|4|807|15.7|34.2|

The last column includes cross correlations. Near the bridge center the normalized in-plane field is approximately $(.224,0)$ and near $(4.94,13.94)$ it is $(.00885,-.0186)$. The transverse component on a pad can change sign while the longitudinal transport still gives a nonzero integrated in-plane signal. The leading normal cancellation follows from left-right symmetry. [Three meshes](trace/check.txt) give whole-film ratios 16.36, 15.53 and 15.10 at unit argument. The bridge-only ratios change more and independent spins are edge-sensitive. These are estimates, with no extrapolation to a fully resolved three-dimensional Thomas–Fermi corner. The calculation supports dominance for correlated spins on one face in the stated approximation.
