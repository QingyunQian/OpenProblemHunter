# A whole-spectrum distance bound for a static OD66 phase model

A restricted fit may float an intensity scale and discard both tails. For example, the three-line distribution in the review has variance 0.773 × 15.77² meV² and can approximate the target shape over −20 to +1 meV after rescaling. Realizability as a lattice texture is unproved. The table is one ensemble, with no universal fit bound.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9897#issuecomment-8114786638) discusses the limitation and motivates this revision.

## What can be bounded without fitting a phase correlation length?

I test the **spectral simulation** of [He et al.](README.md#sources) at the antinodal Fermi momentum, using its own Gaussian convention. This is distinct from fitting the occupied, resolution-limited photocurrent. The main test applies even if scattering in the static phase texture mixes arbitrarily many momenta. A second calculation retains the shallow normal dispersion in a restricted ensemble and predicts widths and heights.

Let $H$ be a static Hermitian BdG Hamiltonian, $e$ the unit normal-state electron mode at $k_F$, with normal energy zero. Assume the normal block is fixed, and the pair block from hole to electron is $\Delta_\theta$. The positive, unit-area electron spectral measure $P$ averaged over phase textures satisfies
$$
\int \omega\,dP=0,\qquad
\int \omega^2\,dP=\mathbb E_\theta\Vert\Delta_\theta^\dagger e\Vert^2\le D_*^2. \tag{1}
$$
These identities are the diagonal matrix elements of $H$ and $H^2$. For a square-lattice nearest-neighbor $d$-wave gap $D(\cos k_x-\cos k_y)/2$ with arbitrary bond phases and each bond of magnitude $D/4$, the absolute row and column sums bound the norm by $D$, even without phase coherence. Interlayer pairing or a different form factor requires a separately justified bound. Global phase averaging alone changes neither spectrum nor linewidth.

For a branch split at zero energy let the negative branch have mass $m$ and conditional mean $-\mu$, and denote its variance by $V_-$. The upper mean must be $m\mu/(1-m)$. Positivity of the upper variance implies
$$ m V_- + m\mu^2/(1-m)\le D_*^2. $$
Broadening one branch while holding both centers, masses and the local pairing budget fixed can thus be severely constrained.

## A bounded spectral witness

Convolve $P$ with a centered Gaussian of standard deviation $s$ representing independent background smearing. A two-Gaussian target $Q$ has equal weights, centers $\pm D$ and common standard deviation $g$. Both are full electron spectra before multiplying by the Fermi function. For $0<tD_*\le\pi$,
$$
d_{\rm TV}(P*G_s,Q)\ge
\frac{e^{-s^2t^2/2}\cos(tD_*)-e^{-g^2t^2/2}\cos(tD)}{2}. \tag{2}
$$
Take the positive part when appropriate. Indeed $\cos\sqrt y$ is convex and decreasing up to $\pi^2$ (the derivative of $\sin x-x\cos x$ is $x\sin x$). The constant continuation by $-1$ thereafter is convex and a global minorant. Apply Jensen to $y=t^2\omega^2$, then test the convolved measures against $\cos(t\omega)$, of sup norm one. The factor two is for TV equal to half the $L^1$ distance. This avoids a divergent or poorly measured second moment of a background-subtracted experimental tail. If replacing the full target by data costs at most $\delta$ in TV, subtract $\delta$ from the test. Windowed curves alone do not establish such a tolerance.

## Published scales and the background split

In meV with $T$ in kelvin I use the supplementary simulation formulas
$$
D=16\tanh[1.753\sqrt{(87/T-1)/0.562}],\quad
d=6.9-0.00707T,
$$
$$
s=(18+0.000556 T^2)/1.665,\quad
g=s+10[1+\tanh((T-60)/12)]/1.665 .
$$
Here $d$ is the positive depth of the saddle. The paper supplies the **total** simulation scale $g$. Keeping only its smooth polynomial terms in $s$ is my hypothesis for a phase-only explanation of the extra width. In particular I do not use $g$ as the background and then add phase scattering. The gap opens at 87 K in these formulas, distinct from the 66 K bulk transition.

At 66 K the variance excess $g^2-s^2$ is 292.53 square meV. Even if all gap centers are allowed to move, matching the full target variance requires $D_*^2\ge D^2+292.53$. At $t=0.060$ inverse meV, (2) gives a TV discrepancy above 0.105 for $D_*=D$ and above 0.080 for $D_*=1.1D$. The corresponding 72 K bounds exceed 0.135 and 0.114. These are model discrepancies, **not** estimates of an experimental error bar. Static textures satisfying (1) with that smooth background cannot reproduce the full supplementary target. This does not exclude a phase-dependent dynamical self-energy, a larger normal self-energy, or pairing amplitude fluctuations.

## Shallow-band example with a temperature-dependent phase correlator

Along the antinodal cut take the minimal quadratic interpolation $\epsilon(k)=d[(k/k_F)^2-1]$ measured from the saddle along the rising direction. It matches the measured depth input and crossing, without a full tight-binding fit. Approximate the gap locally by its antinodal value. In a domain with phase $\theta_0+u k_F x$, the fixed laboratory electron at $k_F$ couples to the hole at $(u-1)k_F$. The exact matrix, binding energy and negative-pole electron residue are
$$ H_u=\begin{pmatrix}0&D\\D&-h\end{pmatrix},
\quad h=d(u^2-2u),\quad B=(h+\sqrt{h^2+4D^2})/2,\quad Z=D^2/(D^2+B^2). $$
The poles are $-B,D^2/B$ with weights $Z,1-Z$. The curvature term in $h$ and the weights are retained even for $d<D$. With $|u|\le1/2$ the conditional distribution of $B$ after reweighting by $Z$ still lies between $B(-3d/4)$ and $B(5d/4)$, writing $B$ as a function of $h$. Its variance is at most one quarter of the squared span, by the interval variance bound. At 66 K this gives 11.55 square meV, under 4% of the extra **branch variance** if the target branch is interpreted literally. This percentage is conditional on the cutoff, local constant gap, dispersion and background. It is not a bound on a single-peak fit to overlapping branches.

For a reproducible forward example use probability $w=(1-T/66)_+$ of $u=0$ and otherwise a uniform law on $[-1/2,1/2]$. Its phase correlator is $w+(1-w)\operatorname{sinc}(k_F x/2)$, with $\operatorname{sinc}(z)=\sin z/z$. This is a static ensemble of large plane-wave domains, not a thermodynamic determination of $w$. The occupied component has area $\mathbb E Z$, rms width $\sqrt{s^2+\operatorname{Var}_Z B}$, and maximum $\max_x\mathbb E[Z G_s(x+B)]$. Its log curvature is $-1/s^2$ plus the variance of the centers under the local posterior weights divided by $s^4$. The span below $2s$ therefore makes bisection of the derivative unambiguous. Results from [the script](verify.py) are

| K | width in meV | maximum per meV | target branch width |
|---|---:|---:|---:|
|35|11.308|0.01748|11.403|
|60|12.147|0.01616|18.019|
|66|12.408|0.01578|21.047|
|72|12.679|0.01542|23.122|
|80|13.077|0.01487|24.546|

The script checks both poles against the moment identities and repeats the integration at two resolutions. A direct test on real data would need absolute spectral normalization, treatment of bilayer and incoherent weight, a separately constrained background and the experimental resolution. A quasiparticle Lorentzian core width in a weak-pairing phase-fluctuation calculation is not a Gaussian variance. Equations (1)–(2) constrain redistribution over the whole band even when the core alone appears to follow such a linewidth law.
