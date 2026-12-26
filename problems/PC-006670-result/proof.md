# A ray node without a decay-rate split in a harmonic chain with transported color

**Partial result**. Partial result for a quadratic harmonic chain and a nonlinear transported-label probe. The case of an interacting locally equilibrating density, including the large-q SYK question, remains open.

The leading ray law and its sign change are due to [arXiv:2605.19450](https://arxiv.org/abs/2605.19450), Eq. (43) (Eq. (A7) in v1) and the sign discussion in the appendix. In units with $`\hbar=1`$ its phase is $`\beta\lambda[a\Phi'(a)-\Phi(a)]/2`$. Taking $`\Phi=a^2`$, $`\lambda a^2=2u^2`$ and $`\beta=4`$ gives $`4u^2`$, including the first node at $`\sqrt{\pi/8}`$. The contribution here is a microscopic realization with a harmonic chain and nonlinear color probe, exact widths $`U,V`$, and the first nonzero term at each fixed node. At $`u_j=\sqrt{(2j+1)\pi/8}`$, $`tC/F`$ tends to $`(-1)^j[1+4\pi c(2j+1)]`$. Hence the nodes cost one power of time while the two absolute decay rates remain $`2u_j^2`$.

## A microscopic density

Take distinguishable particles on a line joined by springs, with

```math
H=\tfrac12\sum_j[p_j^2+(q_{j+1}-q_j-1)^2].
```

Use a periodic chain with winding equal to its length, average the translation uniformly, and take the thermodynamic limit **before** long times. Each bond carries a two-state color with Pauli operator $`s_j^z`$ and zero field. It travels at $`Q_j=(q_j+q_{j+1})/2`$. Define the Eulerian density

```math
n(x)=\sum_j s_j^z\,g(x-Q_j)
```

with a unit-area Gaussian of variance one. Its integral is conserved. The current has each term replaced by the anticommutator with $`\dot Q_j`$ divided by two, by the kinetic-energy commutator. Color averaging kills all distinct-bond terms and the disconnected mean is zero. Thus this is a collective correlation equal to the self scattering function. The interaction between particles is essential: free tags would broaden ballistically.

Use $`G(x,t)=\langle n(x,t)n(0,0)\rangle`$, $`C=\operatorname{Re}G`$, and $`F=G(x,t-i\beta/2)`$. The last equality follows by cycling the thermal factors. The thermodynamic center-of-mass velocity variance vanishes, leaving only relative displacements. Fourier transforming in physical space evaluates an ordered product of exponentials of linear phonon coordinates. The Gaussian identity for such a product (or BCH with scalar commutator) gives $`\widehat G(k,t)=\exp(-k^2 U/2)`$, with bond factor $`\cos^2(p/2)`$ and dispersion $`w=2|\sin(p/2)|`$. The unit bond density fixes the normalization. Changing from $`p`$ to $`w`$ yields

```math
U=2+\int_0^2\frac{\sqrt{1-w^2/4}}{\pi w}\{\coth(2w)(1-\cos wt)+i\sin wt\}\,dw.
```

The two probes give the additive 2. The half-period shift gives the real width

```math
V=2+\int_0^2\frac{\sqrt{1-w^2/4}}{\pi w}[\coth(2w)-\cos(wt)/\sinh(2w)]\,dw.
```

Inverting, write $`P(W)=(2\pi W)^{-1/2}\exp[-x^2/(2W)]`$. Then $`C=\operatorname{Re}P(U)`$ and $`F=P(V)`$. These formulas retain the quantum commutator even at large time.

## Endpoint estimates and all rays

Let $`A=1/4,B=1/2`$ and

```math
c=2-\frac{1}{4\pi}+\int_0^2\left(\frac{\sqrt{1-w^2/4}\coth(2w)}{\pi w}-\frac1{2\pi w^2}\right)dw.
```

It is positive: use $`\coth(2w)\ge1/(2w)`$ and $`\sqrt{1-w^2/4}\ge1-w^2/4`$. Then

```math
U=At+c+iB+O(t^{-3/2}),\qquad V=At+c+O(t^{-3/2}).
```

Indeed the full positive-axis integrals of $`(1-\cos wt)/(2\pi w^2)`$ and $`\sin(wt)/(\pi w)`$ give $`At,B`$. Subtract those kernels extended through infinity. For the real cosine transforms the remainder starts smoothly even at zero, for the imaginary sine transform smoothly odd. The tail and its derivatives vanish at infinity and integration by parts controls that end. At 2 the only nonsmooth term is a square-root cusp, giving order $`t^{-3/2}`$ by cutting at distance $`1/t`$ and integrating twice by parts on the complement. The change from the real part to $`V`$ is a cosine transform with factor $`\tanh(w)/w`$ times the same edge weight. This proves both expansions. In particular the density has conventional diffusive scaling with $`2D=A`$.

Now put $`x=ut`$. One obtains

```math
F\sim(2\pi At)^{-1/2}\exp[-u^2 t/(2A)+u^2 c/(2A^2)].
```

The complex ratio $`P(U)/P(V)`$ has constant phase $`\theta=u^2 B/(2A^2)`$ at leading order. More precisely its logarithm is

```math
i\theta+\frac{u^2 B^2}{2A^3 t}-\frac{i}{t}\left(\frac B{2A}+\frac{2c\theta}A\right)+O(t^{-3/2}).
```

Thus $`C/F\to\cos\theta`$. For the unique interior node $`\theta=\pi/2`$, $`t C/F\to B/(2A)+2c\theta/A>0`$. The logarithmic rates of the absolute values are consequently equal everywhere, including at that node.

## Why the tempting outer saddle fails

The leading ray law and its sign change are due to [arXiv:2605.19450](https://arxiv.org/abs/2605.19450), Eq. (43) (Eq. (A7) in v1) and the sign discussion in the appendix. In units with $`\hbar=1`$ its phase is $`\beta\lambda[a\Phi'(a)-\Phi(a)]/2`$. Taking $`\Phi=a^2`$, $`\lambda a^2=2u^2`$ and $`\beta=4`$ gives $`4u^2`$, including the first node at $`\sqrt{\pi/8}`$. The calculation above realizes this case of the paper. The finite-time correction determines what happens where the leading multiplier vanishes.

Using a positive diffusion Gaussian for $`C`$ in the thermal convolution would minimize $`u^2/(4D y)+\pi|y-1|/\beta`$ over positive time ratios $`y`$. The new saddle starts at $`u=\sqrt{4\pi D/\beta}`$. At the outer saddle the local ray speed is exactly this critical speed. Here the microscopic symmetrized function has a node of its leading amplitude there and changes sign across it. A Laplace principle on absolute values discards cancellations. The exact half-period calculation above shows that even the putative outer exponential does not survive. Diffusion in the central window alone cannot justify the extrapolation.

## Scope of the velocity comparison

[arXiv:2605.19450](https://arxiv.org/abs/2605.19450) uses a reversible propagation speed for the hydrodynamic density and a separation between local equilibration and current relaxation. Here a chain of coupled masses diagonalizes into free phonons. The conserved color is carried by individual tags and the signal is self scattering. The maximal phonon group speed does not impose a cone on their positions. The Gaussian formulas above hold at every real displacement, including $`|x|>vt`$. No local-equilibration hierarchy for an interacting density is established. This example tests the positive-kernel extrapolation and leaves the hydrodynamic prediction under its own assumptions open.

For instance, for any fixed ray speed $`u>1`$, expanding the displayed Gaussian with $`U,V`$ as above still gives the same phase $`4u^2`$. The exterior nodes repeat at $`u_j=\sqrt{(2j+1)\pi/8}`$ for $`j\ge1`$. At each fixed node set $`\theta_j=(2j+1)\pi/2`$. The real amplitude correction multiplies a vanishing cosine. The phase correction instead gives
```math
\lim_{t\to\infty} t\,C/F=(-1)^j D_j,\qquad
D_j=\frac B{2A}+\frac{2c\theta_j}{A}=1+4\pi c(2j+1).
```
Thus both the magnitude and the sign vary. The first three limits are approximately 28.1, −82.2 and 136.4.

For bounded $`z`$ at $`x=u_jt+z`$, the same expansion gives $`tC/F=(-1)^j(D_j-8u_j z)+O(t^{-1/2})`$, uniformly because the logarithm is affine in $`x^2`$. The corresponding positive zero has
```math
x_j(t)=u_jt+\frac{D_j}{8u_j}+O(t^{-1/2}).
```
Indeed the exact phase is $`-\arg(U)/2+x^2\operatorname{Im}(U)/(2|U|^2)`$, strictly increasing for positive displacement at late times. Bracketing the root with the expansion proves the stated error. These are fixed-index statements. They give no uniform expansion when the number of the node grows with time.

## Context and sources

The leading ray law and its sign change are due to [arXiv:2605.19450](https://arxiv.org/abs/2605.19450), Eq. (43) (Eq. (A7) in v1) and the sign discussion in the appendix. In units with $`\hbar=1`$ its phase is $`\beta\lambda[a\Phi'(a)-\Phi(a)]/2`$. Taking $`\Phi=a^2`$, $`\lambda a^2=2u^2`$ and $`\beta=4`$ gives $`4u^2`$, including the first node at $`\sqrt{\pi/8}`$.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6670) · [arXiv 2605.19450](https://arxiv.org/abs/2605.19450)
