# A conditional partial-wave bound and an obstruction to packet convergence

## Revised result

The truncation is conditional. An exchange term with nonzero imaginary-power coefficient obstructs a width-independent packet limit. The heat-kernel estimate is purely a resolution bound. No interacting de Sitter Froissart theorem or uniform flat limit is established.

### A test of the missing packet hypothesis

[The exchange expressions, eqs. (4.91)–(4.92)](https://arxiv.org/abs/2404.05712) include a nonanalytic principal-series contribution even with the indicated zero choice of the homogeneous parameter. Test a nonzero coefficient of $P^{2i\mu}$, $\mu>0$, against a wavepacket with constant probability density on the three-ball of radius $\epsilon$ in total momentum. Its matrix element is multiplied by

$$
3\epsilon^{-3}\int_0^\epsilon P^{2+2i\mu}\,dP
=\frac{3\epsilon^{2i\mu}}{3+2i\mu}.
$$

Smooth approximations preserve nonvanishing since the multiplier has modulus one. Rescaling by $\lambda$ multiplies this by $e^{2i\mu\log\lambda}$. The conjugate term gives the other harmonic. Both coefficients must vanish in a convergent finite sum at this frequency: use sequences differing by arbitrary fixed offsets in log width and Fourier uniqueness. This rules out the packet assumption order by order for uncancelled exchanges of this type. It does not establish failure after nonperturbative resummation. Principal-series mass alone does not ensure stable particles, see [decay in de Sitter](https://arxiv.org/abs/0812.3513) and [particle stability](https://arxiv.org/abs/2402.05999).

The standard Froissart truncation below takes as inputs the analogues of Martin's fixed transfer analyticity and Jin–Martin polynomial control. The free WKB comparison supplies neither convergence of interacting matrix elements nor bounds uniform in curvature. Even the sequence $b_\ell=1$ illustrates the resolution effect: the heat sum is of order $1/\delta$ as $\delta\downarrow0$ by summing through $\lfloor1/\sqrt\delta\rfloor$ for a lower bound. Taking $\sqrt\delta=M/p$ yields area of order $1/M^2$, whereas $M/(p\log R)$ builds in a logarithmically growing length by hand. No dynamical constraint follows from that choice.

A useful high-energy observable is the absorptive part **per normalized center-of-mass dilation packet**. Here is a bound for it at fixed $H$, with an explicit angular locality assumption and a resolution-dependent version without it. The fixed-background mass assumption alone does not supply the angular hypothesis. This is a statement about on-shell transition probabilities and their forward sum. It does not assume a conserved Poincaré-patch energy or divide by a time delta function.

## 1. From on-shell amplitudes to a contractive observable

Use a stable pair of equal masses $m>3H/2$ for notation. Use the asymptotic normalization with momentum measure $d^3k$ (absorb other one-particle weights by a unitary map). Assume an isometric transition operator into all channels commuting with spatial translations, rotations and the patch dilation. Identify incoming and outgoing one-particle phase conventions by the free transition. Equivalently it suffices that the resulting elastic two-particle compression is a covariant contraction. This is a substantive unitarity hypothesis if the vacuum or the representation changes. The on-shell projection and cutting framework is discussed in [2309.07092](https://arxiv.org/abs/2309.07092) and [2404.05712](https://arxiv.org/abs/2404.05712).

Use total momentum $\mathbf P$ and relative momentum $\mathbf k$. Require a weak center-of-mass limit obtained by putting the same normalized radial packet of width $\epsilon$ in $\mathbf P$ on both sides and sending $\epsilon\downarrow0$, independent of a fixed rescaling of that width. This avoids assigning a norm to an arbitrarily chosen fiber at a null set. Each compression has norm at most one, hence so does the limit. Rotations commute with it and dilations do too, since they only rescale the auxiliary width and act on the relative variable. With the BD scaling convention one may remove constant representation characters by choosing the origin of the generator.

Put $r=\log(|\mathbf k|/k_*)$, multiply the relative wavefunction by $|\mathbf k|^{3/2}$, and Fourier transform $r$ to $\omega$ with unitary normalization. Dilations are translations of $r$. Rotations act on $S^2$. The limiting elastic operator is a multiplier $S_\ell(\omega)$ by joint spectral decomposition, with $|S_\ell|\le1$ almost everywhere. Restrict to even waves for identical bosons. In particular **scaling up all comoving momenta at fixed ratios would not be a high-energy test**.

Use the dimensionful variable $E=H\omega>2m$, with sign chosen by the generator in §4, and the angular scale $p=(E^2/4-m^2)^{1/2}$. A wave packet with a narrow fixed fractional bandwidth about $E$ uses the normalized average of $S_\ell$ over that window. This is still contractive. All bounds apply to these packet coefficients, or almost everywhere to the fibers when the hypotheses hold there.

Let $a_\ell=(S_\ell-1)/(2i)$ and $b_\ell=\Im a_\ell$. Then

$$
0\le |a_\ell|^2\le b_\ell\le1,\qquad
4b_\ell=|1-S_\ell|^2+1-|S_\ell|^2.
$$

The last term counts leakage from the selected elastic state, including packet distortion if averaged. Define

$$
B_H(E,x)=\sum_\ell(2\ell+1)b_\ell P_\ell(x),\qquad
\Sigma_H(E)=4\pi B_H(E,1)/p^2 .
$$

The normalization is the usual distinguishable-particle partial-wave area convention. Symmetrization can change an overall factor. At finite curvature this defines an area-normalized inclusive strength.

## 2. A conditional unsmeared forward bound

Here is an explicit sufficient locality and growth input, posed for the on-shell angular variable. For some $\tau_H>0$, $C_H>0$, $N\ge0$ and $R=1+E/E_*$, require continuation of the absorptive kernel into an ellipse with foci $\pm1$ containing

$$
x_H=1+\tau_H/(2p^2)=\cosh\alpha_H
$$

strictly inside, and $|B_H(E,x_H)|\le C_H R^N$. The Legendre series converges there by ellipse analyticity (polynomial approximation on a slightly larger ellipse and orthogonality suffice). A bound for the full complex angular amplitude implies this one by Schwarz reflection and taking its absorptive combination. The scale $\tau_H$ has units of momentum squared.

For $\alpha>0$ the integral representation of $P_\ell(\cosh\alpha)$ restricted to $0\le\varphi\le\pi/3$ gives

$$
P_\ell(\cosh\alpha)\ge \tfrac13
(\cosh\alpha+\tfrac12\sinh\alpha)^\ell\ge\tfrac13 e^{\ell\alpha/2}.
$$

The last step is convexity of the exponential. Positivity outside the physical interval and the individual unit caps inside it now give **for every integer $L\ge0$**

$$
B_H(E,1)\le(L+1)^2+3 C_H R^N e^{-(L+1)\alpha_H/2}. \tag{1}
$$

One can take $L=\lceil 2\log(1+3 C_H R^N)/\alpha_H\rceil$. Since $\alpha_H=2\operatorname{arsinh}(\sqrt{\tau_H}/(2p))$, at high energy this yields

$$
B_H(E,1)=O_H(1+p^2\log^2 R/\tau_H),\qquad
\Sigma_H(E)=O_H(p^{-2}+\log^2 R/\tau_H).
$$

The same proof allows an energy-dependent $\tau_H(E)$ by keeping (1). For unequal masses use the usual two-body relative momentum at the chosen comparison energy. There is no claim of an optimal universal prefactor.

## 3. What survives without an ellipse

A heavy particle need not generate a nonzero analytic transfer radius. For example the principal-series small-momentum solutions contain $(s^2)^{\pm i\mu}$ in a collapsed exchange. For elastic kinematics $s^2=2|\mathbf k|^2(1-x)$ at equal radial momenta. One must check whether the projection and any subtraction remove such terms before invoking §2. The existence of massive fields is not a derivation of that removal.

There is a finite-resolution result using only the contraction. Average the forward angular kernel by the spherical heat kernel of parameter $\delta>0$. This is a positive normalized angular measurement with multipliers $e^{-\delta\ell(\ell+1)}$. Then

$$
0\le B_{H,\delta}(E,1)\le \sum_{\ell\ge0}(2\ell+1)e^{-\delta\ell(\ell+1)}
\le 1+3/\delta .
$$

For $\ell\ge1$ use $2\ell+1\le3\ell$ and bound $\ell e^{-\delta\ell(\ell+1)}$ by $\int_{\ell-1}^{\ell}(x+1)e^{-\delta x(x+1)}dx$, whose sum is at most $1/\delta$. Thus at angular resolution $\sqrt\delta=M/[p\log R]$ the area-normalized strength is at most $4\pi/p^2+12\pi\log^2 R/M^2$. Here $M$ is the **chosen resolution scale**. One cannot take $\delta\to0$ at fixed $E$ in this estimate. Saturating $S_\ell=-1$ through an arbitrarily large cutoff and $+1$ above is a covariant contraction with an arbitrarily large forward sum. This operator example illustrates the missing input, without purporting to be a local QFT.

## 4. Why this energy has a flat comparison

The patch Killing generator dilates both conformal time and comoving positions. At a reference slice of unit scale factor its time component can be normalized to one by multiplying the dilation generator by $H$ and choosing its sign. On the radial log representation take $-iH\partial_r$. The phase convention identifying a packet with a local positive-energy pair at this slice is the Hamilton–Jacobi phase

$$
U_H(r)=\exp\left(\frac{i}{H}\int_0^r 2\sqrt{m^2+k_*^2 e^{2v}}\,dv\right).
$$

Indeed physical momentum redshifts with $\dot r=-H$ and differentiation in cosmic time gives the negative pair energy in the phase. The free principal-series frequency has an $O(H^2)$ mass-squared shift after removing dilution, harmless on compact momentum bands. Exactly,

$$
U_H^{-1}(-iH\partial_r)U_H=-iH\partial_r+2\sqrt{m^2+k_*^2e^{2r}} .
$$

On smooth compact radial packets this converges to multiplication by the flat center-of-mass energy. This is strong resolvent convergence by the common-core criterion, or by translating the packet by $Ht$ in the unitary group and taking the limit of its integrated phase. Thus a fixed spectral window becomes the ordinary energy window, away from its endpoints.

For a dynamical flat limit require convergence of the phase-matched compressed transition matrix elements to the flat elastic ones and uniform angular bounds with $\tau_H$ bounded below and $C_H,N$ bounded above. The spectral-window convergence then gives convergence of each fixed partial wave averaged in the window. The tail in (1) is uniformly small at fixed energy, so the forward sum also passes to the limit. The resulting bound is the usual Froissart order $\log^2 E$ for area or $E^2\log^2 E$ for forward absorptive strength. If the ellipse collapses with $H$, (1) explicitly shows why uniformity can fail. A different flat extraction from a total-energy scaling limit is studied in [2511.22623](https://arxiv.org/abs/2511.22623).

**Conclusion.** The unsmeared result is a theorem with stated angular and packet assumptions. It is not an inference of an ellipse, a unitary Fock representation or a uniform flat limit for every local de Sitter model. The resolution bound needs none of the ellipse assumptions.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
