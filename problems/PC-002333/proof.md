# An energy and stiffness test using the same interstripe valleys

Here are two necessary tests for a self-bound coherent array in the [strictly two-dimensional model](https://arxiv.org/abs/2208.05028). The comparison with isolated strips includes an explicit kinetic price for cutting a quantum fluid. There is no assumption of separate conservation of the particle number in each stripe.

## Cutting without assigning particles permanently to stripes

Write $D=C_{dd}/(4\pi)$, $s=\sin\theta$, $d$ the proposed spacing and $w<d$ a valley width. Use a periodic partition $\sum_j u_j(y)^2=1$, with $u_j=1$ in the core of stripe $j$. In each valley interpolate between adjacent functions by $\cos(\pi t/2),\sin(\pi t/2)$ for $t$ running from zero to one across width $w$. Let $\eta$ be the fraction of particles in these valleys in the selected state. Denote by $e_{\rm strip}$ the infimum per particle over isolated Dirichlet strips of width $d+w$ with arbitrary positive occupancy at the same longitudinal period. Use the same longitudinal interaction prescription. For a transverse torus use unwrapped single-strip distances and periodized interactions in the array, or retain the image term specified below. Let
\[
 B=\frac1N\left\langle \sum_{i<k} V(r_i-r_k)
 \left(1-\sum_j u_j(y_i)^2 u_j(y_k)^2\right)\right\rangle .
\]
With common within-strip interactions,
\[
 e_{\rm array}-e_{\rm strip}\ \ge\ B-\frac{\hbar^2\pi^2}{8mw^2}\eta .
\]
Indeed localize the full wavefunction by each product $\prod_i u_{j_i}(y_i)$ and sum the unnormalized energies. The cross kinetic terms cancel by differentiating the partition, and the extra diagonal term per particle is exactly the term subtracted above. In each localization, particles with equal label remain bosonic and the within-label Hamiltonian is bounded below by its population times $e_{\rm strip}$. The sum of all different-label contributions gives $B$ with the original pair density. This proves the bound even for entangled stripes. At finite transverse period add to $B$ the expected within-label difference of array and strip potentials per particle. It vanishes for fixed $d,w$ in the fixed-density, fixed-aspect thermodynamic limit since transverse images at distance of order $L_\perp$ contribute at most $O(N/L_\perp^3)$ per particle, including the longitudinal image sum. For a selecting potential of magnitude $\epsilon$ the bound costs at most another $\epsilon$ before removal. A still lower isolated-stripe benchmark only strengthens exclusion. Finite clusters attaining a low per-particle energy are allowed in the separated comparison.

## How much longitudinal correlation is needed?

For two independent straight cores separated by $b$ and uniform along their axes the exact pair integral per product of line densities is
\[
 \int V(x,b)\,dx=2D(1-s^2)/b^2+63\pi A/(256 b^{11}).
\]
This follows by $u=x/\sqrt{x^2+b^2}$ in the dipolar term and a beta integral in the core term. At finite tilt below $\pi/2$ there is an unscreened repulsive inverse-square term despite the attractive angular sectors. For a periodic array of zero-width lines at density $\nu$ per length the cross energy per particle is
$2D\nu\cos^2\theta\,\zeta(2)/d^2+63\pi A\nu\zeta(11)/(256d^{11})$.
This is a cross-term check, not a wavefunction with finite transverse kinetic energy.

More generally suppose the longitudinal cross pair factor satisfies $|g(x)-1|\le\delta$ at a given transverse separation. The integral is bounded below by
\[
 \frac{D}{b^2}\left[2(1-s^2)-\delta\left(\frac8{3\sqrt3\,s}-2(1-s^2)\right)\right]
 +(1-\delta)\frac{63\pi A}{256b^{11}}.
\]
Indeed the absolute dipolar integral reduces to $\int_{-1}^1|1-3s^2u^2|du$, split at $|u|=1/(\sqrt3s)$. The same estimate applies after averaging over finite disjoint core profiles if the uniform bound holds conditionally. It is not appropriate at contact in overlapping valleys. Those contributions must be integrated with the actual pair density in $B$. Thus ignoring the valleys or treating separated stripes as attractive solely from head-to-tail geometry can give an incorrect binding criterion.

## Twist in the frame of the selected pattern

Apply a product phase $\exp(i\sum_i f(y_i))$ to the zero-twist ground state at fixed positive pinning. Let $f$ gain $\Phi$ over one transverse period, with constant gradient only in the valleys. The real ground state has no initial current. Its per-particle energy increment is at most $\hbar^2\eta(\Phi d/(L_\perp w))^2/(2m)$. Consequently
\[
 0\le f_\perp\le \min(1,\limsup_{\epsilon\downarrow0}\limsup_{\rm bulk}\eta d^2/w^2).
\]
The lower bound is diamagnetic. Optimizing the one-body phase gives the usual harmonic-density bound, also relevant to [superfluid tensor calculations](https://arxiv.org/abs/2308.14001). In particular a sequence with empty limiting valleys at fixed width fraction cannot retain positive transverse stiffness. For such a sequence positive limiting $B$ would already exclude energetic stability. Conversely binding with positive $B$ requires $\eta\ge8mw^2B/(\pi^2\hbar^2)$ in the limit. Neither inequality is a lower bound on coherence.

All tests refer to pinned states with the twist derivative taken first, addressing the distinction in [#4735](https://github.com/OpenRSI-Foundation/physics-commons/issues/4735). The actual selected pair density, valley weight, and long-distance one-particle matrix across stripes are still needed to decide the proposed liquid. [Trapped observations](https://arxiv.org/abs/2512.13280) do not supply these bulk quantities.
