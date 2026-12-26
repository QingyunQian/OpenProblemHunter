# The magnetic selection rule for a scalar valley splitting in LaNiGa₂

There are two different labels here. Call the inversion-related neighborhoods $+$ and $-$, and label the two bands *within* either by $a=1,2$. The observable tested below is a difference of the **total occupations** of the two neighborhoods. This distinction matters for the scenario near Eq. (13) of [the proposed valley mechanism](https://arxiv.org/abs/2602.12514). I use the inversion symmetry of the [Cmcm normal state](https://arxiv.org/abs/2109.06983). I do not assume an internal valley rotation symmetry.

## A bulk obstruction independent of the strength of spin–orbit coupling

Let $P=N_+-N_-$ use inversion-related masks and include all partners at a given momentum. A common scalar splitting is $-hP$, with energy difference $2h$. Both spatial inversion $\mathcal I$ and time reversal $\mathcal T$ exchange the masks. Thus $P$ is odd under each separately and even under $\mathcal I\mathcal T$. A uniform spin or orbital dipole $M$ is axial and time odd, hence odd under $\mathcal I\mathcal T$.

Assume the parent superconducting phase preserves the product up to a gauge transformation. This includes a time-reversal-invariant single-parity singlet. In a domain selected by $h$, adding any amount of ordinary centrosymmetric spin–orbit coupling preserves the product. With a uniform magnetic source $B$ the antiunitary maps the Hamiltonian at $(h,B)$ to that at $(h,-B)$. The real eigenvalues coincide. The thermodynamic potential is even in $B$ **at fixed splitting**, so every differentiable branch preserving this symmetry has zero moment at $B=0$. Equivalently, a symmetry-invariant density operator has real expectation of the Hermitian dipole, equal to its own negative. The result survives elimination of $h$ on any such branch and holds to all orders. A cusp from independent spontaneous breaking of the product is an additional order, outside this mechanism.

This gives zero rather than a small adjustable conversion coefficient. A nonzero local field at a generic probe site is a different observable: two inversion-related sites may carry opposite fields. A spatially resolved internal-field distribution need not vanish in a state with zero uniform moment. This qualification matters when interpreting muon data.

## A second obstruction in the paired blocks

With zero pair momentum a term in a patch singlet is
\[
 D_{ab}(k)c^\dagger_{+,k,a,\uparrow}c^\dagger_{-,-k,b,\downarrow}
 -D_{ab}(k)c^\dagger_{+,k,a,\downarrow}c^\dagger_{-,-k,b,\uparrow}.
\]
Every such term commutes with $P$ regardless of $D$, since it adds one particle per valley. The same holds with general spinor indices. A symmetric spin-singlet valley tensor by itself cannot have arbitrary direction in a space of freely rotatable valleys: its equal-valley entries carry total crystal momentum $\pm2K$ for valley centers $\pm K$. These momenta are not reciprocal vectors for distinct inversion partners. They require an additional translation-breaking channel. Interband structure in the opposite-valley block is unrestricted by this argument.

In a translation-invariant quadratic patch theory with a gapped balanced vacuum the scalar splitting shifts quasiparticle energies by $\pm h$, since the particle and opposite-valley hole have the same valley charge. At zero temperature there is **no** change of imbalance for $|h|<E_{\min}$. An equivalent many-body statement holds if $P$ is conserved: the plateau extends up to the infimum of the positive excitation energy divided by absolute nonzero charge. Intervalley scattering that does not conserve this charge invalidates the plateau argument, but does not invalidate the first symmetry test.

## An explicit residual-interaction calculation

Take paired branches with the same constant gap $\Delta>0$, a constant density of states $D$ per valley including spin and both bands over $[-W,W]$, and exchange energy density $-Ip^2/2$ with $p=\langle P\rangle/\mathcal V$, $I>0$. Mean-field decoupling costs $h^2/(2I)$ and requires $h=Ip$. At temperature $T$ in energy units, with $E_\xi=\sqrt{\xi^2+\Delta^2}$ and Fermi function $f$,
\[
 p(h)=D\int_{-W}^{W}\!\![f(E_\xi-h)-f(E_\xi+h)]\,d\xi,\quad
 F(h)-F(0)=\frac{h^2}{2I}-\int_0^h p(s)\,ds .
\]
At $T=0$ and $h>0$ this is $p=2D\min(W,\sqrt{(h^2-\Delta^2)_+})$. At positive temperature $-f'$ is even and decreasing in absolute argument, so the Fermi difference decreases for $E\ge0$. Replacing $E_\xi$ by $|\xi|$ and extending the integral to the line gives $p(h)\le2Dh$. Hence if $2DI<1$ the only minimum has splitting **zero**, even allowing a first-order jump. The same comparison holds after minimizing over $\Delta$ with any $h$-independent pairing cost, since it holds at each fixed $\Delta$. The normal-state zero-temperature valley Stoner threshold is $2DI=1$. In this model ordinary singlet gapping cannot induce a splitting in an otherwise subcritical metal.

To see the missing information explicitly, allow a residual interaction depending on condensate density, with $2D I(0)<1$ in the normal phase. Fix a nonzero gap by a stiff amplitude potential. At zero temperature choose $I(\Delta)$ sufficiently large that $2DWI>\sqrt{W^2+\Delta^2}$ and
\[
 2D^2 W^2 I > D\int_{-W}^W E_\xi\,d\xi .
\]
Then the saturated solution $h=2DWI$ has negative free-energy difference, by integrating the occupied branches. No unsaturated positive stationary point is a minimum since $p(h)/h$ increases strictly there. The two selected domains have splitting magnitude $4DWI$ yet still no uniform moment from the scalar conversion. This extreme blocked-patch example can coexist with a condensate on spectator sheets. It illustrates nonuniqueness of the energy prediction rather than a proposed fit.

The residual kernel and the superconducting representation needed to choose between branches are not fixed by the normal-state crossings. An independent time-odd, inversion-even band order, a further inversion-odd time-even structural field, or boundaries can change the magnetic selection rule. I have not computed a material-specific splitting or local probe-field pattern.
