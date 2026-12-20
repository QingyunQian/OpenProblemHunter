# Opposite faces, diagonal mirrors and the Josephson phase in Sr₂RuO₄

[PC-8005](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8005) asks a compatibility and discrimination question. There is no unique angular trace fixed by naming the two bulk irreducible representations. We give exact transformation rules, conditions for a shifted interference pattern, and one explicit mixed-orbital tunneling calculation for both candidates.

**Result.** Both candidates can produce a first-harmonic $\pi$ offset in a pair of inequivalent contacts. Neither has an intrinsic opposite-face $\pi$ offset under a full twofold rotation of the device in a single domain. A useful phase test uses mirror-related orientations **about a diagonal**: the two candidate laws differ by exactly $\pi$, even away from the diagonal. This test survives orbital mixing if the contacts are transformed as well. A direct comparison of two independently fabricated contacts has no such guarantee.

## 1. Define the measurement and the symmetry operation

Let the in-plane normal into the counterelectrode be $n=(\cos\theta,\sin\theta)$, with axes along the crystal axes. Use the same bank-to-bank phase convention on both arms. For the first harmonic write $I=\operatorname{Im}(J e^{i\varphi})$, with current units absorbed into $J$. The measured relative phase is $\arg(J_2J_1^*)$ wherever both coefficients are nonzero. A zero has no assigned phase. Define

$$
S=s'+i d_{xy}\quad(A_{1g}+iB_{2g}),\qquad
D=d_{x^2-y^2}+ig_{xy(x^2-y^2)}\quad(B_{1g}+iA_{2g}).
$$

The component amplitudes are real with the indicated relative phase in a chosen domain. The labels refer to the transformation of the **entire** pair matrix, including orbital and spin indices. Denote barrier, interface fields, reconstruction, orbital hopping matrices and faceting by $\xi$. Under a crystal operation $R$, the symmetry comparison is between $(n,\xi)$ and $(Rn,R\xi)$. Even a mirror-breaking interface can have a precisely mirror-related partner.

For nonmagnetic, time-reversal covariant junctions in zero field, write $J=J_R+iJ_I$ in the indicated bulk gauge. Complex conjugating the condensates conjugates $J$ by reversing the current-phase relation. A common minus sign on the two components adds $\pi$ to the superconducting phase. Acting on each real basis component by its one-dimensional character thus gives

| Transformed contact | $S$ | $D$ |
|---|---|---|
| $C_{2z}$, $\theta+\pi$ | $J$ | $J$ |
| $C_{4z}$, $\theta+\pi/2$ | $J^*$ | $-J^*$ |
| axial reflection, $-\theta$ | $J^*$ | $J^*$ |
| diagonal reflection, $\pi/2-\theta$ | $J$ | $-J$ |

The first and last rows do not require conjugation. They follow by changing variables in the junction free energy and remain true for spin-orbit-coupled orbitals and any transparency. For harmonic number $l$, replace each overall minus sign by $(-1)^l$. The diagonal result follows because both $D$ components are odd under $x\leftrightarrow y$, while both $S$ components are even. For a self-mirror diagonal contact the $D$ first harmonic and **every** odd harmonic must vanish. In a first-harmonic null, second harmonics can still carry current. An accidental cancellation can suppress $S$ too, so use two off-diagonal mirror partners for a non-null test.

For a fully covariant family these rules give the general first-harmonic angular expansion (ordinary Fourier sense):

$$
J_S=\sum_{j\ge0}a_j\cos4j\theta+i\sum_{j\ge0}b_j\sin(4j+2)\theta,\quad
J_D=\sum_{j\ge0}c_j\cos(4j+2)\theta+i\sum_{j\ge1}d_j\sin4j\theta .
$$

Coefficients are real and depend on the device. In particular on non-null axial contacts related by a quarter turn the shifts are zero and $\pi$, respectively. The diagonal reflection test compares complex coefficients directly and cancels the arbitrary global gauge of a domain.

## 2. What breaks the opposite-face rule?

For a specific pair set $E=(J_1+J_2)/2$, $O=(J_1-J_2)/2$. Then

$$
J_2J_1^*=|E|^2-|O|^2+2i\,\operatorname{Im}(EO^*).
$$

Thus an exact $\pi$ shift requires and suffices that $\operatorname{Im}(EO^*)=0$ and $|O|>|E|$. On a mirror axis with real amplitudes, dominance is an open inequality. Off axis, phase alignment matters even when the odd term is large. A residual asymmetry with $|O|<|E|$ cannot give even a negative real part. Merely breaking inversion at the surface does not ensure a nonzero $O$: a reconstruction rotating with the normal may be present on both faces and still satisfy the first row of the table.

[Lindquist and Kee](https://arxiv.org/abs/2210.00554), Eqs. (18)–(24) and Fig. 3, discuss competing tunneling contributions from interorbital pairing and mirror-breaking hopping, including sign changes near nodal directions. Our distinction is between changing the normal or selected hopping terms and rotating **every** junction datum. Any opposite-face effect for the two $C_{2z}$-even states needs a contribution odd under the actual contact comparison, a different domain, or an additional phase bias. Local odd components transform along with the interface that induces them. We exhibit a separate orbital-selectivity mechanism below.

## 3. A three-orbital example with a closed angular response

Work to leading pair-tunneling order near a regime where linearization in both amplitudes is appropriate. Use a cylindrical Fermi-surface model with $xz,yz$ projectors along $u_\phi=(\cos\phi,\sin\phi)$ and $u_\phi^\perp=(-\sin\phi,\cos\phi)$ and a third $xy$ orbital. These first two eigenvectors diagonalize an orbital Hamiltonian with splitting proportional to $\cos(2\phi)\tau_z+\sin(2\phi)\tau_x$. The off-diagonal term mixes orbitals. Use positive integrated band weights $1+\eta,1-\eta,1$, $|\eta|<1$. Choose the gap on the two mixed sheets as $G$, on the third as $-G$, a sign choice allowed by both representations. Take

$$
G_S=1+0.2\cos4\phi+0.65i\sin2\phi,\qquad
G_D=\cos2\phi+0.65i\sin4\phi.
$$

Let a real tunnel row have amplitudes $(x,y,\sqrt z)$, $(x,y)=(n_y,n_x)+v$. The exchange of normal components makes the doublet transform relative to $xy$ as required: under a quarter turn $(n_y,n_x)$ transforms by minus the vector rotation, while $xy$ has character $-1$. The same rule holds for $v$ when the barrier is rotated. On opposite faces an additional **fixed** doublet $v$ can instead be supplied by a fabrication direction or an oriented orbital mixing at the contact. Equivalently conjugate a one-channel tunneling matrix by an interface orbital rotation taking the channel to the normalized row and choose the overall transparency proportional to its squared norm. This allows local mirror breaking with real, spin-independent hopping. A common small tunnel scale can always be applied.

For a singlet band, second-order pair transfer contracts the two time-reversed tunnel amplitudes with its anomalous propagator. For the real projectors here their product is the squared band overlap. Linearizing the anomalous propagator gives the gap times a positive kernel (the two gap-independent propagator denominators are positive on the imaginary frequency axis). Put the common angular transmission in $K(\delta)=1+0.8\cos2\delta+0.15\cos4\delta>0$. With an even integrand a half-cylinder incidence average is equivalent to a full angular average. Up to an overall positive constant this gives

$$
J=\left\langle K(\phi-\theta)G(\phi)
\left[(1+\eta)(x\cos\phi+y\sin\phi)^2+
(1-\eta)(y\cos\phi-x\sin\phi)^2-z\right]\right\rangle_\phi .
$$

This is one explicit allowed band and interface model. In particular the sign opposition is important to the $S$ example: strictly same-sign real gaps on all transmitting sheets with a positive kernel would keep the real part positive and forbid exact opposition of two nonzero coefficients with positive real parts.

For a direct formula define $k_j=c_{|j|}e^{ij\theta}$ with $c_0=1$, $c_2=0.4$, $c_4=0.075$ and other coefficients zero. Put

$$
M_j=(x^2+y^2-z)k_j+\frac{\eta(x^2-y^2)}2(k_{j+2}+k_{j-2})
+\frac{\eta xy}{i}(k_{j+2}-k_{j-2}).
$$

Expansion of the integrand gives the full traces

$$
J_S=M_0+0.2\operatorname{Re}M_4+0.65i\operatorname{Im}M_2,\quad
J_D=\operatorname{Re}M_2+0.65i\operatorname{Im}M_4.
$$

The opposite coefficient is obtained by $v\mapsto-v$ at the same $\theta$ when $v$ is pinned. This isolates the cross terms linear in the pinned mixing. With $\eta=0.14$, $z=1.2025$ and $v=(0,0.45)$ the two axial contacts at $0,\pi$ have real amplitudes about $0.784,-0.932$ for $S$ and $0.202,-0.383$ for $D$. Both are $\pi$ pairs. At $30^\circ$ the opposite offsets are $175.14^\circ,171.48^\circ$, at $90^\circ$ they are $75.27^\circ,30.53^\circ$. With $v=(0.08,0.45)$ the axial shifts become $179.52^\circ,179.06^\circ$. The [verification](verify.py) independently integrates the projector formula and evaluates the finite Fourier expression on 360 normals per setting, including the symmetry-related control $v=0$. The numbers illustrate non-uniqueness. No interface parameters were fitted to Sr₂RuO₄.

## 4. Interference and discriminating measurements

In the negligible-inductance first-harmonic limit with effective flux $\Phi$ the critical current is

$$
I_c(\Phi)=|J_1+e^{2\pi i\Phi/\Phi_0}J_2|.
$$

A $\pi$ pair shifts the maximum by half a flux quantum. For equal areas in the axial example the zero-flux to half-flux current ratios are 0.0863 and 0.3096. Scaling the second contact area by 0.8411 and 0.5272 respectively gives a zero at zero flux. These interference curves realize the opposite-face signature discussed in [Li et al.](https://arxiv.org/abs/2509.19498), Introduction, citing the earlier phase-sensitive SQUID experiment. Current density across an extended arm replaces $J_j$ by its spatial Fourier integral in the field. For example a uniform rectangular arm gives the usual sinc envelope. An internal flux translates the pattern and can masquerade as a phase shift. The phase test requires compensating that flux and checking for higher harmonics and domain changes.

A concrete discrimination is to fabricate a same-domain pair at $45^\circ\pm\delta$ with their interface tensors related by reflection, then repeat at several non-null $\delta$. The extracted relative first-harmonic sign is positive for $S$ and negative for $D$. Compare an axial quarter-turn pair and a self-mirror diagonal junction as controls. Deliberately reversing pinned mixing or changing the domain distinguishes contact-induced changes from the mirror constraint. The observed opposite-face shift alone is compatible with both candidates given inequivalent orbital contacts. Establishing the microscopic parameters of a specific sample requires more angular and interface data.
