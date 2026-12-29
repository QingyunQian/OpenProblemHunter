# A real-momentum quantization condition retaining both crossed four-body cuts

Yes. Use a larger intermediate object than a matrix with on-shell pair partial waves on both sides. Keep the *relative three-momentum of the pair on each side* in addition to the spectator. Keep explicit four-body propagation between emission and absorption, including the reversed time order. It can be eliminated **after** discretization. This gives an alternative quantization condition. It costs more indices and has more off-shell parametrization freedom than the usual on-shell condition.

## Assumptions and precision

Work in a local, massive, relativistic hadronic effective field theory with stable external particles. As usual in a field theoretic derivation, use a common UV regulator, include the counterterms of the theory, and interpret diagrammatic identities to all orders, or at the order of matching. A smooth rapidly decreasing regulator is convenient. Use an energy interval in a fixed total momentum and charge sector below the first *omitted* threshold, with a positive margin. For the example one may take invariant energies from the $N\pi\pi$ threshold up to strictly below $N\pi\pi\pi$, retaining this latter sector as well. Include every other channel open or nearly open there. Two-body or elementary poles need no assumption of absence in a retained space. If a separate pole is present in an eliminated resolvent, include it explicitly or retain that block.

Two distinct statements will be useful.

1. The finite-volume block and inverse identities below are exact with a regulator and defined inverse, including in nonperturbative Hamiltonian implementations.
2. Replacing high-channel kernels by volume-independent ones is justified order by order up to errors decreasing faster than every inverse power of $L$. For an analytic strip regulator and gapped analytic integrands the errors are exponential. No convergence of a strong-coupling expansion is presumed. One may keep the high-channel sums for the exact regulated version.

The input to fit can thus be smooth off-energy-shell kernels in a fixed scheme or the couplings of the hadron EFT. It is not necessary that an arbitrary list of such kernels come from a local theory. Use matched ones, retaining spectator delta functions and all induced many-body interactions. Finite data cannot fix arbitrary functions uniquely.

## Real-momentum cut rule

Use time-ordered perturbation theory, or the corresponding Hamiltonian $H=H_0+V$. Subtract the vacuum energy and work with an exact empty vacuum in the effective variables. To arrange the latter perturbatively, normal order and remove pure creation and annihilation terms at successive orders by a unitary transformation. For a pure creation monomial $C$ with coefficient $v$ use the anti-Hermitian generator $(v C-\bar v C^\dagger)/\sum_i\omega_i$ in $H\mapsto e^S H e^{-S}$. Its commutator with $H_0$ cancels the offending pair of terms. All such divisors are bounded away from zero. Retain all induced interactions. In particular keep the mixed cubic vertices for emission and pair creation from one pion. This convention avoids a volume-extensive vacuum subgraph in a projection by particle number. The same recursion is made in both volumes. Smooth massive kernels in the transformation preserve rapid spatial decay at each fixed order. Equivalently use vacuum-subtracted connected perturbation theory keeping the spectator factors.

Use orthonormal box occupation states and all three-momenta $2\pi\mathbf n/L$. A normalized external field at a vertex contributes $1/\sqrt{2\omega L^3}$ and a spatial integral contributes $L^3$ times a Kronecker delta. Include the usual spinors, statistical signs, occupation factors and instantaneous interactions as appropriate. The free cut energy is
\[
 d_\alpha=\sum_{j\in\alpha}\sqrt{m_j^2+\mathbf p_j^2},\qquad
 \sum_j\mathbf p_j=\mathbf P .
\]
All momenta in a cut are real. There is no demand $E=d_\alpha$. Use $C$ for the orthogonal projection on the retained cut states and $Q=1-C$. In the example keep the allowed one-, two- and three-body states (in particular $N\pi$ where allowed) and the four-body states including $N\pi\pi\pi$ and $NN\bar N\pi$. Internal quantum numbers or box irreducible representations can be projected after forming this space. The complementary operator and the retained kernel are
\[
 R_Q(z)=(z-QHQ)^{-1}_Q,\qquad
 U_L(z)=CVC+CVQ R_Q(z) QVC.
\]
Here and below the subscript on an inverse specifies its space. This gives an explicit cutting prescription: between successive retained cuts sum every string of vertices with only $Q$ cuts between them, with factors $1/(z-d_\alpha)$ on the intervening cuts. This includes disconnected spectator factors, self-energy terms and counterterms. A connected diagram through a retained four-body cut is never also added to the short-range three-body interaction.

Write $D=CH_0 C$. The quantization condition and the projected resolvent are
\[
 \boxed{\quad \det_C [E-D-U_L(E)]=0,\qquad
 C(z-H)^{-1}C=[z-D-U_L(z)]^{-1}_C .\quad}                 \tag{1}
\]
For infinite matrices use a zero mode, or regulate by finite sections and take limits. To prove (1), solve the $Q$ row of the eigenvalue equation as $Q\psi=R_Q QVC\psi$ and substitute in the upper row. The same elimination with an arbitrary source in $C$ proves the inverse formula. In finite sections the omitted determinant factor is $\det_Q(E-QHQ)$. At its zeros keep the coupled equations. The free levels have not been divided out.

Here is why this can be used with common infinite-volume input. At any fixed order, after extracting all momentum-conserving delta functions, every loop in a kernel string has only the indicated higher cut denominators. At real external momenta in the retained space each such intermediate $d_\alpha$ is bounded below by the boosted omitted threshold, by the mass-shell triangle inequality. No continuation to imaginary pair momentum has been made. Hence the denominators stay separated from zero for real loop momenta. With the smooth UV regularization the loop integrands have integrable derivatives of all orders. Poisson summation and repeated integration by parts give the stated error for replacing each independent loop sum by an integral. Dependent spectator delta functions are kept as exact identities. There is no independent vacuum delta function since every interaction has an incoming and outgoing particle. This estimate applies to the kernels, before inversion. Near poles apply (1) itself with the desired precision, rather than expanding the inverse in a small error. With a new open channel the same proof requires promoting that channel to $C$.

Let $A$ be the lower multiplicities and $B$ the retained four-body block. Thus $C=A+B$ as projections. Away from its poles one may use the smaller equation
\[
 U_{A,L}^{\rm eff}=U_{AA,L}
 +U_{AB,L}\,[z-D_B-U_{BB,L}]^{-1}_B\,U_{BA,L},
 \qquad \det_A[E-D_A-U_{A,L}^{\rm eff}]=0.                 \tag{2}
\]
This is a three-particle condition coupled to any required lower channels. The four-body inverse is a **box inverse**. Its sums, the box evaluation of its end vertices, and its iterations with three-body cuts specify exchange volume dependence. If singular use (1), or multiply by the eliminated determinant before taking a limit. This applies also to connected kernels and repeated changes of spectator. Cutting at every retained state gives a unique partition of each time ordering. Thus neither exchange rescattering nor an overlapping connected four-body excursion is silently counted as a smooth on-shell pair amplitude.

## Explicit crossed contribution

To see what (2) includes, first take a complex scalar $N$ of mass $M$ and real scalar $\pi$ of mass $m$, with Hamiltonian vertex $g N^\dagger N\pi$. Fix a pion spectator $\mathbf k$, initial and final active pion momenta $\mathbf p,\mathbf p'$, and write
\[
 \mathbf a=\mathbf P-\mathbf k-\mathbf p,\quad
 \mathbf b=\mathbf P-\mathbf k-\mathbf p',\quad
 \mathbf r=\mathbf a-\mathbf p'=\mathbf b-\mathbf p,\quad
 W=z-\omega_k .
\]
Use $e$ for mass $M$, $\omega$ for mass $m$. Suppressing the spectator identity, the contribution for this assignment with distinct pion occupations is
\[
 \frac{g^2}{L^3\sqrt{(2e_a)(2e_b)(2\omega_p)(2\omega_{p'})}}
 \frac{1}{2e_r}
 \left[
 \frac{1}{W-\omega_p-\omega_{p'}-e_r}
 +\frac{1}{W-e_a-e_b-e_r}
 \right].                                                \tag{3}
\]
Sum over assignments, or work in the occupation basis. The first cut contains the spectator, both active pions and the exchanged nucleon. In the second, the initial pion has made the final nucleon and an antinucleon of momentum $-\mathbf r$, with the initial nucleon and spectator still present. The second ordering can also be kept as a smooth kernel where safely separated. Direct $s$-channel propagation goes through $N\pi$ and is distinct.

For on-shell external particles $W=e_a+\omega_p=e_b+\omega_{p'}$. With $r^0=e_a-\omega_{p'}$ the two terms including $1/(2e_r)$ become exactly
\[
 \frac{1}{2e_r}\left(\frac1{r^0-e_r}-\frac1{r^0+e_r}\right)
 =\frac1{(r^0)^2-e_r^2}.
\]
The causal prescription follows by using $z=E+i0$ in both time orders. For a Dirac nucleon use the corresponding matrices at the two end vertices. Specifically the propagator decomposition for metric $(+---)$ uses
\[
 \frac{\not r+M}{r^2-M^2+i0}
 = \frac{1}{2e_r}
 \left[\frac{\sum_s u_s(\mathbf r)\bar u_s(\mathbf r)}{r^0-e_r+i0}
 +\frac{\sum_s v_s(-\mathbf r)\bar v_s(-\mathbf r)}{r^0+e_r-i0}\right].
\]
The reversed-order fermion sign converts the second box denominator accordingly. Sandwich these residue matrices between the two pion vertices, retaining their isospin ordering. Polynomial terms from energy-dependent numerators after pole division or canonical derivative couplings go into contact terms. Neither spin nor isospin changes the location of the pole where its residue is nonzero.

## Recovering and crossing the pair cut

For the on-shell pair projection only, put $s=(P-k)^2$ and $q^2=\lambda(s,M^2,m^2)/(4s)$, with $\lambda(x,y,z)=(x-y-z)^2-4yz$. At angle cosine $x$ between the initial and final nucleon in the pair rest frame,
\[
 u-M^2=M^2+2m^2-s+2q^2(1-x).
\]
The endpoint values are $M^2+2m^2-s$ and $(M^2-m^2)^2/s-M^2$. The scalar angular average is
\[
 \frac1{4q^2}\log\frac{(M^2-m^2)^2/s-M^2}{M^2+2m^2-s}
\]
with branch fixed by continuation from the physical amplitude. Thus for $M>m$ the cut has upper endpoint precisely $M^2+2m^2$. At no step of (1)–(3) is this logarithm sampled on the box grid. Projecting onto complex on-shell pair momenta *before* discretization and dropping the exchange graph would instead put a nonanalytic function under the spectator sum.

For instance in the total rest frame choose $M=4,m=1,E=6.5$ and $2\pi/L=\sqrt3$. A unit-mode spectator gives
\[
 s=(6.5-2)^2-3=17.25\in(225/16,18).
\]
Both real four-body denominators are regular here. This is consistent with a crossed cut in the continued **on-shell projection**. There is no physical four-particle threshold at $6.5$. In particular the prescription does not assert that every isolated subthreshold four-body loop by itself has a power-law error. It retains the full exchange dependence in the sums that can have such errors. To exhibit one such term, take the three-body Born string $U_{33}^{u} G_{0,3} U_{33}^{u}$, using (3) for $U^u$ and removing box factors in continuum normalization. For fixed spectator its explicit sum-minus-integral is
\[
 \left[\frac1{L^3}\sum_{\mathbf l}-\int\frac{d^3l}{(2\pi)^3}\right]
 \frac{\mathcal U^u(\mathbf p',\mathbf l)\mathcal U^u(\mathbf l,\mathbf p)}
 {z-\omega_k-\omega_l-e_{\mathbf P-\mathbf k-\mathbf l}} .
\]
Here $\mathcal U^u=L^3 U^u$ for this assignment. Terms with changed spectator also sum the changed momentum. Equations (1)–(2) retain all such sums before taking any boundary value. This avoids moving a contour around the subchannel cut while treating the crossed diagram as volume independent after an on-shell reduction.

## Map to scattering

Restore continuum momentum delta functions and integration measures in the very same cut equations. For canonical delta normalization $\langle\mathbf p'|\mathbf p\rangle=(2\pi)^3\delta^3(\mathbf p'-\mathbf p)$, use $d^3p/(2\pi)^3$ per independent momentum, with symmetrization or identical-particle factorials once. Use the common infinite-volume kernel $U(z)$ and solve
\[
 G_0=(z-D)^{-1},\qquad
 T=U+U G_0 T,\qquad
 G=G_0+G_0 T G_0 .
\]
Products here are integral equations in the full retained spaces. One may also eliminate $B$ using a continuum inverse. Use $\operatorname{Im}z>0$ first and take boundary values **after** the integrals. By (1), $G$ is the compression of the interacting resolvent. Connected amputated diagrams on shell with physical pole normalization give the amplitude, including $2\leftrightarrow3$ when present. Do not multiply a bare transition matrix containing spectator self-energies by a guessed external factor.

For precision the following wave-packet implementation specifies the reduction entirely in terms of $G$ and one-particle normalizations, including the case of energy-dependent $U$. It explains why projection on only the retained space suffices. Take the usual massive scattering assumptions of isolated stable particle shells, almost-local interpolators with nonzero pole overlap, and well-defined massive scattering limits. For $N,\pi$ take the lightest states of their respective quantum numbers, with gaps to higher states on the compact momentum sets used. In vacuum-adapted variables let $b_j^\dagger$ create a free basis particle of the retained space from the empty vacuum. Smooth spatial smearings of these operators are almost local, using the massive free frequency multipliers and the rapid-decay vacuum dressing. Normalize each by its one-particle matrix element, obtainable from the one-body pole residue in the corresponding sector. For a multiplet invert the overlap matrix on the stable subspace. Let
\[
 F(t)=\prod_j b_j^\dagger(f_j e^{-i\omega_j t})\,|0\rangle
\]
with this normalization understood. Use compact, sufficiently small momentum supports and disjoint velocity supports within each packet product. Importantly $F(t)$ itself lies in $C$. Work fiberwise in total momentum or smear it too.

Choose a smooth compact energy filter $\chi$ equal to one on the sums of these mass-shell energies and supported below any sum with even one mass replaced by the next spectral threshold at the indicated momenta. Narrowing the supports makes this possible. Use one filter per external packet product. Then
\[
 \lim_{t\to\pm\infty} e^{iHt}\chi(H) F(t)
\]
is the corresponding outgoing or incoming scattering vector. To see this, write the filter as a Fourier average of common time translations. On the separated packets one can filter each factor into its isolated pole part and a higher-energy part. More explicitly, apply smooth energy-transfer cutoffs to the individual operators, splitting each into a mass-shell neighbourhood, transfers above a gap, and a remainder annihilating the vacuum. The last kind can be commuted, with the graded sign, to the vacuum at vanishing error by almost locality and velocity separation. For the high-transfer part take a smooth step from zero to one in the gap above the chosen shell neighbourhood, using a smooth compact filter for the pole and the complementary remainder for everything else. The step has a time kernel rapidly decreasing away from zero, since its derivative is smooth and compactly supported. Its singularity at zero is a delta plus a principal value controlled by one time derivative, available with the regulator. Thus the separation argument also applies to this splitting. The gap and the choice of $\chi$ remove every all-positive combination with a high transfer by spectral support of the product. Only the isolated-shell factors survive. These are the ordinary Haag–Ruelle approximants with the prescribed normalized one-particle wavefunctions. The common time smearing has rapid tails, so it does not spoil separation. This argument uses the standard energy bounds on smeared fields for removing auxiliary transfer cutoffs.

Thus the physical packet matrix element is
\[
 \lim_{t\to+\infty,\,s'\to-\infty}
 \int e^{-iE(t-s')}\overline{\chi_f(E)}\chi_i(E)
 \langle F_f(t)|\,d\mathsf P_C(E)\,|F_i(s')\rangle ,
 \quad
 d\mathsf P_C(E)=\lim_{\epsilon\downarrow0}
 \frac{G(E-i\epsilon)-G(E+i\epsilon)}{2\pi i}\,dE.
\]
The spectral formula is weak and includes atoms. This is just the spectral theorem between two vectors in $C$, followed by the two scattering limits. It automatically includes all energy-derivative normalization terms in a reduced kernel. Extract the connected part by subtracting the identity and products of lower cluster scattering matrix elements, in particular two-body amplitudes times spectator deltas, calculated by the same prescription. Undo the packet smearing and the overall conservation delta with the chosen $S$-matrix convention. The separated packets span the ordinary scattering test space by subdivision, up to coincident velocities of measure zero. Alternatively in perturbation theory the unique factorization by successive retained cuts reconstructs each time ordering exactly, so ordinary LSZ with the external one-body pole factors and exclusion of external reducible insertions gives the same map. No subthreshold $N\pi$ pole is used as a surrogate for the open $N\pi$ channel.

## Independent checks and limitations

The verifier checks the endpoints and propagator decomposition algebraically. It also builds two cubic transition matrices directly in an occupation basis for a collinear finite section of the three-dimensional box in the example. It uses six three-body and 55 four-body states. For the specific transition $k=1,\ p=0,\ p'=-1$ in grid units, emission and pair creation give the single matrix element (3), including both denominators. The determinant identity, subthreshold roots, complex compressed resolvent and transition equation are checked against the larger matrix. The finite section tests the exchange mechanism. It is not a phenomenological model of the spectrum or a test of the scattering limit.

The price of avoiding the problematic pair projection is a larger real-momentum system and dependence of intermediate quantities on the off-shell scheme. This does not give a formula using only on-shell two-body partial waves and a conventional divergence-free three-body kernel. The question asks for a quantization condition and a physical-amplitude map including the crossed exchange, and these can both be obtained without that restriction.
