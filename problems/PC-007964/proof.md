# An interacting marked-loss instrument with an invariant vacuum in one spatial dimension

For n same-sign carriers the static source J lowers the minimum field energy by half the quadratic form of the inverse of −∂ₓ² + m² on J. Its kernel is exp(−m|x−y|)/(2m). Localize all carriers inside an interval of length ε and use a coherent displacement for their mean source. The energy is at most Mn − g²n² exp(−mε)/(4m), with no carrier gradient cost. Even fixed ε suffices to see the instability. No hard core is imposed here.

This is a restricted construction in $1+1$ Minkowski dimensions. It retains relativistic scalar propagation, a genuine operator-valued source, a common field vacuum and arbitrary finite particle number. The nonstandard sector is essential. It models a medium of immobile record excitations, not relativistic electrons. I do not infer a solution for realistic $3+1$ dimensional matter.

## Local model and interpretation

Specify a medium by a future unit timelike velocity $u$ which transforms with the preparation. In its rest coordinates $t,x$ use the ordinary real Klein–Gordon field $\phi$ of mass $m>0$, and two bosonic annihilation fields $b_s(x)$ on the Fock space over $L^2(\mathbb R)\otimes\mathbb C^2$, $s=\pm1$. Their free propagation is $iu^\mu\partial_\mu b_s=M b_s$. Thus the free commutator is supported along a material line, and the free energy is $MN$ in the medium frame. In particular this sector does **not** obey the standard forward-cone spectrum condition. It is not a second Klein–Gordon field. The medium velocity is physical data, not a choice of Cauchy slices.

The interaction density in the action frame is
$$
g\,\phi(x,t)\sum_s s\, b_s^\dagger(x)b_s(x).
$$
Postulate objective flashes with marks $s$ and local jump densities $\sqrt\lambda b_s(x)$, $\lambda>0$. The no-flash generator has the additional term $-i\lambda\sum_s b_s^\dagger b_s/2$. These are scalar prescriptions in comoving variables with invariant volume $dt\,dx$. Counts destroy carriers. The flash field itself supplies a persistent classical record. The model is aimed at transient, redundantly occupied records.

## Explicit definition without point-operator products

In every finite sector represent a component by a symmetric scalar-Fock-valued wavefunction of the line coordinates and signs. Between two spacelike surfaces each occupied line has a proper-time interval $I_j$ between the intersections. Multiply by $\exp[-(iM+\lambda/2)\sum_j|I_j|]$ and act on the scalar field by the interaction-picture time-ordered exponential of the classical source on these segments, of strengths $g s_j$. This is a Weyl displacement times a phase: expand with the central commutator of the scalar field. Equivalently use the displacement
$$
\alpha(k)={-ig\over\sqrt{4\pi\omega_k}}\sum_j s_j e^{-ikx_j}\int_{I_j}e^{i\omega_k t}dt,\quad
\omega_k=\sqrt{k^2+m^2},
$$
with the time-ordered phase $-\frac12\int_{t>t'}[H_I(t),H_I(t')]dt\,dt'$ in the exponential. The phase is finite since the $1+1$ massive causal commutator is a constant times the signed timelike indicator times $J_0(m\sqrt{t^2-x^2})$ inside the cone. The construction composes by the Weyl relation. Superposing different sources entangles scalar and record fields. The jump at $(x,s)$ evaluates one variable there with factor $\sqrt{\lambda n}$ in the $n$ sector. This is a density, defined almost everywhere through the $L^2$ disintegration, not a bounded point evaluation on arbitrary vectors.

Use the squared norm of the ordered map as history density and the normalized image as conditional state. For example on a flat slab of duration $T$, given a configuration the equivalent measure assigns each carrier survival probability $e^{-\lambda T}$ or removal density $\lambda e^{-\lambda t}dt$. Distinct records and remaining configurations identify the initial configuration up to permutations, and the fiber maps on the scalar are unitary apart from the survival factors. The $\sqrt n$ factors account for all assignments. This proves normalization also for entangled inputs. On general bounded slabs replace each duration by the corresponding proper time. There are at most $n$ flashes in the sector.

## Causal consistency and selection

The scalar commutator vanishes at spacelike separation. Number transport and removal on distinct lines commute, and the order on each line is invariant. The phase of two spacelike source elements is order independent. Hence the history instrument, including the conditional state on the final surface, is independent of the order in which spacelike elements are crossed. Under a joint boost of preparation, medium and surfaces the scalar commutator, proper intervals, line measure and volume are preserved. No invariant probability over medium velocities is invoked. For local operations in the model, exchanging a spacelike unobserved operation past a recorded event and summing its Kraus squares to identity proves operational no-signaling. The same argument applies to bounded functions of the scalar field in spacelike separated regions. The statement concerns local interventions, not a change of the medium everywhere.

Consider alternatives each with $n$ excitations and disjoint spacetime/mark supports in rest coordinates, e.g. two locations of a heavy written record. The first flash selects one with exactly the initial squared weights. The unresolved probability is $e^{-n\lambda T}$. More generally $j$ perfectly distinguishing redundant excitations alone give this guarantee with $n$ replaced by $j$. The argument includes a microscopic scalar system correlated with the records. An unwritten scalar cat with no carriers is not reduced.

## Energy control

The common vacuum is invariant under evolution and has no flashes. It fails to be a ground state on the full space. No energy cost arises from sharpening a destroyed carrier's position since its generator has no spatial derivatives. For a line segment the free scalar contribution from vacuum satisfies
$$
\int \omega_k|\alpha_j|^2dk\le{g^2\over\pi}\int {dk\over k^2+m^2}={g^2\over m}.
$$
For $n$ segments ending at their respective flashes or the final surface the bound is $g^2 n^2/m$. For an arbitrary initial scalar energy $E$ the resulting mean free scalar energy is at most $(\sqrt E+|g|n/\sqrt m)^2$ by the Weyl shift and Cauchy–Schwarz, averaging histories. The estimate uses full segments, avoiding multiplication by the number of slices.

For a rate statement put $V=g\sum_j s_j\phi(x_j)$. As a quadratic form on each finite sector,
$$
|\langle V\rangle|\le |g| n\sqrt{E/m}
$$
by applying the annihilator energy bound $\int dk/(4\pi\omega_k^2)=1/(4m)$ and adding the creation expectation. This gives a lower bound $MN-g^2n^2/(4m)$ on each fixed sector. The loss generator acting on the interacting energy $H=H_\phi+MN+V$ gives exactly $-\lambda(MN+V)$, since a normally ordered number bilinear decays at rate $\lambda$ and the scalar part is unchanged by loss. One can first regularize the point source and pass to the limit by the displayed uniform integrable bounds. Thus for initial number bounded by $n$,
$$
|d\mathbb E H/dt|\le
\lambda n[M+|g|(\sqrt E+|g|n/\sqrt m)/\sqrt m].
$$
Here $E$ is the initial mean free scalar energy. The interaction is stationary in the medium rest frame. The estimate is for ensemble energy, not a uniform upper bound on a rare conditional posterior.

There is no sector-independent lower bound from this estimate as $n$ increases. One can restrict to initially separated line configurations with minimum spacing $a>0$ for a uniform stability variant, since neither transport nor loss reduces that spacing in the rest frame. Completing the field square gives the sharper lower shift $-g^2\sum_{ij}s_i s_j e^{-m|x_i-x_j|}/(4m)$, whose magnitude is bounded by $ng^2\coth(ma/2)/(4m)$. Taking $M$ above that per-particle cost suffices on these prepared sectors. The local instrument was defined on the original Fock space, not by projecting arbitrary local operations onto a hard-core subspace.

The nonstandard spectrum and presence of prepared material are substantive restrictions relative to [Myrvold's theorem](https://arxiv.org/abs/1709.03219). In three spatial dimensions the point-line energy integral diverges, and naive equal-time smearing would need a new locality argument. This dimensional obstruction is why I report partial progress.
