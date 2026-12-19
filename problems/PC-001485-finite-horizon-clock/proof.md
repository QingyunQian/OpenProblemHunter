# A prepared history register calibrated by a prescribed dilation

**Partial result.** For an imposed cyclic dynamics and a specially prepared state, conditioning recovers the input dilation and spectator phases. I bound the entropy cost of resolving distinguishable ticks and the duration of a central outgoing packet inside the static patch. The long interval belongs to the logical register alone.

This is an encoding allowed by the finite-patch postulate, not a claim that the postulate selects a unique horizon Hamiltonian. No complexity variable is needed.

## Calibration and finite system

In flat de Sitter coordinates $ds^2=-dt^2+e^{2Ht}d\mathbf x^2$, set $a(0)=1$. The static Killing field normalized to central proper time is $K=\partial_t-H\mathbf x\cdot\nabla_x$ (it fixes $e^{Ht}\mathbf x$). Hence translating the center by $\Delta t$ advances flat-slice $\alpha$ by $h=H\Delta t$. This fixes the calibration by a bulk isometry. It leaves a conventional choice of initial slice.

Inside the $D=\lfloor e^{S_{\rm dS}}\rfloor$ horizon states use a subspace of dimension $M^2d\le D$. Its factors are an $M$-state candidate hand, a logical bulk register of $M$ log-wavelength bins and a $d$-level spectator probe. All are encoded in the patch, with no external clock. For instance use the first $M^2d$ basis states in mixed radix. Unused states can be invariant. Choose bins $r_j=r_0+jh$ for the log physical wavelength of a massless packet relative to a reference length. Let $B$ shift the bin by one cyclically and multiply spectator energy eigenstate $l$ by $e^{-iE_l\Delta t}$. Round $E_l$ to multiples of $2\pi/(M\Delta t)$, so $B^M=1$. This discretizes the dilation of the physical wavelength of a freely redshifting mode, $\dot r=H$.

Let $S$ be the forward hand shift. For initial packet and probe $\chi$ prepare the correlated state
$$|\Psi\rangle=M^{-1/2}\sum_{j=0}^{M-1}|j\rangle B^j|\chi\rangle.$$
It obeys $(S\otimes B)\Psi=\Psi$. There is also an ordinary additive constraint: for $B$ eigenvalue $e^{-2\pi i k/M}$ give the bulk generator eigenvalue $2\pi k/(M\Delta t)$ and assign the opposite to the paired hand Fourier mode with $S$ eigenvalue $e^{2\pi i k/M}$. Use the same representatives for both, so their sum annihilates $\Psi$. This defines finite Hermitian generators, not just a modulo-energy constraint. On a low-frequency band without aliasing the bulk generator is the spectral derivative of translation in log wavelength plus spectator energy. Additive energy origins are immaterial.

## Conditional observables

Hand projectors act on the chosen factor by assumption. There is no derivation of this choice from a horizon operator algebra. The conditional expectation of $O$ given $j$ is exactly $\langle\chi|B^{-j}OB^j|\chi\rangle$. Equivalently average both the joint projector-observable and the hand projector over the cyclic constraint group. Both become invariant and the ratio is unchanged. Every hand probability is $1/M$. The induced inner product on histories is the initial bulk inner product.

Let the initial bin amplitudes be concentrated in a band of logarithmic half-width $w$, far enough from both seams that no translated support wraps during the chosen interval. Then the full spectral law of wavelength scales by $e^{jh}$ and that of local photon frequency by $e^{-jh}$. Equivalently the distribution of $a_j\omega_{\rm phys}$ is constant. The spectator off-diagonal phases reproduce $e^{-i(E_l-E_k)t_j}$ to error at most $2\pi j/M$ for the unrounded energies. Thus both redshift and an independently specified proper-time probe agree on the same scale-factor reading. A packet with squared tail norm $\delta$ outside the initial band changes bounded measurement probabilities by at most $\sqrt\delta$ by truncation. At intermediate times nearest-tick log error is at most $h/2$. A localized subhorizon interpretation requires that the packet remain short relative to the horizon throughout; otherwise the redshift statement concerns a logical mode on the slicing, not tracking a particular photon inside the patch for arbitrarily long times.

For example take $M$ large, $h=M^{-1/3}$, $w=M^{-1/6}$ and use $\lfloor M^{2/3}\rfloor$ ticks beginning with the packet near the middle bin. The logical interval grows as $M^{1/3}$ e-folds while spread, tick size and rounding phase error vanish. If a physical wavelength window is imposed instead, restrict the e-fold duration to its logarithmic dynamic range. The construction is periodic outside its working interval and needs a correlated state. A maximally mixed patch alone would not supply these conditional correlations.

## Check

The script verifies the finite shift constraint and spectral scaling for a nontrivial packet, including a spectator phase.

## Two obstructions to a physical reading

1. The shift law is **input**. There is no derivation of the chosen generator or constraint from a microscopic patch Hamiltonian. For a comoving test mode of largest initial physical wavelength $\lambda_{\max}$ a subhorizon requirement $H\lambda\le\eta\ll1$ imposes
$$jh\le\log(\eta/(H\lambda_{\max})).$$
There is a distinct causal restriction even for very short waves. A radial null ray emitted at the center at $t=0$ has comoving radius $(1-e^{-Ht})/H$ and areal radius $(e^{Ht}-1)/H$. It leaves the central static patch on the flat slicing at $Ht=\log 2$. To keep an outgoing packet with initial outer radius $R_0$ within areal radius $\rho/H$ ($HR_0<\rho<1$), the outgoing edge in geometric optics requires
$$ jh\le \log[(1+\rho)/(1+HR_0)]. $$
Use the smaller bound together with the no-wrap limit. The frequency in the construction is the one measured by flat-slicing comoving observers at events, not the frequency of a Killing mode as measured at the central detector. No long-lived sequence of in-patch detectors or modes is derived.

2. A clock needs special correlations. Work on the active tensor product with its normalized identity $\tau$. Select $K\ge2$ equally likely tick classes for which a bin measurement predicts the class with error $p$. For example an initial single bin gives $K=M$ and $p=0$. For a broader packet one can coarse-grain and define $p$ by the actual decoding rule. Write $T$ for the class and $Y$ for the bin result. In nats,
$$\log(M^2 d)-S(\sigma)\ \ge\ I(T:Y)\ \ge\ \log K-H_2(p)-p\log(K-1).$$
For the first inequality measure in a product basis refining the two readouts. Dephasing cannot lower entropy, and the joint classical entropy deficit from uniform equals mutual information plus two nonnegative marginal deficits. Coarsening cannot increase mutual information. For the second, condition on the error flag. On an error there are at most $K-1$ possible classes. For the identity state on the whole patch, projection onto the active code yields $\tau$, which factorizes. No independent uniform hand can then beat error $1-1/K$. This quantifies a preparation requirement, without proposing a state of the vacuum.
