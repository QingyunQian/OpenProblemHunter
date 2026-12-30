# A kinetic closure for intermittent cross-slip

**Partial result.** A dimensionless switching model with controlled comparisons to an instantly equilibrated cloud.

The two useful clocks are diffusion around the core and translation by one cloud correlation length. There is a third time, the waiting time to leave the glide plane. Averaging a relaxed-cloud barrier at every switch suppresses its history. Here is a segment model for a lath of martensite with a carbon-decorated screw core. It gives both the event law for a dislocation code and a test over a fixed amount of slip.

## State and detailed balance

Use two accessible planes containing the Burgers vector, indexed $b=0,1$. Each of $n$ hydrogen atoms in the capture zone can occupy one of two sectors favored by the corresponding core configurations. A sector can accommodate all $n$ atoms (dilute independent sites). Let $k$ count atoms in sector zero in the **material** frame and $h=k$ on plane zero, $h=n-k$ on plane one. Conditional on $n$, this is a closed two-sector diffusion model. For a lath ensemble one can draw $n$ from a separately calibrated trap distribution.

Let $c$ be the frozen carbon decoration fraction, $T$ the absolute temperature. In units $k_BT$ the landscape and shared saddle have energies
$$
 E_{bk}=-q(c)h,\qquad E^\ddagger=B+C(c).
$$
The saddle loses the preferential binding, giving a barrier $B+C(c)+q(c)h$. Here $B$ includes the common resolved-stress reduction at the applied load. Use equivalent planes at equal work bias for this test. For unequal sites add the plane-specific energy to $E$ and any symmetric saddle change to $E^\ddagger$. The [carbon and hydrogen results](https://pmc.ncbi.nlm.nih.gov/articles/PMC12184367/) motivate both direct carbon strengthening and enhanced hydrogen redistribution around a decorated core. We do not convert a reported stress ratio into an activation free energy. For calibration fit the common saddle from H-free transition rates, then the sector energy difference from occupied-site free energies or conditional occupancy, checking the resulting barrier increment separately.

Use time unit $\tau_D$ from a fixed-core orientation relaxation (of order sector separation squared over local diffusivity). Set $a=1/(1+e^{-q})$ and $f_0=a,f_1=1-a$. The row generator has these transitions per diffusion time:

1. $k\to k+1$ at $(n-k)f_b$ and $k\to k-1$ at $k(1-f_b)$.
2. $b\to1-b$ at $r_{bk}=\nu\tau_D\exp[-B-C-qh]$, keeping $k$ fixed. The old atmosphere therefore initially resists or assists the return switch.
3. At rate $P=|v|\tau_D/\ell$ replace $k$ by a fresh binomial $(n,1/2)$, with plane unchanged. This models passage to an independently populated zone after an exponential glide distance of mean $\ell$. Export and import exactly $n$ atoms. A stationary segment has no refresh.

Set the diagonals for zero row sums. With $P=0$ the reversible weights are $\binom nk e^{qh}$. This follows by taking the ratios on both types of edge. The driven refresh need not be reversible and represents mechanical translation, not diffusion at equilibrium. With a fixed plane the first moment obeys
$$
 d\langle h\rangle/ds=n a-\langle h\rangle+P(n/2-\langle h\rangle)
$$
in scaled time $s$. A switch changes $h$ to $n-h$ with no instantaneous transport. For the stationary switching process the right side therefore has the additional term $\langle r(n-2h)\rangle$. Neither this term nor the mean exponential rate can be inferred by substituting the fixed-plane mean. In the two limits the stationary activity $R=\pi r$ for invariant row $\pi$ tends respectively to
$$
 \nu\tau_D e^{-B-C}
 \left(\frac{2}{1+e^q}\right)^n,
 \qquad
 \nu\tau_D e^{-B-C}\left(\frac{1+e^{-q}}2\right)^n .
$$
The first follows from detailed balance and the second from the binomial reset dominating all other rates on each plane. The high-drive rate is larger if $nq>0$.

## Coupling to plasticity and a localization test

For a mobile screw density $\rho_m$ carrying shear rate $|\dot\gamma|$, set $|v|=|\dot\gamma|/(\rho_m b_0)$ by Orowan, with $b_0$ the Burgers magnitude. Alternatively take velocity and resolved stress from a mobility solver. Evolve the full conditional distribution by $p'=pQ$ or sample the listed events. For a time increment up to the next switch, the survival on plane $b$ from conditional row $p_b$ is $p_b e^{sQ_{bb}}\mathbf1$, with negative loss on the diagonal. The joint density of switching at $s$ with retained occupancy is the row $p_b e^{sQ_{bb}}\operatorname{diag}(r_b)$. This supplies a history-dependent law even for varying load via time-ordered propagation. Transfer the post-event state to the other plane. No constant effective waiting time is required.

In steady glide write $x=(-1)^b$. The normalized imbalance of slip partition between planes over scaled duration $S$ is $S^{-1}\int_0^S x(s)ds$. Its mean square
$$
 L(S)=\frac{2}{S^2}\int_0^S(S-t)\pi\operatorname{diag}(x)e^{tQ}x\,dt
$$
follows from ordering the two observation times. $L=1$ means confinement to a single plane on each run and $L\to0$ means equal partition in mean square. With constant speed the fraction of slip on plane zero has variance $L/4$ by symmetry. Equivalently the expected sum of squared slip fractions is $(1+L)/2$. This is a segment-scale localization measure that can be averaged by lath or compared to plane-resolved slip traces. It omits interactions among different segments and spatial wall formation.

## Controlled example

All parameters below are illustrative. The material-specific glide velocity and strain rate remain uncalibrated. For P of order one the model requires a velocity of order the cloud length divided by its relaxation time, hence by Orowan a shear rate of order the mobile density times Burgers magnitude times that velocity.

Take $\nu\tau_D=2$, $B=0.3$, $C=0.7c$, $q=0.35+0.85c$. Use $c=0,1$, $n=0,4$. The dimensionless choices contrast weak and strong binding. Vary the glide refresh rate at fixed cross-slip stress. For $P>0$ observe ten correlation lengths, so $S=10/P$. Varying external strain rate in a specimen can also change $B$, which should then be updated by the stress solver.

|$P$|both, mean $h$|both, $R$|both, forward wait|$L$ both|$L$ carbon only|$L$ H only|$L$ clean|
|---:|---:|---:|---:|---:|---:|---:|---:|
|0.1|2.989|0.03951|26.47|0.239|0.0135|0.0163|0.0067|
|1|2.582|0.06979|14.30|0.659|0.127|0.134|0.065|
|10|2.119|0.11603|8.56|0.926|0.648|0.636|0.459|
|100|2.013|0.12991|7.69|0.991|0.953|0.950|0.908|

Wait is the residual time from a random stationary instant on plane zero, in units $\tau_D$. The rate is per $\tau_D$. At $P=1$ the fixed-plane mean barrier gives 0.0350 versus the switching activity 0.0698. Faster translation partly strips the anisotropy and raises activity per time, but leaves fewer switches per glide length. The clean model alone rises from 0.0067 to 0.459, and the decorated comparison changes the static barrier. Neither isolates the lag. A velocity-step test at fixed stress should show the cloud relaxation and the corresponding transient switch probability. Varying $\ell$ or $\tau_D$ moves the crossover in shear rate. Absence of any occupancy asymmetry or switch-history effect under those controls would challenge this mechanism.

**Same-time relaxed control.** Following the review, use a symmetric two-state process with rate $R_0=\nu\tau_D e^{-B-C}[2/(1+e^q)]^n$ and the same $S$ as the lagged process. Its covariance is $e^{-2R_0t}$, hence $L_0=2(y-1+e^{-y})/y^2$ for $y=2R_0 S$. The verifier also checks this using the block exponential.

|P|$S$|$L_0(S)$|$L(S)-L_0(S)$|$L(10)$|$L_0(10)$|
|---:|---:|---:|---:|---:|---:|
|0.1|100|0.25216|−0.01305|0.79498|0.80814|
|1|10|0.80814|−0.14867|0.65948|0.80814|
|10|1|0.97784|−0.05163|0.52333|0.80814|
|100|0.1|0.99775|−0.00637|0.49501|0.80814|

At all four drives lag lowers localization relative to instant equilibration. At fixed duration it also falls as drive grows over these samples. The rise at fixed slip is therefore consistent with the shorter exposure despite an opposing lag effect.

The [calculation](verify.py) evaluates the integral by a block exponential, checks it against direct quadrature and verifies the exact symmetric two-state formula at $n=0$. The $P=0$ check uses a fixed duration of 100 diffusion times.
