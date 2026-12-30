# PC-11900 · Timing exclusions and conditional impulse bounds for solar precursors

**Partial result.** Kinematics and a toy drag model only. The event momentum balance is unevaluated.

Cheng et al. use topology and 3D MHD to infer a causal history. The timing exclusions here are weaker. I restrict the ambiguity argument to the unrestricted baseline model and show how independent bounds would change the inference.

## Which onset can the magnetic release affect?

A brightening preceding the impulsive flare is compatible with **both** a driving release and a response to upward motion. There are three decisions, even within one event. Did this release start the rise? Did it help the subsequent rise? Did it advance the transition to fast eruption? The second and third can be true when the first is false. One can exclude a trigger using the specified diagnostics, and quantify the forcing required for positive attribution. Within the toy drag model of §4, location and the three clocks alone cannot identify the source fraction. Below I derive the tests, apply them to published measurements and construct an explicit ambiguity at the measured scales.

### 1. Spatial and temporal exclusion

Track the same core, using an independently visible filament, persistent threads, overlying loops or a cavity as a check on a growing hot emission contour. A changing temperature can move that contour at fixed plasma location. Measure onset of persistent rise \(R\), change to fast acceleration \(A\), and impulsive energy release \(P\) separately, with intervals for background trends, cadence and feature identity. Fit the height curve jointly with its change points. Differencing isolated pixels at every frame understates the timing uncertainty. Localize the precursor with differential emission measure or spectroscopy and, if available, a thermal X-ray source. The time \(H\) is local first detection above background, distinct from a whole-Sun peak or the onset of nonthermal electrons. Da et al. give an example of how magnetic guide field can change the partition between bulk heating and energetic electrons.

Look for flux exchange capable of changing the forces on this particular structure. Examples are paired low post-reconnection loops and a longer upper strand joining the core, or removal of restraining flux above the core through a connected external reconnection site. Test endpoint pairing and flux balance using conjugate ribbons, magnetograms, field mapping and bidirectional outflows. A cusp *below* a rising rope can be created by the rise. A remote site can couple to the core. Heating at a footpoint can follow conduction or particles from a different location. Mere proximity in the image plane cannot identify the force or the magnetic release.

For each plausible release site, let \(d\) include the delay to heat, populate the ion stages and detect the emitting site, including transport to that site. Let \(s\) be the separate propagation time from the release to the structure by the proposed stress or pressure signal. For a local change of stress \(s\) can start at zero. Given bounds on both, the earliest response belongs to the conservative interval

\[
W=[H_- -d_+ +s_-,\ H_+-d_-+s_+].
\]

Take the union over credible sites and paths. Compare with \(R,A,P\) separately. If \(W_->R_+\), that release cannot have launched the rise. If \(W_->A_+\), it also cannot have initiated fast acceleration, but it can still influence subsequent acceleration. If \(W_+<R_-\), the release can precede launch. Overlap leaves the order unresolved. This test concerns the first possible forcing, allowing a subsequent slow dynamical response. If no upper bound on the visibility delay is justified, a late brightening alone cannot exclude a much earlier release.

For a transparent sensitivity calculation set detection and onset errors to 12 s each, \(d=0\)–60 s, path 5–30 Mm and signal speed 300–1500 km/s. These are trial bounds, not measured error bars. Relative to detected rise at 0 and fast acceleration at 450 s, brightenings at 0, 200 and 500 s give response intervals in seconds of [−68.7,112], [131.3,312] and [431.3,612]. The first overlaps launch, the second can contribute only after launch and before or during the later evolution, and the third has uncertain order with fast acceleration. The calculation changes if a different delay or faster coupling is established.

### 2. Positive forcing and the counterfactual

A useful sign test follows from the upward component of the momentum equation for a moving control volume enclosing the core. For boundary velocity \(w\), plasma velocity \(v\), outward normal \(n\) and negligible viscosity,

\[
\dot P_z=\oint \left[\frac{B_z B\cdot n}{\mu_0}
-\left(p+\frac{B^2}{2\mu_0}\right)n_z
-\rho v_z(v-w)\cdot n\right]dS+\int\rho g_z\,dV .
\]

Include mass changes before converting momentum into velocity. Compare against a matched evolution with the early flux transfer suppressed or varied, with the same preceding trajectory and imposed boundary motions. For example, reconstruct the magnetic field and transferred flux with uncertainties, evolve an ensemble with and without that transfer, and check against independent height, ribbon and loop clocks. Require that the modification actually removes the candidate transfer without introducing spurious boundary work. An enhancing release gives positive excess upward speed (or work on an already rising core) beyond errors over the relevant interval. Initiation additionally requires that the reference system would not launch by the assigned time. Advancement of instability requires an earlier first passage into a validated unstable state, allowing for changes in both the core and confining field. A response with negligible excess is a tracer. A negative excess is braking. Rise can cause a sheet to form, whose reconnection then feeds back positively.

Even within a thin circuit description the sign is testable. Write self-inductance \(L(h)>0\), imposed linked flux \(\Phi_e(h)\), total linked flux \(\Psi\), and \(I=(\Psi-\Phi_e)/L\). Differentiating \((\Psi-\Phi_e)^2/(2L)\) with a minus sign at frozen \(\Psi\) gives
\[
F_m=I^2L'/2+I\Phi'_e,\qquad
\partial_\Psi F_m=(I L'+\Phi_e')/L .
\]
Thus even addition of same-sense flux has a force response depending on confinement. Loss of strapping field changes \(\Phi_e\) as well. Heating measures neither derivative. Thermal pressure and mass loading are additional channels. This circuit illustrates the required information, without imposing a single decay-index threshold on all geometries.

### 3. Test against published events

[Cheng et al.](https://arxiv.org/pdf/2308.13136) interpret the 2012 slow rise using magnetic topology, reconnection and a 3D MHD sequence, including slow precursor reconnection during buildup. Their causal interpretation uses information beyond the kinematics employed here. The exclusion below concerns the late second bundle as first trigger. It neither establishes nor contradicts an early role of reconnection. The force inventory of §2 is not measured in any of the three events.


All times below are UT. The linked sources in the README supply the observed inputs. The derived increments use the quoted endpoint speeds, with linear interpolation for displacement only.

* **2012 March 13.** Cheng et al. locate early thermal X-rays near the top of hot cusp loops. Hot threads at first joined to this cusp rose and flattened above it. Soft X-rays and the first threads appeared around 16:00. The second bundle appeared around 16:30. The first structure already had speed about 5 km/s at 16:15. For a delay shorter than the roughly 15-minute gap after allowing for timing errors, the release identified with the **appearance of the second bundle** cannot have initiated that earlier rise. It can build up the subsequent eruption. The first cusp has the appropriate spatial pairing and timing for an early contribution, but the start of visibility does not resolve the first motion of a previously invisible rope.
* The measured speed change from 5 to 25 km/s during 16:15–16:40 gives \(+13.3\) m/s² and \(+300\) MJ/kg in kinetic energy. During 16:40–16:55, while soft X-rays remain strong, the change from 25 to 20 km/s gives \(−5.56\) m/s² and \(−112.5\) MJ/kg. The structure still gains about 20 Mm in the latter interval. The later 50 to 450 km/s in 17:12–17:20 gives \(833\) m/s². These are distinct contributions to the kinematics. The middle interval rules out uninterrupted positive **net** acceleration through the bright phase. A positive magnetic contribution opposed by other forces remains possible.
* **2022 March 30.** The reported hot channel above the inversion line and proposed pair of longer and shorter loops fit a buildup geometry. The soft X-ray precursor begins around 17:21. Until about 17:28:30 the projected speed is nearly steady at 10 km/s. That gives approximately 4.5 Mm of lift with no resolved net speed gain. Over the following two minutes 10 to 150 km/s gives about \(1.17\times10^3\) m/s² projected. This case admits gradual lifting or maintenance against a restoring force. Its precursor timing cannot establish a positive acceleration of the core during those 450 s. Projection limits the conversion to true motion.
* **The hot-channel discovery event** supplies a check against treating the interval before a flare as a lead over the eruption. Around 03:31 a hot channel appeared and the observed slow rise began, averaging roughly 60 km/s for six minutes before fast acceleration near flare onset. A six-minute lead over the flare thus provides no resolved lead over the observed slow rise.

### 4. How large an effect could be hidden?

This is a toy drag model with unrestricted baseline. For any proposed source, taking baseline acceleration equal to the measured derivative plus drag minus that source forces the same trajectory by construction. Non-identifiability below is limited to this freedom. For example if independent magnetic modeling constrained baseline acceleration to $[B_-,B_+]$ at each time and the proposed source had shape $f s(t)$ with $s(t)>0$, each observation would require
$$
 (\dot v+v/\tau-B_+)/s(t)\le f\le(\dot v+v/\tau-B_-)/s(t).
$$
Intersect these intervals with $[0,1]$. In the scalar model with no cross-time restriction on the baseline this is also sufficient by substitution. I have no independent intervals for the three observations.


For the first event take the reported axis-height estimate of 100 Mm at 17:13 from the 90–110 Mm edges. Consider the observed 1500 s pulse of net acceleration \(a=13.33\) m/s² starting at 16:15. If an extra source contributes \(fa\) throughout that interval, and the difference in velocities relaxes on time \(\tau_d\), the height excess \(y\) satisfies

\[
\ddot y+\dot y/\tau_d=fa\,{\bf1}_{[0,D]},\qquad y(0)=\dot y(0)=0.
\]
With \(T=3480\) s and \(D=1500\) s, integration gives
\[
y(T)=fa\tau_d[D-\tau_d(e^{-(T-D)/\tau_d}-e^{-T/\tau_d})].
\]

For \(\tau_d=300,600,1200,2400,\infty\) s the lifts per unit \(f\) are respectively 6.00, 11.84, 21.37, 32.36 and 54.60 Mm. A test margin of 10 Mm, chosen on the scale of half the observed width, would require \(f>0.468\) at 1200 s, and is unreachable with \(0\le f\le1\) below about 503 s. The margin is illustrative. It is neither a measured instability threshold nor an error estimate. Evaluate the whole trajectory, including changes to the critical height, before claiming first passage. Strong nonlinear growth near loss of stability invalidates the relaxation approximation.

This is also a constructive ambiguity. Hold the observed trajectory \(h_o(t)\), hot emission and clocks fixed. In an equation with drag \(1/\tau_d\) choose the unresolved baseline driving acceleration as \(\ddot h_o+\dot h_o/\tau_d-fa\,{\bf1}_{[0,D]}\). Adding the source recovers every observed position and velocity for every \(f\). With the source removed and the respective baseline held fixed, the 1200 s example gives heights 100, 94.66 and 78.63 Mm for \(f=0,0.25,1\). Energy release producing the same local heat can have different stress transmission to the core, as the force expressions show. This ambiguity already exists with exact timing and a fixed geometry of emitting sites. It is removed only by constraining the forces or their reference evolution independently.

Consequently the observations discriminate several candidate triggers and bound the required dynamical effect. Assigning all spatially associated early hot sites a driving role, or all sites appearing after first lift a passive role, would each misclassify allowed histories.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011900/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14227#issuecomment-8210515866) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/38a3d796bf7737e18cb5ddf9c599553bb747efd8/problems/plasma/PC-011900-precursor-impulse) · [Sources and checks](README.md)
