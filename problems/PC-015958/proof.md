# A conditional energy–time source, reversible temporal sorter and six-qudit path

The source section gives the pair-creation integral, pulse and linewidth hierarchy, a tunable release law and its finite-cutoff error. The port generator is an equivalent description of the target. The graph test applies the existing witness with a failure-probability budget.

[Sciara et al., Phys. Rev. Lett. 122, 120501 (2019), Eq. (10)](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.122.120501) give the two-setting qudit cluster witness used below. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9454#issuecomment-8109349607).

I give an ideal envelope-mode construction and a falsifiable verification test. It requires coherent conversion and switching and a pair source with high Schmidt rank. No experimental preparation or measured witness is reported.

## Three independent labels

Use $d\ge2$, $\omega=e^{2\pi i/d}$ and $F_{sj}=\omega^{sj}/\sqrt d$. A frame has $d$ coarse time bins $a$, each containing $d$ nonoverlapping subslots $s$ of duration $\tau$, with guard intervals as needed. Write $x\in[0,\tau)$ for internal time reset at each subslot. Let $J=1+dL$ for a positive integer $L$. Suppress the common optical carrier. The normalized envelope $u_{abc}$ vanishes outside coarse bin $a$ and on subslot $s$ is
\[
 u_{abc}(s,x)=\frac{\omega^{cs}}{\sqrt{d\tau}}\exp(2\pi i J b x/\tau),
 \qquad a,b,c\in\mathbb Z_d
\]
using representatives from zero to $d-1$. Thus $b$ is frequency, $c$ a coherent pulse shape encoded in the relative phases across a subtrain. All three labels reside in **one** temporal mode space. A time integral over a subslot gives $\delta_{bb'}$ after normalization, and the phase sum gives $\delta_{cc'}$. Coarse supports distinguish $a$. The isometry from three $d$-level factors follows without simultaneous exact time and band limitation.

The ideal pulses are square. For a normalized single subslot the power beyond half the spacing on either side of its carrier totals at most $4/(\pi^2 J)$, by integrating the squared sinc envelope bounded by $1/(\pi\tau f)^2$ times $\tau$. For a normalized train the corresponding bound is at most $d$ times this by Cauchy–Schwarz. Large $L$ permits separation of the dominant spectral bands. The exact sorter below does **not** cut away the sidelobes. This is a baseband model. A sufficiently large positive optical carrier, pulse smoothing and finite bandwidth implement approximants. At fixed $d$ the finite list of modes can be approximated in norm by projection to increasing bandwidth and orthonormalization, since its projected Gram matrix tends to identity. This statement alone gives no bandwidth guarantee for a particular device.

## Invertible optical mode transform

* Switch by $(a,s)$ and align the subslots by delays. Match internal time and calibrate all optical phases. This step keeps $s$ coherent.
* Within each path split equally into $d$ arms. In arm $k$ perform the cyclic advance $R_k f(x)=f((x+k\tau/d)\bmod\tau)$. Route the early and late input segments separately with delays $T+\tau-k\tau/d$ and $T-k\tau/d$ respectively, with $T\ge\tau$ common, and join the two disjoint output intervals. Add carrier phase compensation. This realizes the wrap coherently and requires no negative physical delay. On the frequency modes the eigenvalue is $\omega^{kb}$ because $J\equiv1\bmod d$. An inverse Fourier multiport on the arms therefore routes $b$ without measuring it.
* Translate each frequency path to the common carrier, erasing the waveform label $b$ while retaining its path. Apply $F^\dagger$ across subslot paths for each $(a,b)$. The only remaining label is the port $(a,b,c)$ with identical envelopes and arrival times.

All steps have inverses up to common delay. Empty paths can be retained to complete the optical network to a unitary. For example to implement a single-qudit matrix on $c$, sort, apply that matrix on each group of paths with the same $a,b$, then invert. This works for any factor, including on states entangled with the other photon. A mask $\omega^{bc}$ realizes a controlled phase in one pass. Auxiliary paths are processing resources, never counted as final graph parties. The construction spends $d^3$ occupied orthogonal modes per photon and does not create capacity by renaming the old $d^2$ modes.

## Preparation from a phase-locked energy–time train

Here is one **ideal resonator model** specifying the source assumptions. It uses one nonlinear resonator with two mode families and a gated outcoupler, not a claim that a passive resonator produces box pulses. Take d signal frequencies $\Omega_S+b\Delta$ and d idler frequencies $\Omega_I-b\Delta$, with matched sums $\Omega_p=\Omega_S+\Omega_I$ and angular spacing $\Delta=2\pi J/\tau$. Assume equal complex coupling after phase compensation, no other phase-matched resonances in the collection band, negligible dispersion of those sums, a prescribed undepleted pump inside the resonator and a lossless storage and release cycle in the ideal limit. Pump at $\Omega_p$ in a coherent train of $d^2$ equal pulses indexed by $(a,s)$. Leave enough guard time for closing, pumping and complete release before the next cycle. The pump coherence time must exceed the frame, and all row, column and pulse phases must be calibrated.

During storage take a flat pump envelope of duration $T_p=2\pi H/\Delta$ for an integer $1\ll H\ll J$. In the rotating-wave model the first-order pair amplitude in one pulse at start time $t_{as}$ is proportional to
$$
 \int_{t_{as}}^{t_{as}+T_p}e^{i(b-b')\Delta t}\,dt
 =T_p\,{\bf1}_{b=b'} .
$$
This is frequency selection by the energy sum. In a finite-linewidth implementation require storage linewidth $\kappa_s$ and sum mismatch $\delta$ satisfying $\kappa_s T_p,|\delta|T_p\ll1$ and $1/T_p\ll\Delta$. Small detunings change a normalized integral by at most $|\delta|T_p/2$ after removal of the initial phase. Loss during a pulse is negligible only in this storage limit. Finite frame phase drifts require additional stabilization. The first-order calculation is conditional on one pair, with the pump made weak for the **whole train**.

For release use the ideal single-mode input-output equation for each resonant mode in its rotating frame. With energy decay rate $\kappa(x)$ the outgoing amplitude of one stored excitation is
$$
 f(x)=\sqrt{\kappa(x)}\exp\!\left[-\tfrac12\int_0^x\kappa(y)\,dy\right].
$$
This follows by integrating $\dot c=-\kappa c/2$ and coupling $\sqrt{\kappa}c$ into the output. Taking $\kappa(x)=1/(\tau-x)$ on $0\le x<\tau$ gives exactly $1/\sqrt{\tau}$. The endpoint is an ideal limit. Stop this profile at $\tau(1-\eta)$ and route residual amplitude to an orthogonal loss port. The residual probability per photon is $\eta$, and the one-mode vector error including the loss port is $\sqrt{2\eta}$. To keep linewidth well below the mode spacing take $1/(\eta\tau)\ll\Delta$, possible as $J$ increases. Assume independent frequency channels during outcoupling, followed by coherent multiplexing to the orthogonal full-slot carrier modes. For a finite cutoff the truncated carrier envelopes are only approximately orthogonal. One may instead retain the orthogonal channels and map their normalized collected pulses by a local isometry to the full-slot modes, completing the isometry on unused inputs. That implementation counts uncollected residual light as flagged loss. No exact finite-bandwidth synthesis is implied.

With equal phases, the release creates a superposition
$$
 d^{-3/2}\sum_{a,s,b}|a,b,s\rangle_S |a,b,s\rangle_I
$$
in subslot coordinates, after reversing the idler frequency convention by a carrier relabeling or conversion. The opposite frequency detunings cancel their pulse-time phases. The remaining known pump and propagation phases may be removed locally. The identity $\sum_s |s,s\rangle=\sum_c(F|c\rangle)(\bar F|c\rangle)$ gives the desired three Bell pairs in the train-mode basis, with the idler phase label reversed. This realizes the same resource as the following port description under the stated assumptions. It relies on a coherent sum of emission times, so a recorded pump-pulse index would destroy the required correlations.

## Equivalent port resource and graph preparation

Use $d^3$ coherently pumped pair creation alternatives in distinct matched ports. In the undepleted low-gain idealization their generator has creation part
\[
 G^+=\frac{1}{\sqrt{d^3}}\sum_{a,b,c} S^\dagger_{abc} I^\dagger_{abc}
\]
where each creation operator is in its own port with the same reference envelope on its side. One realization in this model uses a balanced pump splitter, identical single-mode pair sources, calibrated phases and no record of the emitting source. Vacuum and multiple pairs are outside the one-pair sector. For equal squeezing the normalized one-pair component is exactly $G^+|0\rangle$ even before taking the weak limit, by expanding the product of equal two-mode squeezed vacua. Pump coherence and absence of residual distinguishability are essential. Apply the inverse sorters, yielding three independent Bell pairs in time, frequency and subtrain shape. A reversal of an idler frequency labeling can be absorbed into its routing.

Name the vertices in order
\[
 (S_a,I_a,I_b,S_b,S_c,I_c).
\]
Apply $F$ to vertices $2,4,6$. Each equal-label Bell pair becomes the two-vertex graph edge, with coefficient $\omega^{jk}/d$. Add masks $\omega^{I_a I_b}$ and $\omega^{S_b S_c}$ on the respective single photons. The result is
\[
 |G\rangle=d^{-3}\sum_{\boldsymbol z\in\mathbb Z_d^6}
 \omega^{\sum_{j=1}^5 z_j z_{j+1}}|\boldsymbol z\rangle .
\]
Both new edges are deterministic on the encoded pair, with no postselection on the mode values. Generating a pair in a specified trial is a separate probabilistic step. Across photons the graph preserves the initial Schmidt rank $d^3$. Starting with the old four-site state and product ancillas and using only local optical networks could never achieve this rank.

## Application of the Sciara et al. two-setting witness

Let $X|z\rangle=|z+1\rangle$, $Z|z\rangle=\omega^z|z\rangle$. The six operators $K_j=X_j\prod_{k\sim j}Z_k$ are conjugates of the independent $X_j$ by the graph diagonal. They commute and their common eigenvalue-one space is exactly the graph ray. Measure all odd vertices in $X$ and all even in $Z$ using the sorters and local basis changes. Fail the run if any odd generator has value other than one. Exchange roles in the second setting. If the two failure probabilities are $p_o,p_e$, then
\[
 F_G=\langle G|\rho|G\rangle\ge 1-p_o-p_e
\]
because the two success projectors commute and their product is the target projector. This works for composite $d$. The ideal calculation gives both probabilities zero.

Across any nontrivial bipartition strip off the within-side graph phases. The reduced density on the first side has entry $d^{-|A|}$ at $(x,x')$ if $M^\top(x-x')=0\bmod d$ and zero otherwise, where $M$ is the cross adjacency matrix. Its nonzero spectrum is flat with eigenvalue $1/|\operatorname{im} M^\top|$, by grouping equal images into constant blocks. Some crossing edge has coefficient one, so the image has at least $d$ elements. Thus every biseparable mixture has $F_G\le1/d$, with equality attainable on a cut isolating an endpoint. The witness certifies genuine six-party entanglement if $p_o+p_e<1-1/d$. The parties are logical factors, with no assertion of spacelike separation.

For independent settings with $n_j$ independent identically prepared pair trials per setting, add $\sqrt{\log(2/\alpha)/(2n_j)}$ to each empirical failure rate to obtain a simultaneous one-sided test of confidence at least $1-\alpha$ by Hoeffding and a union bound. This presupposes calibrated local analyzers and a setting-independent input ensemble. If each implemented success effect differs from its ideal effect by at most $\eta_j$ in operator norm, add $\eta_j$ as well. Include flagged erasures as failures on the trial ensemble, or report only a conditional witness with a justified sampling assumption. Coincidence filtering with unknown setting-dependent losses cannot by itself support the unconditional witness.

The same bound allows a design tolerance. For a pure input with the ideal source and isometric stages whose operator norm errors on the corresponding ideal subspaces sum to $\delta$, telescoping gives final vector error at most $\delta$. Each ideal setting then fails with probability at most $\delta^2$. Hence $2\delta^2<1-1/d$ suffices with perfect analysis in the infinite-statistics model. The source fidelity, timing, phase locking, conversion errors, losses and pair contamination must be established in an experiment.
