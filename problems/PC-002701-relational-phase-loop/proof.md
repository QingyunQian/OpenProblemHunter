# A relational controlled geometry and a closed phase comparison

Work to leading order in branch overlap and in probe backreaction. Retain two orthogonal, coherently controllable source alternatives and classical geometry conditioned on each. The construction specifies preparation and recombination maps as well as branch geometry. Two unconnected classical solutions alone do not fix a relative phase.

## Geometry and comparison

Include physical markers in the data: a laboratory worldline with proper clock, a transported triad initialized by body directions, and the supports holding the probe. Use proper time and spacelike exponential coordinates off that line in a regular tube, or four independent scalar reference fields $X^\mu$ there. For branch $b$ let $Y_b$ be the embedding from these readings into the branch and use
$$\widehat g_{\mu\nu}(X)=\sum_{b=0,1}|b\rangle\langle b|\,(Y_b^*g_b)_{\mu\nu}(X).$$
Do the same for all sampled matter fields. The kets include the corresponding constrained near gravitational field and source supports. Under independent pushes by diffeomorphisms $\varphi_b$, $Y_b$ becomes $\varphi_b Y_b$ and the pullback is unchanged. A passive change of reference coordinates acts on all records including the probe paths. Distinct physical reference systems must instead be related by their actual transformations. Conditional on $b$ the metric and matter are precisely the chosen classical solution, with the classical field equations holding blockwise. This low-energy sector does not solve a field equation with the expectation value of the source.

Use probe path qubit $j=0,1$ with timelike arms $\gamma_j$ specified by reference readings between common splitting and recombination regions. In units $c=1$ set
$$\theta_{bj}=-m\hbar^{-1}\int_{\gamma_j}\sqrt{-(Y_b^*g_b)_{\mu\nu}dX^\mu dX^\nu}+\theta^{\rm control}_{bj}.$$
This is the leading massive-particle action phase. Include the measured laser or trap phases and the source action if needed. In the test-mass limit the on-shell first variation from changing background dynamical fields vanishes at fixed boundaries by stationarity; counting the Newtonian pair interaction again as an independent source phase would double count it. Require mixed control phases calibrated by empty runs or modeled explicitly. Only dependence on one index can be dropped without calibration.

## Coherence test

Split the source by a memory qubit, split the probe coherently and implement the diagonal phase on their equal superposition. Reverse the controlled displacements of both systems while retaining their labels in internal qubits. The supports must return to common states. This is a unitary recombination because labels remain orthogonal. The output amplitudes are $e^{i\theta_{bj}}/2$. Define
$$\Delta=\theta_{00}+\theta_{11}-\theta_{01}-\theta_{10}.$$
One-qubit phase rotations remove the first three phases, leaving the fourth equal to $\Delta$. For the pure state the concurrence is $|\sin(\Delta/2)|$ by the two-by-two determinant. Measuring probe path $j$ and the source in a phase-scanned equatorial basis gives
$$\Pr(+,j)=\tfrac14[1+\operatorname{Re}(e^{-i\beta}e^{ij\Delta}\eta_j)],$$
where $\eta_j$ is the overlap of the unobserved final records in branches 0 and 1 at that probe path, with phase convention $\langle E_{0j}|E_{1j}\rangle$. An incoherent source mixture gives $1/4$ for both. Complete leakage of branch information kills the test. For identical final records the shift of the two fringes is the invariant mixed phase. This distinguishes evidence of coherence from evidence that the probe experiences a source-dependent relative phase.

## Explicit weak-field realization

Place the two source locations at laboratory coordinates $0,d$ and the two probe arms at $R,R+d$ along one axis with $R>d$. Hold them nonrelativistically for time $T$ in the static weak-field region. The laboratory clock subtraction is constant across arms in a given branch. For a compact spherical source of mass $M$, $\Phi=-GM/r$ and $d\tau=dt(1+\Phi/c^2)$ up to the reference subtraction and higher orders. Restoring units gives the holding contribution
$$\Delta_{\rm hold}=\frac{GMmT}{\hbar}\left(\frac2R-\frac1{R+d}-\frac1{R-d}\right)
=-\frac{2GMmT d^2}{\hbar R(R^2-d^2)}.$$
The relative separations make the branches inequivalent even if isolated source metrics would be related by translation. Use a distant massive support with recoil and field included in the branch data. Its mixed gradient must be bounded or subtracted. The displayed term is the point-source contribution, not an assertion that the support has no field. Take the difference at two hold durations with matched smooth ramps to remove ramp phases. Establish each stationary field causally before the hold, wait for transients to pass, and recombine sufficiently slowly to limit radiative distinguishability. Residual radiation and recoil enter $\eta_j$. No instantaneous remote change of the field is used.

The prescription applies to a specified coherent sector. Without access to phase-preserving recombination, every block-diagonal measurement has exactly the same probabilities in the mixture.

## Scope, attribution and a support error budget

The four-branch combination is the same mixed Newtonian phase used in [Bose et al. (2017)](https://arxiv.org/abs/1707.06050) in a source–probe assignment. Its reading via different proper times is shared with [Christodoulou and Rovelli (2019)](https://arxiv.org/abs/1808.05842). What is added here is a prescribed reference-field pullback with matched-duration differencing and an explicit loss of interference through the record overlap. This does not construct a background-independent quantum theory of reference bodies.

For a quantitative sufficient support test, pair each support mass element $dm$ between the two source branches during the hold. Suppose its paired positions differ by at most $a(dm)$ and the straight interpolation between positions stays at distance at least $R_s(dm)>0$ from every point on the segment between the two probe arms. The Newtonian kernel $1/|x-y|$ has Hessian eigenvalues $(2,-1,-1)/|x-y|^3$. Integrating the mixed derivative along both segments bounds the absolute support contribution per unit time by
$$
 \frac{2Gm d}{\hbar}\int\frac{a(dm)}{R_s(dm)^3}\,dm .
$$
For rigid compensation of center-of-mass recoil by a support of mass $M_s$ with displacement $Md/M_s$ and separation at least $R_s$, the ratio to the displayed source signal is at most $R(R^2-d^2)/R_s^3$. This gives a geometry test, independent of simply making the support heavy. For time-varying supports integrate the bound over the two unmatched time intervals. Without a position pairing and distance bounds no small support error is claimed. The calculation assumes a prescribed coherent sector, static weak fields, a test probe and leading order only. Recoil which labels the path can still destroy the visibility.
