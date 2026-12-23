# PC-9606 | A deterministic apparatus construction under measurement dependence

Here is a deliberately engineered existence model for finite-dimensional measurement networks. It uses ordinary forward propagation in space. Its cost is preparation of correlated controller and reservoir coordinates in the common past. These are real restrictions on the ensemble. The construction makes no claim that actual cosmic Bell settings are produced that way.

## One detector

Encode a pure signal by the real and imaginary quadratures of a vector of modes. Mixed signals can include local purifying modes. A switch setting $x$ configures a lossless mode network implementing the isometry

$$
 \psi\longmapsto\bigoplus_{a,\mu}K^x_{a\mu}\psi,\qquad
 \sum_{a,\mu}K^{x\dagger}_{a\mu}K^x_{a\mu}=1.
$$

Here $a$ indexes physical output ports coupled to different latches. Orthogonal unused ports initially empty extend the isometry to a unitary. Two-mode rotations and phase delays implement it by successive elimination of columns. Thus the apparatus defines its measurement through couplings and port wiring. Use a square-law integrator at each port with speed $I_a=\sum_\mu\|K^x_{a\mu}\psi\|^2$ during the readout gate. These are classical mode intensities.

Take one pair of real environment coordinates $(u_a,v_a)$ per port, distributed on the uniform energy shell $\sum_a(u_a^2+v_a^2)=1$, independently of the signal and the setting. The stored thresholds $r_a=u_a^2+v_a^2$ can be read by the same square-law coupling. A ramp from zero fires upon reaching $r_a$. The first arrival at a common comparison junction locks a one-hot register and blocks further pulses. Equal signal delays to the junction are included in the wiring. Use infinite firing time at a dark port and an arbitrary fixed tie convention on a null set. Delay before the first firing is at most one gate unit because both $I$ and $r$ sum to one.

Polar coordinates give **uniform simplex** threshold fractions. The survival probability at gate time $s\in[0,1]$ is the remaining simplex volume $(1-s)^{d-1}$ for $d$ ports. The face swept by port $a$ in $ds$ contributes $(d-1)I_a(1-s)^{d-2}ds$. Integration gives $I_a$ for each port (one port is trivial). Thus neither an outcome table nor setting-dependent exponential clocks are required in the reservoir. Given the initial quadratures, switches and signal all records are deterministic.

For a concrete amplification rule, the junction releases a positive or negative seed into each local pointer according to its latched bit. After seeding take $\dot Q=Q-Q^3$ at each pointer, and copy its sign to neighboring memory cells with one gate delay per link. The two stable limits are $\pm1$, and a single port is positive. This is dissipative apparatus dynamics. If reversible microscopic registers are desired, retain the inputs at each gate, write the answer on blank registers by controlled additions, and send unused records into outgoing environmental wires. The discarded inputs may not be erased by a many-to-one isolated Hamiltonian update. The determinism here requires no fundamental Hamiltonian postulate.

## Separated trials with one unconstrained setting

Prepare a controller register $C$ and one detector reservoir $R_A$ at a common event. A rotor phase uniformly distributed on the circle and partitioned into sectors of lengths $2\pi p_x$ selects the setting after a specified time of free drift. Split copies of the **classical** initial phase and reservoir coordinates into signals traveling to Alice and the source. The source evolves its copies with the same prescribed delays. Bob's controller and reservoir are independent. The local switch can occur after emission and at spacelike separation from Bob's.

For a bipartite preparation $\rho$ the source has a classical register of its mode coefficients. It computes the Alice intensities by running the network on a purification including the second factor as spectator. It runs the same comparator using its copies, obtaining $a_*$, and emits to Bob the normalized mode description of

$$
 \rho_{B|a_*,x}=
 \frac{\operatorname{Tr}_A\sum_\mu(K^x_{a_*\mu}\otimes1)\rho
 (K^{x\dagger}_{a_*\mu}\otimes1)}{I_{a_*}} .
$$

A zero-intensity branch is never emitted except possibly on a null set. Send Alice her marginal signal with a local purification. Her actual detector has the same port intensities and thresholds, so her latch selects $a_*$. Bob's actual setting $y$ can be chosen after emission independently even of the microscopic preparation. The simplex calculation now gives

$$
 \Pr(a,b\mid x,y)=\operatorname{Tr}[(E^x_a\otimes E^y_b)\rho],
 \quad E_a^x=\sum_\mu K^{x\dagger}_{a\mu}K^x_{a\mu}.
$$

Summing either index verifies operational no-signaling. For a singlet the first race has equal intensities, Bob receives Bloch vector $-a\hat x$ for signs $a=\pm1$, and the joint law is $(1-ab\,\hat x\cdot\hat y)/4$.

All matrix operations can be placed on a finite array of neighboring processors before emission with arbitrarily long preparation time. No joint amplitude register is updated across spacelike separated laboratories. The cost may be exponential. For finite protocols repeat the conditional-state update in any fixed order extending the causal order of instruments. Spacelike instruments commute. For adaptive settings the common processor must receive the initial programs and randomizer coordinates needed to emulate the preceding instruments; only the final independent station can be left unpredicted. Conditional branches use normalized instrument outputs for subsequent gates. This extends to finite measurement trees by the probability chain rule. Ideal real registers give the exact formulas, and finite precision approximates any fixed finite experiment since ties have zero measure.

## Scope of the violation

In the singlet example the hidden signal arriving at Bob depends on Alice's controller coordinate, although the two setting frequencies factor. Redrawing Alice's switch *independently of its past copy* after emission leaves the source prediction tied to the old switch. For isotropically distributed old axes the observed singlet correlation with the new independent axis is then lost. The theory is thus conditional on a preparation mechanism that includes relevant parts of the environment. It does not solve the stronger problem of stability under arbitrary uncorrelated interventions. The uniform energy-shell ensemble is an explicit statistical postulate; its simplex law follows by geometry.

For comparison see [Hall's singlet model](https://arxiv.org/abs/1007.5518), [a deterministic collapse toy model](https://arxiv.org/abs/2010.01327), [a gravitational detector proposal](https://arxiv.org/abs/2510.11037) and [the measurement problem discussion](https://arxiv.org/abs/2206.10445).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
