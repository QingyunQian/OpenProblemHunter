# An assumed deterministic selector with rotating measurement frames and joint ports

One-wing trace-preserving damping leaves the distant marginal unchanged. To obtain joint outcomes within the assumed model, each common-past replica must run the comparator on the full product basis. For settings a,b and signs A,B use four ordered port intensities (1−AB a·b)/4, from the singlet projectors. They sum to one. The same telescoping selector proof now chooses one joint label on both replicas with that weight. Each reports its own component. Summing either sign gives 1/2 and the correlation is −a·b. This requires both settings in the replicated data. The sequential residual-vector update below is a separate assumption.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9033#issuecomment-8104721596) points to [Ciepielewski, Okon and Sudarsky](https://arxiv.org/abs/2008.00631) for the common-past whole-system copy. The explicit port comparator and moving contact frame implement this scheme for finite protocols.

I give an existence construction for finite-dimensional finite experiments in the ideal measurement limit. It has deliberately expensive hidden memory. It requires exact common-past correlations between settings and apparatus replicas. It is neither a relativistic field theory nor a proposal that these correlations are natural. No result of a future measurement is included as an initial condition.

## Ontic registers and detector motion

Use a deterministic network of cells with a fixed clock and copying signals traveling at finite speed. Real registers can have arbitrary precision. A local register may hold a whole array of complex amplitudes and a positive trace-one array $`X`$, including the scratch space for matrix operations. These are local numerical coordinates in the model. No register at one laboratory refers by dynamical coupling to a register at a spacelike separated laboratory. A quantum density operator assigned operationally to a preparation describes the ensemble. In a pure preparation a corresponding amplitude register can be identical across runs, with the motor and selector coordinates varying. Mixtures may use an initial ensemble of pure preparations or a purification.

A detector of dimension $`d`$ has a clock $`s`$, angular drive $`G`$ and frame $`U\in U(d)`$. For example on successive unit clock intervals use

```math
\dot s=1,\qquad \dot U=G_j U,\qquad \dot G_j=0,\qquad G_j^\dagger=-G_j.
```

A circular shift of a finite register advances the motor word on clock crossings. This defines an autonomous piecewise flow. Stops correspond to a zero drive. Different noncommuting drives are allowed. A detector has fixed, ordered *body ports*, with distinct readings $`a_i`$. A signal in lab coordinates enters the ports by the inverse frame rotation. Thus the setting observed when the particle reaches the detector is the operator $`U\operatorname{diag}(a_i)U^\dagger`$ at contact. Neither the measured lab basis nor a terminal boundary condition appears in the universal update equations. A rotation of the assembled detector rotates every attracting ray. The drive can itself be produced by a deterministic controller acting on the motor word.

Until a measurement pulse the amplitude arrays evolve by the specified free and interaction gates, or by $`\dot z=-iHz`$ in continuous time with $`\hbar=1`$. At contact transfer the incoming signal to the body coordinates $`b=U^\dagger z`$, and initialize $`X=bb^\dagger`$. In the simple stopped-detector protocol the frame stops at contact. More generally store the instantaneous frame by a latch. The following updates operate in these coordinates. Reading back in lab coordinates means conjugation by the latched frame.

## A nonlinear local switch

Assign two real selector coordinates $`(x_j,y_j)`$ for each port $`j>1`$, held fixed during the pulse. Put $`u_j=x_j^2+y_j^2`$. Initially the pairs are independent uniform area points in the unit disk, fresh across events. This is a measure on initial data. There are no stochastic update steps. For each $`j>1`$ start a comparator at zero and for unit internal time drive it by

```math
\dot q_j=u_j |b_j|^2-(1-u_j)\sum_{i<j}|b_i|^2.
```

Positive final sign directs **every** coupler between $`j`$ and a lower port toward $`j`$. Otherwise they all point toward their respective lower ports. Equality uses the latter convention. The input used in the comparator is latched before damping. This nonlinear device compares port intensities weighted by radial disk area. It is the disk selector of Donadi and Hossenfelder expressed in detector coordinates. I take the intensity response, the disk measure and the following pairwise contacts as constitutive assumptions.

## A contact law yielding the effective master equation

For each oriented pair from $`m`$ to $`n`$ form the elementary matrix $`J=|n\rangle\langle m|`$ between body ports. In each short step $`\delta`$ supply a fresh blank two-slot register. Rotate the plane of channels $`(m,0)`$ and $`(n,1)`$ by $`\theta=\sqrt{\kappa\delta}`$, leaving other channels unchanged. Sum the diagonal slot blocks back into $`X`$ and discard the used slot. This is a deterministic local array update, with no measurement or outcome sampling. Its exact map is

```math
X\mapsto C X C^\dagger+\sin^2\theta\,JXJ^\dagger,
 \qquad C=1+(\cos\theta-1)J^\dagger J .
```

Apply each pair once per step, interleaved with the unitary evolution for $`\delta`$. The expansion of the product has error $`O(\delta^2)`$ per step at fixed dimension and fixed $`\kappa`$. Thus in the limit

```math
\dot X=-i[H_{\rm body},X]+\kappa\sum_J
 (JXJ^\dagger-\tfrac12\{J^\dagger J,X\}) .
```

The convergence on bounded time intervals follows by telescoping the one-step errors of bounded linear maps. Write jumps in the trace-preserving sender-to-receiver convention fixed by the decay directions of the toy model. On returning to lab coordinates the jumps are exactly $`UJU^\dagger`$. The comparator signs are Eqs. (6) and (13) of [the toy model](https://arxiv.org/abs/2010.01327), with $`\lambda_j=x_j+i y_j`$. This gives its two-state and recursive many-state decays in the fixed-setting limit. The law for the enlarged system is nonlinear although for *latched signs* the reduced flow is linear.

For an effective description beginning before contact, use a synchronized detector copy at the source as described below. For a fixed motor program this copy can run ahead to the contact clock value. It gives the same body frame as the actual detector. Likewise the incoming free amplitudes can be computed ahead. Holding those coordinates fixed during an earlier damping interval implements the pre-detection selector convention. The earlier law is valid on the correlated preparations. It has no independent access to a future spacetime point.

## Attraction and the averaging rule

Let $`p_j=|b_j|^2`$ and $`s_j=\sum_{i\le j}p_i`$. The highest positive comparator wins, or port 1 if there is none. It has no outgoing edge and one incoming edge from each loser. With the free term off during the pulse its weight therefore obeys

```math
\dot X_{ww}=\kappa(1-X_{ww}).
```

Positivity and trace one give convergence of the full array to $`|w\rangle\langle w|`$ from every initial array in this sign sector. The lab attractors are isolated orthogonal projectors determined by the actual moving detector. For bounded free dynamics an ideal pulse may have length $`\tau\to0`$ and $`\kappa\tau\to\infty`$. By trace-norm contraction the free term changes the final array by at most $`2\tau\|H\|`$. Take the contact-step limit first. One should not demand the exact projection rule at finite damping time with a noncommuting drive.

Disk area makes $`u_j`$ uniform on $`[0,1]`$. Given $`s_j>0`$, the chance of a positive comparator is $`p_j/s_j`$. Consequently

```math
\Pr(w=j)=\frac{p_j}{s_j}\prod_{\ell>j}\frac{s_{\ell-1}}{s_\ell}=p_j
```

with port 1 understood by the same telescope. A zero prefix never wins. The null sets of exact ties can be assigned deterministically. Thus averaging in the ideal limit gives the nonselective projective channel, while the registered port gives the selective update. Between events the ensemble follows ordinary unitary evolution.

For a separately postulated sequential routing prescription, decompose the premeasurement register into a list of unnormalized residual vectors $`b_j`$ by an inverse rotation of the measured index. Run the same comparator with $`\|b_j\|^2`$, and the same contact dynamics on the measured marginal. The residual array for continuation is the normalized vector $`b_w/\|b_w\|`$, paired with the winning lab port. This last conditional routing is part of the deterministic law, not a prediction of damping on the marginal alone. The winner has nonzero weight almost surely. More generally a finite instrument uses a unitary dilation and these ports, grouping refined outcomes if needed. Induction with fresh selector disks proves the finite quantum history probabilities and conditional states. No probability distribution over outcome strings is supplied to the device.

## Locality and its price

Here is an explicit implementation for spacelike separated stations. Before distribution, a cell in their common past contains the preparation data, the initial motor and controller words, and selector disks for all potential events of a finite protocol. It broadcasts copies by causal signals. Each station runs a local array replica of the protocol in a fixed order extending causal order. Spacelike operations on distinct factors commute as quantum instruments. A replica updates its own copies of the motors and its own branch arrays, including computations for the other wings. These computations can run in advance of the physical events. The device reads only its assigned port, orienting that port with its **physical** detector. Equality of local motor and replica trajectories follows by uniqueness from the copied initial data. For adaptive drives include the local feedback rule in the replica, updating after each simulated readout. This extends the equality by induction. The ordering is fixed by the protocol, and the physical feedback dependencies must be acyclic. No signal from the actual distant setting event is required.

For instance for a singlet with spin axes $`a,b`$ the first simulated spin has equal intensities. For its sign $`A`$, the other spin has positive intensity $`(1-A\,a\cdot b)/2`$ by the residual-vector rule. The two copies agree on the first simulated sign. Each station outputs just its assigned spin. The averaged law is $`(1-AB\,a\cdot b)/4`$. The [check](check.py) includes this example, a noncommuting two-stage motor and convergence of the collision law.

In Bell's notation the complete common-past variable $`\Lambda`$ includes all motor seeds and local copies. On its support the two responses are deterministic functions of data in the respective past cones. In particular

```math
P(A,B\mid a,b,\Lambda)=P(A\mid a,\Lambda)P(B\mid b,\Lambda).
```

More strongly the local update rule itself only reads local coordinates and incoming causal messages. A distant physical change with the past fixed cannot alter the other output. The model pays for this by losing statistical independence: the setting words are already correlated with the copies in $`\Lambda`$. A last-moment change outside those correlations would break replica agreement. The model makes no claim of quantum statistics under such an intervention. For exogenous settings the selectors are independent of the motor seeds, so conditioning on those settings leaves the disk calculation unchanged. For adaptive choices the statement is conditional on the history up to each fresh selector.

This construction uses exact copying of classical hidden coordinates, substantial common-past preparation and potentially exponential internal memory. It does not clone quantum states by a quantum channel. The fixed scheduling and nonrelativistic register dynamics do not restore Lorentz invariance. The dissipative resetting and external drive do not enforce total energy conservation. It is a mathematical completion in the stated operational regime. It does not explain why nature should supply the requisite initial ensemble.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
