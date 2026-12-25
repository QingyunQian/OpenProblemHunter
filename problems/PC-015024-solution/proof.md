# Conditional complete positivity from consistent preparations, calibrated spectator marginals and an admissible entangled input

**Scope.** Assume (1) preparation consistency under classical mixing with positive joint outputs, (2) return of pure reference marginals in the specified product tests and calibration with the reference maximally mixed, and (3) physical admissibility of the maximally entangled input. These are hypotheses on the experiment. Section 3 includes a sufficient model separated by construction. The [linearized calculation with a material carrier](gravity.md) derives logical isolation under an internal symmetry assumption, including coupling to the orbit of that carrier. No general isolation theorem for arbitrary reference devices is claimed.

**Prior argument and increment.** [Simon, Bužek and Gisin](https://arxiv.org/pdf/quant-ph/0102125), p. 3, [Phys. Rev. Lett. 87, 170405 (2001)](https://doi.org/10.1103/PhysRevLett.87.170405), already infer CP from positive evolution on entangled inputs with an untouched other system, and already give global transposition as a no-signalling counterexample when that operation need not be available. Here I derive the relevant identity extension from **finite reference-marginal tests** and affine preparation consistency, characterize which entangled probes suffice, and quantify finite errors including an optimal mean-disturbance bound. The gravitational example explains the difference between an isolated logical label and an uncoupled physical carrier.

Let $`A`$ be the two paths of each of two masses taken together, $`d=\dim A=4`$. Work at a fixed elapsed time. Use a symmetric preparation convention for the logical paths and specify the physical decoding of the final paths. The implications depend on the preparation domain and spectator properties.

* **Yes**, a four-level reference with ordinary joint state probabilities, preparation consistency and an undisturbed reference marginal suffices. Even a finite set of pure-product tests and physical admissibility of one entangled input suffice. One need not postulate the action of the device on off-diagonal reference blocks or a CP joint evolution.
* **No**, low velocity, weak Newtonian gravity, positivity on the path system and absence of signals in a restricted set of preparations alone do not imply this. In particular a reference with fixed mass density must still preserve internal coherence. Long-range fields and the definition of the path subsystems matter.
* With finite precision the same reasoning gives an explicit distance to a channel. There is also a separate sufficient criterion requiring no reference if phase covariance and absence of path transfer are dynamical inputs.

Two companion proofs specify exactly how far these conclusions extend.

* [Which preparations suffice?](probes.md) For any finite list with the product tests below, the implication for **all** positive trace-preserving path maps holds precisely if some probe is pure with full Schmidt rank. I give a spectral criterion for arbitrary preparation sets and a quantitative mixed-probe estimate.
* [Optimal error law](sharp.md). If a positive trace-preserving joint rule is available on **all** inputs and $`\Phi`$ is calibrated with $`I/d`$ on the reference, the diamond distance of $`\Phi`$ to the channel set is at most $`\min(5e,3)`$. Here $`e`$ is the average probability of failing to recover a pure reference state with paths maximally mixed, measurable with twenty settings. This bound is sharp at every $`e`$. The simpler bound in Section 2 trades precision for an assumption involving only one entangled input.

## 1. Exact assumptions and tests

Use an operational tensor product $`A\otimes R`$ for two independently addressable logical systems, with $`R`$ of dimension four. This need only hold on the prepared and decoded code. It does not assume a tensor factorization into strictly localized **bare** matter and a separate constrained gravitational field. Remove the known free evolution of $`R`$ at readout. Take the following conditions.

1. Classical randomization of preparations is respected. Two preparations of the same joint density matrix give the same output statistics after the specified protocol, including any treatment of the field. Joint output tomography is that of an ordinary positive unit-trace state. Thus on the convex operational domain there is a common affine rule $`G`$ for joint outputs. On a full state domain this is just a positive trace-preserving map, with no assumption of complete positivity. A fixed time, controls, path definition and readout are essential.
2. For a finite set of product inputs $`\rho\otimes P`$ the output marginal on $`R`$ is $`P`$. In both factors take the 28 projectors onto basis vectors and the normalized vectors $`|i\rangle\pm |j\rangle`$ and $`|i\rangle\pm i|j\rangle`$ for each $`i<j`$ (two signs for each phase, division by $`\sqrt2`$ understood). These projectors span the Hermitian matrices. The map being studied, $`\Phi`$, agrees on the tested $`\rho`$ with the $`A`$ marginal when $`R`$ is maximally mixed. This last calibration identifies the same two-mass process with the reference present. A known deterministic background field of the apparatus can instead be included in the definition of $`\Phi`$.
3. The same protocol permits the input $`\Omega=|\Omega\rangle\langle\Omega|`$ with $`|\Omega\rangle=d^{-1/2}\sum_i |i\rangle_A |i\rangle_R`$, and gives a physical output. In path labels this can be made from two path-reference Bell pairs, with two logical qubits in one spectator. It requires entanglement across $`A:R`$. Classical labels alone cannot perform this test.

For a positive joint state with a pure marginal the support is in the corresponding one-dimensional reference sector. The complementary positive block has zero trace and positivity kills the cross blocks. Thus at fixed tested $`\rho`$,


```math
G(\rho\otimes P)=\sigma_P\otimes P .
```


For a pair $`i,j`$ write $`P_\pm`$ for the real superpositions, $`P_i,P_j`$ for the basis states. Equality of the two ensembles of $`(P_i+P_j)/2=(P_++P_-)/2`$ implies


```math
\sigma_i\otimes P_i+\sigma_j\otimes P_j
 =\sigma_+\otimes P_++\sigma_-\otimes P_- .
```


The $`i,i`$ and $`j,j`$ blocks give $`\sigma_i=\sigma_j`$, and the off-diagonal block gives $`\sigma_+=\sigma_-`$. Both equal the same state. Repeat with imaginary superpositions. Thus the $`A`$ marginal is independent of the tested pure reference, even without assuming this separately. Calibration identifies it as $`\Phi(\rho)`$.

Product tests span the joint Hermitian matrices. In particular if the whole domain is available, $`G=\Phi\otimes{\rm id}_R`$ by linearity. If the operational domain is restricted to the convex hull of the tested products and $`\Omega`$, one still knows the output on $`\Omega`$. For $`E_{ij}=|i\rangle\langle j|`$, $`X_{ij}=E_{ij}+E_{ji}`$ and $`Y_{ij}=-iE_{ij}+iE_{ji}`$,


```math
\Omega=\frac1d\sum_i P_i\otimes P_i+
 \frac1{2d}\sum_{i<j}(X_{ij}\otimes X_{ij}-Y_{ij}\otimes Y_{ij}). \tag{1}
```


Each $`X`$ or $`Y`$ is a difference of tested projectors. The signed expansion has coefficient sum one. To justify using only physical mixtures, move the negative terms to the left with $`\Omega`$ and normalize the two sides by their common total weight. Preparation consistency forces the same identity on the outputs. Consequently


```math
0\le G(\Omega)=J_\Phi=(\Phi\otimes{\rm id}_d)(\Omega).
```


This is the normalized Choi test. Indeed decompose $`J_\Phi`$ as a sum of positive rank-one terms, writing each vector as $`(K_l\otimes I)|\Omega\rangle`$. Comparing the $`i,j`$ reference blocks gives $`\Phi(E_{ij})=\sum_l K_l E_{ij}K_l^\dagger`$ and trace preservation gives $`\sum_l K_l^\dagger K_l=I`$. This derives CP for all auxiliary dimensions. It does not imply that every other physical reference is isolated.

## 2. Quantitative version

All errors below use the trace norm **without** the conventional factor $`1/2`$. Suppose every tested output $`\omega_P`$ satisfies
$`1-\operatorname{Tr}(I\otimes P)\omega_P\le\epsilon`$ and the calibration error on the maximally mixed reference is at most $`\eta`$ in trace norm. Keep affinity exact for now. Put $`\sigma_P=\operatorname{Tr}_R\omega_P`$ and $`a=2\sqrt\epsilon+\epsilon`$. Projecting onto $`I\otimes P`$ changes the unnormalized joint state by at most $`2\sqrt\epsilon`$. To see this, purify, split the vector into its projected part and a discarded vector of norm at most $`\sqrt\epsilon`$, use the triangle inequality for the difference of outer products and trace out the purifier. The projected $`A`$ block differs from $`\sigma_P`$ by a positive discarded block of trace at most $`\epsilon`$. Thus


```math
\|\omega_P-\sigma_P\otimes P\|_1\le a.
```


In the unnormalized pair-ensemble equality above the product approximations therefore have residual at most $`4a`$. Compressing to the $`i`$ and $`j`$ reference vectors gives $`\|\sigma_i-\sigma_j\|_1\le 8a`$. Compressing to either superposition gives distance at most $`4a`$ from $`(\sigma_i+\sigma_j)/2`$. For $`d=4`$ a basis state differs from the four-state average by at most $`6a`$, and a pair average differs by at most $`4a`$ (average its differences with the two remaining states). Hence every tested joint output is within $`9a+\eta`$ of $`\Phi(\rho)\otimes P`$. If the $`A`$ marginal is directly calibrated on every product to error $`\eta`$, replace $`9a+\eta`$ by $`a+\eta`$.

The sum of absolute coefficients in (1) after expanding the differences is $`1+4\binom d2/d=2d-1=7`$. Therefore


```math
\|J_\Phi-G(\Omega)\|_1\le \delta=7(9a+\eta).
```


If consistency of the two **normalized** mixtures implementing (1) holds with additional trace-norm error $`\zeta`$, add $`4\zeta`$ to $`\delta`$, since the common weight is four (assume the product mixture comparisons otherwise exact). These are conservative bounds.

For an explicit CP repair suppose $`\Phi`$ is positive and TP. Write $`J_\Phi=J_+-J_-`$ for its positive and negative parts, $`r=\operatorname{Tr}J_-\le\delta/2`$ by testing the negative projection and using equal traces. With $`T=\operatorname{Tr}_A J_-`$ and any density matrix $`\tau`$ on $`A`$ set


```math
J_\Psi=\frac{J_++\tau\otimes(rI-T)}{1+dr}.
```


This is positive since $`0\le T\le rI`$, with reference marginal $`I/d`$. Thus $`\Psi`$ is CPTP. Moreover for **every** size of ancilla and every input state $`\chi`$,


```math
\|[(\Phi-\Psi)\otimes{\rm id}](\chi)\|_1\le 2dr\le d\delta .
```


To see this, split the map difference into two CP maps with Choi matrices $`drJ_+/(1+dr)`$ and $`J_-+\tau\otimes(rI-T)/(1+dr)`$. They have equal output traces on each extended input since the difference annihilates trace. For the first map the effect (adjoint on identity) is $`d`$ times the transpose of the reference marginal and is bounded by $`dr I`$, using $`\operatorname{Tr}_A J_+=I/d+T`$. The triangle inequality proves the estimate. Finite precision therefore certifies proximity, without forcing exact CP at nonzero error.

## 3. Physical content in a nonrelativistic apparatus

**Preparation and gravity.** Use four orthogonal, trap-defined paths and an operational reference code. Include the constrained Newton field of each branch in defining its dressed path, or eliminate the constraint into the Newton pair potential. Do not reset a branch-dependent gravitational record to the same independent state by assertion. If environmental records of how the *same* logical density matrix was made affect subsequent readout, condition 1 fails. One sufficient model uses a fixed isometric encoding of the logical states, including any compulsory dressings, with the same preparation of remaining independent radiation, matter and control modes. Loss or leakage is included as a recorded outcome or bounded in the calibration, without normalizing on successful trials in an input-dependent way.

For example, after eliminating the constraint a quantum model with joint generator $`H_{AE}(t)\otimes I_R+I_{AE}\otimes H_R(t)`$ in logical variables satisfies the spectator test. $`E`$ denotes residual dynamical modes. For fixed narrow paths one can take $`H_{AE}`$ block diagonal with branch energies $`-G_{\rm N}m_1m_2/r_{ij}(t)`$ and different field evolutions $`U_{ij}`$ on each branch. The coherence matrix after tracing the field has entries $`\operatorname{Tr}(U_i\sigma_E U_j^\dagger)`$ using single indices for branches and including phases. This is a positive Gram matrix with diagonal one. A classical random field with an input-independent law of phase histories also gives such a Gram matrix by averaging. These are physical sufficient models, not assumptions needed for the finite test. Input-dependent stochastic laws or uncontrolled initial correlations need separate analysis.

**Decoupling.** A candidate reference is a pair of protected internal qubits with the same trapped center-of-mass distribution for every logical value. Require the projected mass density, including relevant binding-energy differences, to be proportional to the logical identity to the required accuracy, with negligible leakage matrix elements. Include supports, clocks, readout hardware and any shared noise that could couple to the logical state. Gravity from a common source distribution can still act on $`A`$. It contributes to the calibration even if it cannot read out the reference. Reference-only phases must be known and removed. State-dependent force gradients, time dilation of nondegenerate levels, independent dephasing of $`R`$, and radiation carrying reference information can all disturb its superpositions. The ability to prepare and jointly read out the entangled code must be retained.

A simple worst-case budget is obtained by writing the full residual interaction in the decoupled interaction picture as $`V(t)`$ with operator norm at most $`v(t)`$ on the relevant evolution space. Integrating the unitary equation gives trace-norm output error at most $`2\int v(t)dt/\hbar`$ for normalized inputs including extensions. For example if the masses remain at distances at least $`L`$ from the reference support, and the operator-norm integral of the noncommon reference mass density is at most $`\Delta m`$, the direct Newton contribution is bounded by $`G_{\rm N}(m_1+m_2)\Delta m/L`$ in a path-diagonal model. This follows by bounding the Newton kernel pointwise and does not include other residuals. For a pure reference test, the ideal output has no component in the perpendicular reference subspace. With a common initial environment, the norm of the actual vector projected there, including any purifier, is at most $`\int v(t)dt/\hbar`$ by the same unitary estimate. Thus this disturbance mechanism contributes single-test failure probability at most $`(\int v(t)dt/\hbar)^2`$ when present alone. The microscopic unitary model already supplies CP. The operational result in [sharp.md](sharp.md) also covers a broader class of joint rules. If the projected density is exactly scalar and no coupling drives the system out of the code, this direct term vanishes after subtracting the common potential. Distance or $`v_{\rm particle}/c\ll1`$ alone gives no uniform error bound at arbitrary interrogation times. Gauge dressing may obstruct exact subsystem independence, as discussed in the subsystem-independence paper in the README. An exact conclusion follows in a controlled limit of vanishing errors for a fixed limiting map by closedness of the Choi cone.

## 4. An independent path criterion and failure modes

If paths do not exchange populations and the interaction commutes as a **map** with rephasing either mass's path amplitudes independently, CP even follows from positivity on $`A`$ alone. Here is the argument. Each basis projector is fixed by positivity and its diagonal. For any pair of basis labels $`i,j`$, inputs supported there have outputs supported there by the same reasoning. The map on $`E_{ij}`$ thus has only that two-dimensional block and zero diagonal (use polarization). Under the two independent local relative phases, $`E_{ij}`$ and $`E_{ji}`$ carry distinct conjugate characters for every $`i\ne j`$. Covariance eliminates the reverse coherence. Hence $`\Phi(E_{ij})=C_{ij}E_{ij}`$. Positivity on the uniform coherent superposition gives $`C/d\ge0`$. Factoring $`C`$ supplies diagonal Kraus operators and proves CP. This is useful for ideal path-preserving phase/dephasing models. It alone does not establish physical isolation of a particular spectator.

Transposition in the path basis is positive, TP, preserves path populations, and works with any reference restricted to classical flags in the tested basis. On $`\Omega`$ its formal identity extension produces the swap divided by four, with eigenvalue $`-1/4`$ on antisymmetric vectors. As in [Simon, Bužek and Gisin](https://arxiv.org/abs/quant-ph/0102125), even a positive rule on all joint inputs with no remote signalling can be obtained by **global** transposition, but that transposes the reference marginal too. It fails the imaginary-superposition tests. Thus no signalling, or invariance of a classical mass distribution, must not be substituted for the spectator condition. These examples delineate logical implications without proposing transposition as a theory of gravity.

The Choi criterion, assignment-map cautions and quantum and hybrid sufficient models are prior tools. The finite marginal-only consistency test, its explicit error-to-channel bounds and the local-rephasing alternative specify what needs to be justified or calibrated in this four-path problem.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
