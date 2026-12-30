# Logical oscillator gates with vanishing error

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Use the [noise model, block coordinates and schedules](channels.md). Logical operators act on the full collective oscillator unless a qubit subspace is explicitly specified. The [compilation proof](compile.md) explains the order of limits and uniformity for entangled inputs.

## 1. Gaussian gates and Fourier teleportation

A real orthogonal mixing of a fixed number of logical positions and the same mixing of their momenta is implemented by mixing corresponding physical modes across blocks. Use finitely many two-mode rotations for a fixed logical transformation, inserting a full neutral cycle between rotations. Each rotation has entries of magnitude at most one. The unitary separates into identical mixings of the corresponding Walsh coordinates. The sum modes implement the desired mixing, and the independent output $q$ kicks add variance $\nu/(ns^2)$ to each logical position per physical layer. Logical displacements by $(x,y)$ use displacements $(sx,y/(ns))$ on all sites.

Physical phases
$$
 \prod_i \exp\!\left(\frac{i t q_i^2}{2 n s^2}\right),
 \qquad
 \prod_i \exp\!\left(\frac{i t q_i q_i'}{n s^2}\right)
 \tag{1}
$$
give respectively $\exp(i t Q^2/2)$ and $\exp(i t Q Q')$ on the collective oscillators. The remaining phases involve relative modes only, by orthogonality. After tracing those modes we have the stated gates with the same small output position noise. A neutral reset before the next step can be charged separately. Physical shear coefficients in (1) vanish for fixed $t$. We take $n$ large enough that $|t|/(ns^2)\le1$ for all of them.

For a Fourier transform use one fresh momentum resource from Section 4 of [the channel construction](channels.md). The following is a finite-noise form of the continuous-variable teleportation procedure in [Gu et al.](https://arxiv.org/pdf/0903.3233#page=10). Label data and resource pairs by $d,a$.

1. Use (1) with $t=1$ to couple them. The ideal momenta become $P_d+Q_a$ and $P_a+Q_d$. Positions are unchanged until the output kicks.
2. Read the data momentum destructively as in Section 5 of the channel construction. The reported value $m$ is $P_d+Q_a$ with an independent additive readout error $\zeta$ of variance $\nu s^2$. Maintain the resource with neutral rounds as needed while waiting.
3. Translate the surviving resource in position by $-m$, using $-sm$ at each site. Ignore the measured registers.

The effective collective output on any input, with an arbitrary reference, is
$$
             (Q',P')=(-P_d+\eta-\zeta,\ Q_d+P_a).             \tag{2}
$$
Here $\eta$ is the sum of position kicks on the resource after the coupling, including the final translation and the waiting schedule, with variance $O((1+\log n)/(ns^2))$. The resource momentum is an independent classical additive noise in (2) of variance $(1/2+\nu)s^2$. The data position kicks after the coupling do not change the data momentum measurement.

For an operator verification, evaluate an output Weyl observable $\exp(i(uQ'+vP'))$ in the adjoint channel, allowing an arbitrary reference observable as a factor. The feedforward contributes $\exp(-iu m)$. In the ideal joint variables $P_d+Q_a$ commutes with both $Q_a$ and $P_a+Q_d$, so integration over the measurement replaces $m$ by $P_d+Q_a$ with the independent readout factor. The resulting exponential separates into the data Weyl observable for $(-P_d,Q_d)$, the characteristic function of $P_a$ and the two independent classical factors. This proves the channel identity. In particular the possibly large variance of $Q_a$ cancels. Treating it as an additional independent readout error would give an incorrect result.

Write $F$ for the rotation $(Q,P)\mapsto(-P,Q)$. Both extra variances in (2) tend to zero. On inputs with bounded second moments a random displacement with vanishing second moments gives vanishing trace distance, uniformly with reference. For instance for a pure state (including a purification) use
$$
 \|(e^{-ixP}-1)\psi\|\le |x|\sqrt{\langle P^2\rangle_\psi}
$$
and the analogous bound in the other quadrature. For combined displacements use the triangle inequality after discarding the overall Weyl phase. Average and use Cauchy–Schwarz. This also controls every extra wait in the specified schedules.

## 2. A bounded nonlinear phase

For fixed real $t,\omega,\phi$ we implement
$$
                 \exp(i t\cos(\omega Q+\phi)).
 \tag{3}
$$
Insert a full neutral syndrome cycle just before this gate. Write $q_i=sQ+r_i$. The commuting relative positions $r_i$ have an input-independent centered Gaussian law. Its covariance $V$ is the Walsh conjugate of the relative position variances with the sum entry set to zero. Thus all diagonal entries equal a known number $v_n=O(1)$, and $\|V\|_{\rm op}=O(1+\log n)$. The latter follows from at most $\log_2 n$ neutral rounds since each last reset. The joint relative state is independent of the logical data and reference.

Apply the depth-one potential
$$
 U_n=\prod_i\exp\!\left(\frac{i t}{n}\,c_n
                     \cos(\omega q_i/s+\phi)\right),\qquad
 c_n=\exp\big(\omega^2 v_n/(2s^2)\big).
 \tag{4}
$$
For each fixed frequency, $c_n=\exp(O(\sqrt{\log n}))=n^{o(1)}$. The local phase amplitude and its first derivative in $q_i$ are bounded by $|t|c_n/n$ and $|t\omega|c_n/(ns)$ respectively. Both tend to zero. Calibration uses the known variance of the reset circuit, not any input state.

Put $Z_n=(c_n/n)\sum_i e^{i\omega r_i/s}$. Gaussian integration gives
$$
 \mathbb E Z_n=1,\qquad
 \mathbb E|Z_n-1|^2
   =\frac1{n^2}\sum_{i,j}\left[\exp(\omega^2 V_{ij}/s^2)-1\right] .
 \tag{5}
$$
Even with correlations this tends to zero. Indeed $|V_{ij}|\le v_n$, and
$$
 \frac1{n^2}\sum_{i,j}|V_{ij}|\le
        \frac{\|V\|_{\rm F}}{n}\le\frac{\|V\|_{\rm op}}{\sqrt n}.
$$
Use $|e^x-1|\le |x|e^{|x|}$ in (5). The bound is $n^{-1/2+o(1)}$ for the mean square. Conditional on the relative positions, the potential is a phase with exponent $t\operatorname{Re}(e^{i(\omega Q+\phi)} Z_n)$. Tracing the relative system averages these unitaries against the position law, since the interaction is diagonal there. Its difference from (3) in operator norm at each relative configuration is at most $|t|\,|Z_n-1|$. Thus the reduced trace distance error, with reference and uniformly over input states, is at most $|t|\sqrt{\mathbb E|Z_n-1|^2}$ before the separate output kicks. In this document trace distance means half the trace norm.

There is also a moment bound needed for subsequent gates. Conjugation of $P$ adds the derivative in $Q$ of the phase exponent at fixed relative positions. Its root mean square is at most $|t\omega|(\mathbb E |Z_n|^2)^{1/2}=O_{t,\omega}(1)$. The position is unchanged before the noise. The derivative bound at a single physical site above handles the physical momentum even before the next neutral cycle. In particular the possibly growing calibration factor in (4) does not require a growing logical momentum variance for a fixed gate.

## 3. Energy and timing for a finite program

The elementary logical program consists of the preceding gates with a finite list of fixed real parameters, preparation of the bounded-second-moment inputs, and destructive readout. Independent momentum resources are prepared afresh. We serialize logical gates if necessary. During each preparation or long measurement, waiting data blocks run neutral cycles, with a bounded number of padding layers at the ends. Insert a full neutral cycle immediately before and after each elementary logical gate. In the Fourier gadget also insert one between the coupling and long amplification, as in the momentum readout. Use the identical last full cycle at each nonlinear gate, so its $v_n$ is specified. Each gate takes $O(1+\log n)$ physical layers, with constants allowed to depend on the fixed program. The total added variance from neutral waiting on a given block over the program is $O_{\rm program}((1+\log n)/(ns^2))$.

By induction all *persistent* logical data have $Q,P$ root mean squares bounded by a program-dependent constant independent of $n$. This is true initially by the input moment bounds. Sections 1–2 give the induction by bounded linear transformations, (2), and the derivative estimate. It applies to the noisy program itself. Errors on a fixed program tend to zero by channel contraction and the elementary estimates. After a complete neutral cycle the relative state is independent, so this argument does not presume the relative state stayed unchanged during a nonlinear operation.

The temporary momentum resource can have $\|Q_a\|_{\rm rms}=O(1/s)$. In the teleportation calculation the temporary data momentum and the reported real number have root mean square at most $O(1/s)+O_{\rm program}(1)$. This is permitted in the normalized pair. The physical displacement has root mean square $O(1)+s O_{\rm program}(1)$, and the amplified measurement bound is as in Section 5 of [the channel proof](channels.md). Output position noise is never multiplied by the measurement gain before readout of the data momentum. No gain procedure requires all the energy of the normalized sum to reside on one physical mode.

More explicitly, choose the block size large enough for the data contributions $s^2\langle Q^2\rangle$, $\langle P^2\rangle/(ns^2)$, the fixed-gate site derivatives and the site displacement parameters for persistent data to be at most one. This is possible for each fixed compiled program. Resource contributions are already uniformly bounded at fixed variance. After every full reset, every relative site's contribution is bounded by the variance-dependent constant of the geometric sum. A fixed number of bounded physical primitives between cycles preserves a bound at fixed variance, and the partial-cycle bound in Section 3 of the channel proof applies before the next reset. Long gain procedures obey that section separately. Consequently one can use a **fixed-variance** physical mean-energy ceiling on the tail of each program's sequence, even when selecting successively more accurate, longer programs. The required minimum block size can depend on the program and its precision.
