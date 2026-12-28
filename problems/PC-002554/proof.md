# Relative event selection for exact records through the center of the readable algebra

Near the ideal pulse, a residual overlap between the two pointer supports prevents error-free discrimination however small the overlap. A full-rank ready bit likewise gives overlapping supports. In the binary example the nontrivial sharp distinction then disappears. Continuity of probabilities does not imply continuity of the exact center.

Here is a finite-dimensional probabilistic rule, with its extra postulate made explicit. It concerns ideal sharp records. It does not deduce a random event from deterministic Schrödinger evolution. The postulate adds an event law **relative to the apparatus**, with no variable attached to the incoming particle and no projection for a spectator.

### Inputs and observable selection

Specify a measurement episode by its Hamiltonian, readiness preparation and completion time (for example the end of a coupling pulse). The register is the actual apparatus output available for records. If only a decohered or restricted output is available, include its physical readout channel in specifying this register. Keep the controllable input space fixed while calibrating the device, even for a pure actual preparation. Compute the channel
$$
 \Phi(X)=\mathrm{tr}_{\rm rest}\,U(X\otimes\tau)U^\dagger
        =\sum_j K_j X K_j^\dagger
$$
to the register. A purification of the ready state can be included in the rest. Define
$$
 \mathcal R=\{K_i^\dagger K_j:i,j\}' ,\qquad
 \mathcal Z=\mathcal R\cap\mathcal R'.
$$
Primes denote matrix commutants. Both algebras are determined by linear equations and independent of Kraus basis. Use the minimal nonzero projections $P_\alpha$ of the commutative algebra $\mathcal Z$ as the alternatives. This calculation can be repeated on any initial segment of a pulse to diagnose what the coupling has written so far. Repeated diagnostics are not independent draws.

The reason for taking precisely this algebra is an operational maximality statement. A sharp input projection $P$ has a certain record on the register for all calibrated eigeninputs iff the spaces spanned by $K_iP$ and $K_j(1-P)$ (their ranges over all indices) are orthogonal. Necessity follows because the successful readout effect must act as one and zero on those ranges, respectively. Sufficiency follows by projection onto the first span. Orthogonality is exactly $P K_i^\dagger K_j(1-P)=0$ for all indices and its adjoint, hence $P\in\mathcal R$. This is the usual correctable-observable argument. Among such questions the ones compatible with **every** sharp question retained by this register are exactly the projections in $\mathcal Z$, since projections span a finite matrix algebra and sharp compatibility is commutation. Equivalently one could impose joint readability on the output: their input images give a joint POVM, and, conversely, a joint diagonalization into projections in $\mathcal R$ has mutually orthogonal output supports. The finest compatible-with-all alternative list is therefore unique up to permutation. It makes no choice of a basis within an undistinguished quantum block.

### Stochastic step

At completion, **one atom** of the above alternatives occurs relative to the register, sampled with probability $p_\alpha=\operatorname{tr}\rho P_\alpha$. A scalar center means no informative sharp record. This is the sole new stochastic postulate. A coarser event uses the same atom, with no resampling. Zero weight atoms never occur. For a given event use the corresponding conditional state for record-compatible predictions. More explicitly for the dilation $V=\sum_j K_j\otimes|j\rangle$ the physical record projectors $Q_\alpha$ onto the spans above obey
$$
 (Q_\alpha\otimes I)V=VP_\alpha,\qquad
 \rho_\alpha^{\rm out}=VP_\alpha\rho P_\alpha V^\dagger/p_\alpha .
$$
An unused complement of the output support has probability zero. Reducing this expression gives predictions for subsystems other than the record. It need not be interpreted as a state an observer assigns to itself. In particular a second reading of the same register agrees with probability one. A classical sequence of episodes with protected earlier registers uses these conditional probabilities, extending the joint instrument on the new systems and leaving earlier registers intact. The chain rule then gives the usual product-instrument statistics by cancellation of successive normalizations.

The physical choice of a completed readout matters. For a specified generalized pointer instrument with distinct output labels stored in a classical memory, sample the memory's sharp alternatives on the **postinteraction** system with their Born probabilities, equivalently $p_i=\operatorname{tr}\mathcal I_i(\rho)$. The associated input effects are $\mathcal I_i^*(I)$. This extension distinguishes a definite meter result from a claim of an exact sharp input value. It uses the actual recorded partition. The center calculation selects which sharp facts about the input are available without supplying such a partition.

### Compatibility with an outside experiment

For an isolated spectator keep $V\rho V^\dagger$, with no stochastic alteration. A later experiment with effects $E_z$ on the enlarged output has the same unconditional probabilities as the average of the register-conditioned predictions **for every input** iff
$$
 P_\alpha V^\dagger E_z V P_\beta=0\quad(\alpha\ne\beta).
$$
Indeed the difference of the probabilities is the expectation of exactly the omitted off-diagonal blocks. An operator with zero expectation on all inputs is zero by polarization. In particular every later comparison preserving the old record passes, since its effects commute with the record projections. A coherent eraser can fail this condition. Then using the old conditional ensemble as an absolute ensemble for that experiment is excluded. A new record at the end of such a protocol is predicted from the whole coherent experiment relative to its readout. No joint distribution of persistent old facts and their coherent erasures is stipulated.

For a concrete pulse take $U=\exp[-i\theta |1\rangle\langle1|\otimes Y]$ and a ready bit zero. At $\theta=\pi/2$ the channel to the pointer has Kraus matrices $|i\rangle\langle i|$; its center selects the computational bit. The input $(|0\rangle+|1\rangle)/\sqrt2$ gives a fair relative event while the spectator projects onto $(|00\rangle+|11\rangle)/\sqrt2$ with probability one. Replacing the spectator's state by the relative mixture would give one half. At intermediate $0<\theta<\pi/2$, the off-diagonal Kraus product is proportional to $\cos\theta\,|0\rangle\langle1|$ and the sharp algebra is scalar. For a swap into a blank register the channel is the identity, the readable algebra is full and its center is again scalar: quantum transfer alone fails to select a classical basis. For a direct sum of such transfers with the block tag copied to the rest the selected alternatives are exactly the blocks.

This is a constructive answer with an explicit convention about what counts as an unbiased-by-basis sharp event. Unitary dynamics alone cannot always make a nontrivial canonical choice: the identity channel with maximally mixed input is covariant under the entire unitary group, and any finite preferred sharp partition invariant under that connected group has individually invariant projections, hence only zero and identity. Extra physical structure or a restriction to genuine recording interactions is indispensable.
